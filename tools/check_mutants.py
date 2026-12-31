#!/usr/bin/env python3
"""Planted-defect mutation gate for espmap core invariants.

Copies `esp_map.py`, optional `src/`, `tests/`, `fixtures/`, `docs/`, and `bench/`
into an isolated temporary sandbox so the working tree is never modified.
Executes pytest with the sandbox prepended to `sys.path` and verifies that
`esp_map.__file__` resolves inside the sandbox (blocking host editable `.pth`
installs from shadowing the mutated copy).

A mutant counts as `KILLED` ONLY when pytest runs >= 1 test, exits with
`rc == 1`, reports >= 1 test failure (`failed`), and has ZERO collection or
setup `error` counts.

Usage:
    python -X utf8 tools/check_mutants.py
    python -I -X utf8 tools/check_mutants.py --self-test
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DEFAULT_MUTANTS = REPO / "contracts" / "mutants.tsv"
COPY_ITEMS = ("esp_map.py", "src", "tests", "fixtures", "docs", "bench", "pyproject.toml", "README.md", "CLAUDE.md", "notebooks")

SUMMARY_RE = re.compile(r"(\d+)\s+(passed|failed|error|errors|skipped|xfailed|xpassed)\b")

_SANDBOX_PYTEST_RUNNER = r"""
import pathlib, sys

sandbox = pathlib.Path(sys.argv[1]).resolve()
node_id = sys.argv[2]

src_dir = sandbox / "src"
if src_dir.is_dir():
    sys.path.insert(0, str(src_dir))
sys.path.insert(0, str(sandbox))

import esp_map
mod_file = pathlib.Path(esp_map.__file__).resolve()
if not mod_file.is_relative_to(sandbox):
    raise SystemExit(f"SANDBOX_LEAK: esp_map imported from {mod_file}, expected under {sandbox}")

if (src_dir / "espmap").is_dir():
    import espmap
    pkg_file = pathlib.Path(espmap.__file__).resolve()
    if not pkg_file.is_relative_to(sandbox):
        raise SystemExit(f"SANDBOX_LEAK: espmap imported from {pkg_file}, expected under {sandbox}")

import pytest
raise SystemExit(pytest.main(["-q", "--tb=short", node_id]))
"""


def load_mutants(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        rows = list(reader)
    required = {"id", "file", "test_target", "description", "original", "mutant"}
    if not rows:
        raise ValueError(f"empty mutants table: {path}")
    missing = required - set(reader.fieldnames or [])
    if missing:
        raise ValueError(f"mutants table missing columns {sorted(missing)}: {path}")
    seen: set[str] = set()
    for idx, row in enumerate(rows, 2):
        if None in row or any(v is None for v in row.values()):
            raise ValueError(f"{path}:{idx}: ragged TSV row")
        mid = row["id"].strip()
        if not mid or mid in seen:
            raise ValueError(f"{path}:{idx}: empty or duplicate id {mid!r}")
        if not row["original"] or not row["mutant"] or row["original"] == row["mutant"]:
            raise ValueError(f"{path}:{idx}: invalid original/mutant pair")
        seen.add(mid)
    return rows


def _prepare_sandbox(repo_root: Path, tmp_dir: Path) -> Path:
    sandbox = (tmp_dir / "repo").resolve()
    sandbox.mkdir(parents=True, exist_ok=True)
    for item in COPY_ITEMS:
        src = repo_root / item
        if src.is_dir():
            shutil.copytree(src, sandbox / item, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
        elif src.is_file():
            shutil.copy2(src, sandbox / item)
    return sandbox


def _validate_target_py(sandbox: Path, rel: str) -> Path:
    p = Path(rel.replace("\\", "/"))
    if p.is_absolute() or ".." in p.parts:
        raise ValueError(f"disallowed path traversal: {rel!r}")
    resolved = (sandbox / p).resolve()
    if resolved.suffix != ".py" or not resolved.is_relative_to(sandbox):
        raise ValueError(f"target must be a repo .py file: {rel!r}")
    if not resolved.is_file():
        raise ValueError(f"target file not found in sandbox: {rel!r}")
    return resolved


def _parse_pytest_counts(out: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for line in reversed(out.splitlines()):
        if " in " in line and ("passed" in line or "failed" in line or "error" in line):
            for num, kind in SUMMARY_RE.findall(line):
                k = "error" if kind == "errors" else kind
                counts[k] = counts.get(k, 0) + int(num)
            if counts:
                break
    return counts


def _is_clean_kill(rc: int, out: str) -> tuple[bool, str]:
    if "SANDBOX_LEAK:" in out:
        return False, "sandbox leaked to host package"
    counts = _parse_pytest_counts(out)
    if rc != 1:
        return False, f"unexpected rc={rc} (counts={counts})"
    if counts.get("error", 0) > 0:
        return False, f"pytest error/crash kill (counts={counts})"
    if counts.get("failed", 0) < 1:
        return False, f"no failed assertion recorded (counts={counts})"
    return True, f"failed={counts['failed']} passed={counts.get('passed', 0)}"


def _run_pytest_in_sandbox(sandbox: Path, test_target: str, python_exe: str) -> tuple[int, str]:
    env = dict(os.environ)
    env["PYTHONIOENCODING"] = "utf-8"
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    proc = subprocess.run(
        [python_exe, "-B", "-X", "utf8", "-c", _SANDBOX_PYTEST_RUNNER, str(sandbox), test_target],
        cwd=sandbox,
        env=env,
        capture_output=True,
        text=True,
        encoding="utf-8",
        timeout=120,
        check=False,
    )
    return proc.returncode, (proc.stdout + "\n" + proc.stderr).strip()


def run_table(rows: list[dict[str, str]], repo_root: Path, python_exe: str) -> int:
    with tempfile.TemporaryDirectory() as td:
        sandbox = _prepare_sandbox(repo_root, Path(td))
        # Verify baselines first
        targets = sorted({r["test_target"] for r in rows})
        for tgt in targets:
            rc, out = _run_pytest_in_sandbox(sandbox, tgt, python_exe)
            if rc != 0:
                print(f"FAIL  baseline {tgt} (rc={rc})\n{out[-1200:]}", file=sys.stderr)
                return 1
            print(f"OK    baseline {tgt}")

        killed = 0
        for row in rows:
            mid = row["id"]
            f_path = _validate_target_py(sandbox, row["file"])
            orig_text = f_path.read_text(encoding="utf-8")
            n_occ = orig_text.count(row["original"])
            if n_occ != 1:
                print(f"FAIL  {mid} ({row['file']}): expected 1 match for original snippet, found {n_occ}", file=sys.stderr)
                return 1
            mut_text = orig_text.replace(row["original"], row["mutant"], 1)
            try:
                f_path.write_text(mut_text, encoding="utf-8", newline="\n")
                rc, out = _run_pytest_in_sandbox(sandbox, row["test_target"], python_exe)
            finally:
                f_path.write_text(orig_text, encoding="utf-8", newline="\n")

            ok_kill, detail = _is_clean_kill(rc, out)
            if not ok_kill:
                print(f"SURVIVED {mid} ({row['file']}): {detail}\n{out[-800:]}", file=sys.stderr)
                return 1
            killed += 1
            print(f"KILLED {mid:6s} ({row['file']} -> {detail}) - {row['description']}")

    print(f"SUMMARY: {killed}/{len(rows)} mutants killed by assertions")
    return 0


def run_self_test() -> int:
    # Pure-stdlib meta-checks (no pytest dependency required)
    checks = [
        ("clean_kill_accepted", _is_clean_kill(1, "1 failed, 2 passed in 0.12s")[0] is True),
        ("pass_rejected", _is_clean_kill(0, "3 passed in 0.10s")[0] is False),
        ("collection_error_rejected", _is_clean_kill(1, "1 failed, 1 error in 0.10s")[0] is False),
        ("sandbox_leak_rejected", _is_clean_kill(1, "SANDBOX_LEAK: wrong path\n1 failed in 0.10s")[0] is False),
        ("zero_failed_rejected", _is_clean_kill(1, "0 passed in 0.01s")[0] is False),
    ]
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "bad.tsv"
        p.write_text("id\tfile\ttest_target\tdescription\toriginal\tmutant\nM1\ta.py\tt.py\td\tsame\tsame\n", encoding="utf-8", newline="\n")
        try:
            load_mutants(p)
            checks.append(("identical_mutant_rejected", False))
        except ValueError:
            checks.append(("identical_mutant_rejected", True))

        sb = Path(td) / "sb"
        sb.mkdir()
        try:
            _validate_target_py(sb, "../outside.py")
            checks.append(("path_traversal_rejected", False))
        except ValueError:
            checks.append(("path_traversal_rejected", True))

    for name, passed in checks:
        if not passed:
            print(f"SELF-TEST FAIL: {name}", file=sys.stderr)
            return 1
        print(f"SELF-TEST OK    {name}")
    print(f"SELF-TEST PASSED ({len(checks)}/{len(checks)} meta-checks passed)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mutants", type=Path, default=DEFAULT_MUTANTS)
    ap.add_argument("--repo", type=Path, default=REPO)
    ap.add_argument("--python", default=sys.executable)
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args(argv)
    if args.self_test:
        return run_self_test()
    rows = load_mutants(args.mutants)
    return run_table(rows, args.repo.resolve(), args.python)


if __name__ == "__main__":
    raise SystemExit(main())
