#!/usr/bin/env python3
"""Pure-stdlib repository hygiene and architectural-boundary gate for espmap.

Runs on Linux, macOS, and Windows with zero scientific dependencies (no PySCF,
RDKit, or NumPy required). Examines the Git index (`git ls-files`) so untracked
working-tree scratch files do not mask tracked defects.

Usage:
    python -I -X utf8 tools/check_repo.py
    python -I -X utf8 tools/check_repo.py --self-test
"""

from __future__ import annotations

import argparse
import ast
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]

TEXT_EXTS = {
    ".py", ".md", ".txt", ".json", ".jsonl", ".tsv", ".csv", ".yml", ".yaml",
    ".toml", ".bib", ".cff", ".sh", ".mol", ".sdf", ".xyz", ".pdb", ".cdxml",
    ".gitattributes", ".gitignore",
}
TEXT_NAMES = {"LICENSE", ".gitattributes", ".gitignore"}
MD_LINK_RE = re.compile(r"!?\[[^\]]*\]\(([^)]+)\)")
CONFLICT_RE = re.compile(rb"^(?:<<<<<<< |=======\r?$|>>>>>>> |\|\|\|\|\|\|\| )", re.MULTILINE)


def _load_index_blobs(repo: Path) -> dict[str, bytes]:
    """Read every Git-indexed blob in a single `git cat-file --batch` pass."""
    stage_out = subprocess.check_output(
        ["git", "-C", str(repo), "ls-files", "--stage", "-z"],
        stderr=subprocess.PIPE,
    )
    entries: list[tuple[str, str]] = []
    for rec in stage_out.decode("utf-8").split("\x00"):
        if not rec:
            continue
        meta, path = rec.split("\t", 1)
        parts = meta.split()
        # Only normal files/symlinks (skip gitlinks 160000)
        if len(parts) >= 2 and parts[0] != "160000":
            entries.append((path, parts[1]))
    if not entries:
        return {}
    req = "".join(f"{sha}\n" for _, sha in entries).encode("ascii")
    proc = subprocess.run(
        ["git", "-C", str(repo), "cat-file", "--batch"],
        input=req,
        capture_output=True,
        check=True,
    )
    raw = proc.stdout
    blobs: dict[str, bytes] = {}
    pos = 0
    for path, _sha in entries:
        nl = raw.index(b"\n", pos)
        header = raw[pos:nl].decode("ascii").split()
        pos = nl + 1
        size = int(header[2])
        blobs[path] = raw[pos:pos + size]
        pos += size + 1  # trailing LF
    return blobs


def _is_text_path(rel: str) -> bool:
    p = Path(rel)
    return p.suffix.lower() in TEXT_EXTS or p.name in TEXT_NAMES


def _no_dup_pairs(pairs: list[tuple[str, object]]) -> dict[str, object]:
    out: dict[str, object] = {}
    for k, v in pairs:
        if k in out:
            raise ValueError(f"duplicate JSON key: {k!r}")
        out[k] = v
    return out


def _reject_nonfinite_constant(token: str) -> object:
    raise ValueError(f"non-standard JSON constant: {token!r}")


def _strict_json_loads(text: str) -> object:
    return json.loads(
        text,
        object_pairs_hook=_no_dup_pairs,
        parse_constant=_reject_nonfinite_constant,
    )


def check_gitattributes_lf(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    errors: list[str] = []
    if ".gitattributes" not in blobs:
        errors.append("missing tracked .gitattributes")
    else:
        raw = blobs[".gitattributes"].decode("utf-8", errors="replace")
        if "* text=auto eol=lf" not in raw.splitlines():
            errors.append(".gitattributes missing '* text=auto eol=lf'")

    checked = 0
    for rel, blob in sorted(blobs.items()):
        if not _is_text_path(rel):
            continue
        checked += 1
        if blob.startswith(b"\xef\xbb\xbf"):
            errors.append(f"{rel}: UTF-8 BOM present")
        if b"\r" in blob:
            errors.append(f"{rel}: CR/CRLF byte in Git index blob")
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{checked} text blobs"


def check_utf8_and_conflicts(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    errors: list[str] = []
    checked = 0
    for rel, blob in sorted(blobs.items()):
        if not _is_text_path(rel):
            continue
        checked += 1
        try:
            blob.decode("utf-8")
        except UnicodeDecodeError as exc:
            errors.append(f"{rel}: invalid UTF-8 ({exc})")
            continue
        if CONFLICT_RE.search(blob):
            errors.append(f"{rel}: unresolved merge-conflict marker")
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{checked} text blobs"


def _encoding_audited(rel: str) -> bool:
    if not rel.endswith(".py"):
        return False
    if rel in ("esp_map.py", "tests/test_claims.py", "tests/test_repo_hygiene.py"):
        return True
    return rel.startswith(("src/", "tools/"))


def check_declared_encoding(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    errors: list[str] = []
    checked = 0
    for rel, blob in sorted(blobs.items()):
        if not _encoding_audited(rel):
            continue
        checked += 1
        try:
            src = blob.decode("utf-8")
        except UnicodeDecodeError as exc:
            errors.append(f"{rel}: invalid UTF-8 ({exc})")
            continue
        try:
            tree = ast.parse(src, filename=rel)
        except SyntaxError as exc:
            errors.append(f"{rel}: SyntaxError ({exc})")
            continue
        for node in ast.walk(tree):
            if not isinstance(node, ast.Call):
                continue
            kw_names = {kw.arg for kw in node.keywords if kw.arg is not None}
            if isinstance(node.func, ast.Attribute) and node.func.attr in ("read_text", "write_text"):
                if "encoding" not in kw_names:
                    errors.append(f"{rel}:{node.lineno} .{node.func.attr}() missing encoding=")
            elif isinstance(node.func, ast.Name) and node.func.id == "open":
                mode_node = node.args[1] if len(node.args) >= 2 else next(
                    (kw.value for kw in node.keywords if kw.arg == "mode"), None
                )
                is_bin = (
                    isinstance(mode_node, ast.Constant)
                    and isinstance(mode_node.value, str)
                    and "b" in mode_node.value
                )
                if not is_bin and "encoding" not in kw_names:
                    errors.append(f"{rel}:{node.lineno} open() missing encoding=")
            elif isinstance(node.func, ast.Attribute) and node.func.attr == "open":
                is_gzip = isinstance(node.func.value, ast.Name) and node.func.value.id == "gzip"
                arg_idx = 1 if (isinstance(node.func.value, ast.Name) and node.func.value.id in ("io", "gzip")) else 0
                mode_node = node.args[arg_idx] if len(node.args) > arg_idx else next(
                    (kw.value for kw in node.keywords if kw.arg == "mode"), None
                )
                if is_gzip:
                    needs_enc = (
                        isinstance(mode_node, ast.Constant)
                        and isinstance(mode_node.value, str)
                        and "t" in mode_node.value
                    )
                else:
                    is_bin = (
                        isinstance(mode_node, ast.Constant)
                        and isinstance(mode_node.value, str)
                        and "b" in mode_node.value
                    )
                    needs_enc = not is_bin
                if needs_enc and "encoding" not in kw_names:
                    errors.append(f"{rel}:{node.lineno} .open() missing encoding=")
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{checked} core/tool python files"


def _strip_code(md: str) -> str:
    out: list[str] = []
    fence: str | None = None
    for line in md.splitlines():
        s = line.lstrip()
        if fence is None:
            m = re.match(r"^(`{3,}|~{3,})", s)
            if m:
                fence = m.group(1)
                continue
            out.append(re.sub(r"`[^`\n]+`", "", line))
        else:
            if s.startswith(fence[0] * len(fence)) and s.strip() == fence[0] * len(s.strip()):
                fence = None
    return "\n".join(out)


def check_markdown_links(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    tracked = set(blobs)
    tracked_dirs = {str(Path(f).parent).replace("\\", "/") for f in blobs}
    errors: list[str] = []
    checked = 0
    links = 0
    for rel, blob in sorted(blobs.items()):
        if not rel.endswith(".md") or rel.startswith("docs/review-"):
            continue
        checked += 1
        try:
            body = _strip_code(blob.decode("utf-8"))
        except UnicodeDecodeError as exc:
            errors.append(f"{rel}: invalid UTF-8 ({exc})")
            continue
        base = Path(rel).parent
        for raw_target in MD_LINK_RE.findall(body):
            target = raw_target.strip()
            if not target or target.startswith(("#", "http://", "https://", "mailto:")):
                continue
            if " " in target and not target.startswith("<"):
                target = target.split()[0]
            target = target.strip("<>").split("#", 1)[0].split("?", 1)[0]
            if not target:
                continue
            links += 1
            resolved = (base / target).as_posix()
            norm_parts: list[str] = []
            for part in resolved.split("/"):
                if part in ("", "."):
                    continue
                if part == "..":
                    if not norm_parts:
                        errors.append(f"{rel}: link escapes repo ({raw_target})")
                        norm_parts = ["__ESCAPE__"]
                        break
                    norm_parts.pop()
                else:
                    norm_parts.append(part)
            norm = "/".join(norm_parts)
            if norm == "__ESCAPE__":
                continue
            if norm not in tracked and norm not in tracked_dirs:
                errors.append(f"{rel}: broken relative link -> {raw_target}")
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{links} links across {checked} markdown files"


def check_structured_files(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    errors: list[str] = []
    checked = 0
    for rel, blob in sorted(blobs.items()):
        if rel.startswith("docs/review-"):
            continue
        if rel.endswith(".json"):
            checked += 1
            try:
                _strict_json_loads(blob.decode("utf-8"))
            except (UnicodeDecodeError, ValueError) as exc:
                errors.append(f"{rel}: {exc}")
        elif rel.endswith(".jsonl"):
            checked += 1
            try:
                text = blob.decode("utf-8")
            except UnicodeDecodeError as exc:
                errors.append(f"{rel}: invalid UTF-8 ({exc})")
                continue
            for idx, ln in enumerate(text.splitlines(), 1):
                if not ln.strip():
                    continue
                try:
                    _strict_json_loads(ln)
                except ValueError as exc:
                    errors.append(f"{rel}:{idx}: {exc}")
                    break
        elif rel.endswith(".tsv"):
            checked += 1
            try:
                lines = blob.decode("utf-8").splitlines()
            except UnicodeDecodeError as exc:
                errors.append(f"{rel}: invalid UTF-8 ({exc})")
                continue
            if not lines:
                errors.append(f"{rel}: empty TSV")
                continue
            ncols = len(lines[0].split("\t"))
            for idx, ln in enumerate(lines[1:], 2):
                if len(ln.split("\t")) != ncols:
                    errors.append(f"{rel}:{idx}: ragged TSV ({len(ln.split(chr(9)))} != {ncols})")
                    break
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{checked} JSON/JSONL/TSV files"


def check_tracked_ignored(repo: Path, _blobs: dict[str, bytes]) -> tuple[bool, str]:
    out = subprocess.check_output(
        ["git", "-C", str(repo), "ls-files", "-ci", "--exclude-standard"],
        stderr=subprocess.PIPE,
    ).decode("utf-8").splitlines()
    if out:
        return False, f"tracked but ignored: {', '.join(out[:8])}"
    return True, "0 tracked-ignored files"


def check_layers_contract(repo: Path, blobs: dict[str, bytes]) -> tuple[bool, str]:
    if "contracts/layers.json" not in blobs:
        return True, "not configured"
    try:
        data = _strict_json_loads(blobs["contracts/layers.json"].decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as exc:
        return False, f"contracts/layers.json: {exc}"
    if not isinstance(data, dict):
        return False, "contracts/layers.json must be a JSON object"
    pkg = data.get("package")
    modules = data.get("modules")
    facade = data.get("facade", "esp_map")
    if not isinstance(pkg, str) or not isinstance(modules, dict) or not modules:
        return False, "contracts/layers.json missing 'package' or 'modules'"

    prefix = f"src/{pkg}/"
    tracked_mods = {
        rel[len(prefix):-3]
        for rel in blobs
        if rel.startswith(prefix) and rel.endswith(".py") and rel != f"{prefix}__init__.py"
    }
    declared = set(modules.keys())
    errors: list[str] = []
    if tracked_mods - declared:
        errors.append(f"unregistered {pkg} modules: {sorted(tracked_mods - declared)}")
    if declared - tracked_mods:
        errors.append(f"phantom {pkg} modules: {sorted(declared - tracked_mods)}")

    ranks: dict[str, int] = {}
    for name, spec in modules.items():
        if not isinstance(spec, dict) or not isinstance(spec.get("layer"), int):
            errors.append(f"module {name!r} missing integer 'layer'")
            continue
        ranks[name] = spec["layer"]
        forbidden = spec.get("forbidden_imports", [])
        if not isinstance(forbidden, list):
            errors.append(f"module {name!r} forbidden_imports must be a list")

    if errors:
        return False, "; ".join(errors[:8])

    audit_files: list[tuple[str, str, int | None, set[str]]] = [
        (name, f"{prefix}{name}.py", ranks[name], set(modules[name].get("forbidden_imports", [])))
        for name in sorted(tracked_mods)
    ]
    init_rel = f"{prefix}__init__.py"
    if init_rel in blobs:
        audit_files.append(("__init__", init_rel, None, set()))

    for name, rel, my_layer, forbidden in audit_files:
        try:
            src = blobs[rel].decode("utf-8")
            tree = ast.parse(src, filename=rel)
        except (UnicodeDecodeError, SyntaxError) as exc:
            errors.append(f"{rel}: {exc}")
            continue
        for node in ast.walk(tree):
            targets: list[str] = []
            if isinstance(node, ast.Import):
                targets = [alias.name for alias in node.names]
            elif isinstance(node, ast.ImportFrom):
                if node.level > 0:
                    mod = node.module or ""
                    targets = [f"{pkg}.{mod}" if mod else pkg]
                    if not mod:
                        targets += [f"{pkg}.{alias.name}" for alias in node.names]
                elif node.module:
                    targets = [node.module] + [f"{node.module}.{alias.name}" for alias in node.names]
            for tgt in targets:
                top = tgt.split(".", 1)[0]
                if facade and top == facade:
                    errors.append(f"{rel}:{node.lineno} imports root facade {facade!r}")
                if top in forbidden:
                    errors.append(f"{rel}:{node.lineno} imports forbidden {top!r}")
                if my_layer is not None and (tgt == pkg or tgt.startswith(f"{pkg}.")):
                    sub = tgt.split(".")[1] if "." in tgt else ""
                    if sub in ranks and ranks[sub] >= my_layer and sub != name:
                        errors.append(
                            f"{rel}:{node.lineno} (L{my_layer}) imports {sub!r} (L{ranks[sub]})"
                        )
    if errors:
        return False, "; ".join(errors[:8])
    return True, f"{len(tracked_mods)} layered modules in src/{pkg}/"


CHECKS = [
    ("gitattributes_lf", check_gitattributes_lf),
    ("utf8_and_conflicts", check_utf8_and_conflicts),
    ("declared_encoding", check_declared_encoding),
    ("markdown_links", check_markdown_links),
    ("structured_files", check_structured_files),
    ("tracked_ignored", check_tracked_ignored),
    ("layers_contract", check_layers_contract),
]


def run_all(repo: Path, *, quiet: bool = False) -> tuple[bool, dict[str, tuple[bool, str]]]:
    blobs = _load_index_blobs(repo)
    results: dict[str, tuple[bool, str]] = {}
    all_ok = True
    for name, fn in CHECKS:
        ok, detail = fn(repo, blobs)
        results[name] = (ok, detail)
        if not ok:
            all_ok = False
        if not quiet:
            tag = "OK  " if ok else "FAIL"
            print(f"{tag}  {name:22s} ({detail})")
    return all_ok, results


def _init_mini_repo(tmp: Path) -> Path:
    r = tmp / "mini"
    r.mkdir()
    subprocess.check_call(["git", "init", "-q", str(r)])
    subprocess.check_call(["git", "-C", str(r), "config", "user.email", "t@example.com"])
    subprocess.check_call(["git", "-C", str(r), "config", "user.name", "T"])
    (r / ".gitattributes").write_text("* text=auto eol=lf\n", encoding="utf-8", newline="\n")
    (r / ".gitignore").write_text("*.tmp\n", encoding="utf-8", newline="\n")
    (r / "README.md").write_text("# Mini\nSee [doc](docs/ok.md).\n", encoding="utf-8", newline="\n")
    (r / "docs").mkdir()
    (r / "docs" / "ok.md").write_text("# OK\n", encoding="utf-8", newline="\n")
    (r / "esp_map.py").write_text('from pathlib import Path\nPath("a").read_text(encoding="utf-8")\n', encoding="utf-8", newline="\n")
    (r / "data.json").write_text('{"a": 1}\n', encoding="utf-8", newline="\n")
    (r / "table.tsv").write_text("k\tv\n1\t2\n", encoding="utf-8", newline="\n")
    subprocess.check_call(["git", "-C", str(r), "add", "-A"])
    return r


def _plant_raw_index_blob(r: Path, rel: str, data: bytes) -> None:
    sha = subprocess.check_output(
        ["git", "-C", str(r), "hash-object", "-w", "--stdin"],
        input=data,
        stderr=subprocess.PIPE,
    ).decode("ascii").strip()
    subprocess.check_call(
        ["git", "-C", str(r), "update-index", "--cacheinfo", f"100644,{sha},{rel}"],
        stderr=subprocess.PIPE,
    )


def run_self_test() -> int:
    defects: list[tuple[str, str, object, bool]] = [
        ("crlf_blob", "gitattributes_lf", lambda r: _plant_raw_index_blob(r, "README.md", b"# Mini\r\n"), False),
        ("utf8_bom", "gitattributes_lf", lambda r: (r / "README.md").write_bytes(b"\xef\xbb\xbf# Mini\n"), True),
        ("missing_gitattributes_rule", "gitattributes_lf", lambda r: (r / ".gitattributes").write_text("# empty\n", encoding="utf-8", newline="\n"), True),
        ("conflict_marker", "utf8_and_conflicts", lambda r: (r / "README.md").write_text("<<<<<<< HEAD\nx\n=======\ny\n>>>>>>> b\n", encoding="utf-8", newline="\n"), True),
        ("invalid_utf8", "utf8_and_conflicts", lambda r: (r / "README.md").write_bytes(b"\xff\xfe\x00\n"), True),
        ("missing_open_encoding", "declared_encoding", lambda r: (r / "esp_map.py").write_text('open("a.txt").read()\n', encoding="utf-8", newline="\n"), True),
        ("missing_read_text_encoding", "declared_encoding", lambda r: (r / "esp_map.py").write_text('from pathlib import Path\nPath("a").read_text()\n', encoding="utf-8", newline="\n"), True),
        ("broken_md_link", "markdown_links", lambda r: (r / "README.md").write_text("See [bad](docs/nope.md).\n", encoding="utf-8", newline="\n"), True),
        ("json_nan_constant", "structured_files", lambda r: (r / "data.json").write_text('{"x": NaN}\n', encoding="utf-8", newline="\n"), True),
        ("json_duplicate_key", "structured_files", lambda r: (r / "data.json").write_text('{"x": 1, "x": 2}\n', encoding="utf-8", newline="\n"), True),
        ("ragged_tsv", "structured_files", lambda r: (r / "table.tsv").write_text("k\tv\n1\t2\t3\n", encoding="utf-8", newline="\n"), True),
        ("tracked_ignored", "tracked_ignored", lambda r: (
            (r / "leak.tmp").write_text("x\n", encoding="utf-8", newline="\n"),
            subprocess.check_call(["git", "-C", str(r), "add", "-f", "leak.tmp"]),
        ), False),
        ("layer_upward_import", "layers_contract", lambda r: (
            (r / "contracts").mkdir(exist_ok=True),
            (r / "src" / "pkg").mkdir(parents=True, exist_ok=True),
            (r / "contracts" / "layers.json").write_text(
                '{"package": "pkg", "modules": {"low": {"layer": 0}, "high": {"layer": 1}}}\n',
                encoding="utf-8", newline="\n",
            ),
            (r / "src" / "pkg" / "__init__.py").write_text("", encoding="utf-8", newline="\n"),
            (r / "src" / "pkg" / "low.py").write_text("from pkg import high\n", encoding="utf-8", newline="\n"),
            (r / "src" / "pkg" / "high.py").write_text("X = 1\n", encoding="utf-8", newline="\n"),
        ), True),
        ("facade_back_import", "layers_contract", lambda r: (
            (r / "contracts").mkdir(exist_ok=True),
            (r / "src" / "pkg").mkdir(parents=True, exist_ok=True),
            (r / "contracts" / "layers.json").write_text(
                '{"package": "pkg", "modules": {"low": {"layer": 0}}}\n',
                encoding="utf-8", newline="\n",
            ),
            (r / "src" / "pkg" / "__init__.py").write_text("", encoding="utf-8", newline="\n"),
            (r / "src" / "pkg" / "low.py").write_text("import esp_map\n", encoding="utf-8", newline="\n"),
        ), True),
    ]

    with tempfile.TemporaryDirectory() as td:
        base = _init_mini_repo(Path(td))
        ok, res = run_all(base, quiet=True)
        if not ok:
            print(f"SELF-TEST FAIL: clean baseline failed: {res}", file=sys.stderr)
            return 1

    caught = 0
    for name, expected_check, mutate, restage in defects:
        with tempfile.TemporaryDirectory() as td:
            r = _init_mini_repo(Path(td))
            mutate(r)
            if restage:
                subprocess.check_call(["git", "-C", str(r), "add", "-A"])
            ok, res = run_all(r, quiet=True)
            if ok or res[expected_check][0]:
                print(f"SELF-TEST FAIL: defect {name!r} was not caught by {expected_check!r}", file=sys.stderr)
                return 1
            caught += 1
            print(f"SELF-TEST OK    {name:28s} -> caught by {expected_check}")
    print(f"SELF-TEST PASSED ({caught}/{len(defects)} planted defects caught)")
    return 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true", help="Prove every guard catches planted defects")
    ap.add_argument("--repo", type=Path, default=REPO, help="Repository root to inspect")
    args = ap.parse_args(argv)
    if args.self_test:
        return run_self_test()
    ok, _ = run_all(args.repo.resolve())
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
