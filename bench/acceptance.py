"""Release acceptance: every slow ensemble case of the hostile set, computed
by the code being accepted, written as one self-contained JSON.

Review 7 R7-11: bench/acceptance_v030_ensembles.json had "head": "" and
espmap_version 0.2.1, and its cases were judged against member records
computed at two earlier commits, which nothing in the file said. This file
records which code accepted, which code computed every member, and the
environment, and says whether they are one revision.

    python bench/acceptance.py --release 0.3.1 --work DIR --suite [--only E3 E4]

--suite runs the full suite (--runslow) on the same checkout first and
records it; bench/check_release.py, which CI runs on every v* tag, requires
it (review 7 R7-14).

Each case runs in DIR/<case> through the hostile set's own runner
(tests/test_ensemble_set.py _run). A case directory made by another
protocol, or before run manifests, is refused by the runner (R7-1); use a
fresh DIR for a fresh acceptance. Refuses unknown or dirty code: an
acceptance of uncommitted code accepts nothing. Writes
bench/acceptance_v<release>.json (one file per release; never overwritten:
pass --out to write elsewhere).
"""
import argparse
import json
import sys
import os
import subprocess
import time
import shlex
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
sys.path.insert(0, str(HERE.parent / "tests"))
import esp_map as em  # noqa: E402

from bench.check_release import SLOW, SUITE, commit_of, problems, summary_counts, suite_problems  # noqa: E402


def member_codes(case_dir):
    """{code: [conformer]} over the member records in a case directory."""
    out = {}
    for js in sorted((case_dir / "conformers").glob("conf_*.json")):
        if js.name.endswith(".part.json"):
            continue
        code = json.loads(js.read_text(encoding="utf-8")).get("provenance", {}).get("code")
        out.setdefault(code, []).append(js.stem)
    return out





def run_suite(code, cmd=None, log=None, heartbeat_s=300):
    """The full suite, slow tests included, on this checkout: counts as
    pytest reports them (review 7 R7-14: a tag needs it on exactly its code).

    A run of hours shows its progress while it runs: each line goes to log as
    it arrives (one per test, -v), with a timestamped heartbeat every
    heartbeat_s seconds, so a silent hang can be told from a slow test. The
    v0.3.1 release run printed nothing for hours."""
    import datetime
    import threading
    canonical = cmd is None
    cmd = list(map(str, cmd)) if cmd is not None else [sys.executable, *SUITE]
    if "ESPMAP_FIXTURES" in os.environ:
        raise ValueError("unset ESPMAP_FIXTURES before acceptance")
    env = dict(os.environ, PYTHONUNBUFFERED="1", PYTEST_DISABLE_PLUGIN_AUTOLOAD="1", PY_COLORS="0")
    env["ESPMAP_REQUIRE_CENSUS"] = "1" if canonical else "0"
    env.pop("FORCE_COLOR", None)
    env.pop("PYTEST_ADDOPTS", None)
    env.pop("PYTEST_PLUGINS", None)
    log = Path(log or HERE / f"suite_{code}.log")
    t0 = time.time()
    lines, done = [], threading.Event()
    with tempfile.TemporaryDirectory() as tmp, open(log, "a", encoding="utf-8", newline="\n", buffering=1) as f:
        audit_file = Path(tmp)/"audit.json"
        env["ESPMAP_SUITE_AUDIT"] = str(audit_file)
        def write(s):
            f.write(s + "\n")

        def beat():
            while not done.wait(heartbeat_s):
                write(f"heartbeat {datetime.datetime.now().isoformat(timespec='seconds')} "
                      f"{time.time() - t0:.0f} s, {len(lines)} lines")
        write(f"start {datetime.datetime.now().isoformat(timespec='seconds')} code {code}: {' '.join(cmd)}")
        threading.Thread(target=beat, daemon=True).start()
        p = subprocess.Popen(cmd, cwd=HERE.parent, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", env=env)
        for line in p.stdout:
            line = line.rstrip("\n")
            lines.append(line)
            write(line)
        returncode = p.wait()
        done.set()
        write(f"end {datetime.datetime.now().isoformat(timespec='seconds')} returncode {returncode}")
        audit = json.loads(audit_file.read_text(encoding="utf-8")) if audit_file.exists() else None
    last = next((line for line in reversed(lines) if " in " in line), "")
    n = summary_counts(last.strip("= "), diagnostic=True) or dict.fromkeys(
        ("passed", "failed", "errors", "skipped", "xfailed", "xpassed"), 0)
    return dict(code=code, command=shlex.join(cmd), argv=cmd, audit=audit, returncode=returncode,
                wall_s=round(time.time() - t0, 1), summary=last.strip("= "), log=log.name, **n)


def main(argv=None):
    import test_ensemble_set as ts
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--release", required=True, help="the release this accepts, e.g. 0.3.0")
    ap.add_argument("--work", required=True, type=Path)
    ap.add_argument("--only", nargs="*", default=None)
    ap.add_argument("--out", type=Path, default=None)
    ap.add_argument("--suite", action="store_true",
                    help="also run the full suite (--runslow) first and record it; "
                         "bench/check_release.py requires it")
    a = ap.parse_args(argv)
    if "ESPMAP_FIXTURES" in os.environ:
        ap.error("unset ESPMAP_FIXTURES before acceptance")
    prov = em.provenance()
    code = prov["code"]
    if code == "unknown" or code.endswith("-dirty"):
        raise SystemExit(f"code identity {code!r}: commit the code being accepted first")
    out = a.out or HERE / f"acceptance_v{a.release}.json"
    if out.exists():
        raise SystemExit(f"{out} exists; acceptance files are not overwritten (pass --out)")
    if a.only is not None and (not a.only or len(set(a.only)) != len(a.only) or not set(a.only) <= set(SLOW)):
        ap.error("invalid case selection")
    if a.only and a.out is None:
        ap.error("partial diagnostics require a separate --out")
    if a.only and out.resolve() == (HERE/f"acceptance_v{a.release}.json").resolve():
        ap.error("partial diagnostics cannot occupy the release path")
    commit = None
    if a.suite and not a.only:
        if prov["espmap_version"] != a.release:
            ap.error("release and declared version differ")
        if a.release == "0.3.2":
            from bench.release_stage import verify
            verify(HERE.parent, a.release)
        commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=HERE, text=True,
                                         encoding="utf-8").strip()
        short = commit_of(code)
        if not short or not commit.startswith(short) or code.startswith("v" + a.release + "-"):
            ap.error("require a clean pre-tag candidate matching HEAD")
    suite = None
    if a.suite:
        print(f"full suite (--runslow), progress in bench/suite_{code}.log ...", flush=True)
        suite = run_suite(code)
        print(suite["summary"], flush=True)
        if commit and (suite["returncode"] or suite_problems(suite, a.release)):
            ap.error("suite did not qualify, stopping before standalone cases")
    cases = {}
    for cid in a.only or SLOW:
        d = a.work / cid
        t0 = time.time()
        outcome = None
        try:
            outcome = ts._run(ts._BY_ID[cid], d)
            verdict = "PASS"
        except Exception as e:                                   # noqa: BLE001
            verdict = f"FAIL {type(e).__name__}: {str(e)[:300]}"
        row = dict(verdict=verdict, wall_s=round(time.time() - t0, 1),
                   member_compute_codes=member_codes(d) if (d / "conformers").exists() else {})
        if outcome is not None:
            row["outcome"] = outcome
        ens = d / "ensemble.json"
        if ens.exists():
            r = json.loads(ens.read_text(encoding="utf-8"))
            row.update(ensemble_key=r["ensemble_key"], analysis_key=r["analysis_key"],
                       k=[r["k_requested"], r["k_obtained"]],
                       excluded={e["conformer"]: e.get("code") for e in r["excluded"]},
                       folded=sum(m["folded"] for m in r["members"]),
                       relabelled=sum(bool(m.get("relabelled")) for m in r["members"]),
                       converged=r["convergence"]["converged"],
                       not_converged=len(r["convergence"]["not_converged"]),
                       not_judgeable=len(r["convergence"].get("not_judgeable", [])),
                       kish_n=r.get("kish_n"), validity=r["validity"])
        cases[cid] = row
        print(cid, verdict, f"{row['wall_s']} s", flush=True)
    computed_by = sorted({c for row in cases.values() for c in row["member_compute_codes"]},
                         key=str)
    rec = dict(
        schema="espmap.acceptance/1", target_release=a.release,
        acceptance_code=code, declared_code_version=prov["espmap_version"],
        member_compute_codes=computed_by,
        self_contained=computed_by == [code] and all(
            list(row["member_compute_codes"]) == [code] or
            (cid == "E19" and row.get("outcome") == "refused_before_compute" and not row["member_compute_codes"])
            for cid, row in cases.items()),
        environment={k: prov[k] for k in ("python", "numpy", "scipy", "scikit_image",
                                          "pyscf", "rdkit", "threads", "blas")},
        all_pass=all(r["verdict"] == "PASS" for r in cases.values()),
        suite=suite,
        cases=cases)
    if commit:
        rec["acceptance_commit"] = commit
    with out.open("x", encoding="utf-8", newline="\n") as handle:
        print(json.dumps(rec, indent=1), file=handle)
    suite_ok = suite is None or suite.get("returncode") == 0
    if suite is not None and not a.only:
        errors = problems(rec, a.release, [])
        for error in errors:
            print(error, file=sys.stderr)
        suite_ok = not errors
    print(f"wrote {out}: all_pass {rec['all_pass']}, self_contained {rec['self_contained']}"
          + ("" if suite is None else f", suite exit {suite.get('returncode')}"))
    return 0 if rec["all_pass"] and rec["self_contained"] and suite_ok else 1


if __name__ == "__main__":
    sys.exit(main())
