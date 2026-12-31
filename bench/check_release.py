"""Is this tag's evidence about this tag's code? (review 7 R7-14)

    python bench/check_release.py v0.3.1          # in a checkout of the tag

Reads bench/acceptance_v<version>.json and compares the commit that
accepted it with the tag. Only files that cannot change a number or a test
may differ between the two: prose (*.md), CITATION.cff, and the acceptance
file itself, which is written after the run. Lists every problem and exits
1 if there is any. CI runs it on every pushed v* tag (.github/workflows).
"""
import json
import re
import shlex
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# what may differ between the accepted commit and the tag
MAY_DIFFER = (re.compile(r"[^/]*\.md$|.*/[^/]*\.md$"), re.compile(r"CITATION\.cff$"))


def commit_of(code):
    """The commit a git-describe string names: the hash after -g, the tag
    itself for an exact tag, None for unknown or dirty code."""
    if not isinstance(code, str) or not code or code == "unknown" or code.endswith("-dirty"):
        return None
    m = re.fullmatch(r"(v\d+\.\d+\.\d+)(?:-\d+-g([0-9a-f]{7,40}))?", code)
    if m is None:
        return None
    return m[2] or m[1]


SLOW = ("E1", "E2", "E3", "E4", "E5", "E6", "E7", "E10", "E11", "E19")
SUITE = ["-m", "pytest", "-p", "no:cacheprovider", "-p", "bench.release_audit",
         "--runslow", "-v", "--durations=30"]


def case_problems(cases, code, computed):
    if not isinstance(cases, dict) or set(cases) != set(SLOW):
        return ["wrong acceptance case census"]
    errors = []
    if computed != [code]:
        errors.append("member code summary differs from accepted code")
    for cid, row in cases.items():
        if not isinstance(row, dict) or row.get("verdict") != "PASS":
            errors.append(f"{cid}: absent or failed verdict")
            continue
        groups = row.get("member_compute_codes")
        if "outcome" in row:
            if (cid != "E19" or row["outcome"] != "refused_before_compute" or groups != {}
                    or "k" in row or "ensemble_key" in row):
                errors.append(f"{cid}: unexpected refusal evidence")
            continue
        if not isinstance(groups, dict) or list(groups) != [code]:
            errors.append(f"{cid}: wrong member provenance")
            continue
        names = groups[code]
        if (not isinstance(names, list) or not names or
                not all(isinstance(n, str) and re.fullmatch(r"conf_[0-9]{2,}", n) for n in names)
                or len(names) != len(set(names))):
            errors.append(f"{cid}: invalid member identifiers")
            continue
        # The mixed-basis refusal writes two records but no ensemble.
        if cid == "E10":
            if sorted(names) != ["conf_00", "conf_01"] or "k" in row:
                errors.append("E10: expected two rejected members")
            continue
        k, excluded = row.get("k"), row.get("excluded")
        if (not isinstance(k, list) or len(k) != 2 or not all(type(x) is int for x in k)
                or not isinstance(excluded, dict) or (cid == "E5") != bool(excluded)
                or not isinstance(row.get("validity"), dict)
                or row["validity"].get("members") is not (cid != "E5")
                or any(v != "MEMBER_RUN_FAILED" for v in excluded.values())
                or len(names) != k[1] or len(names)+len(excluded) > k[0]
                or set(names) & set(excluded)
                or set(names) | set(excluded) !=
                {f"conf_{i:02d}" for i in range(len(names)+len(excluded))}):
            errors.append(f"{cid}: inconsistent member census")
    return errors


def suite_problems(s, version):
    if version == "0.3.1":
        # Frozen historical format, before collection auditing.
        return [] if s.get("command") == "pytest -p no:cacheprovider --runslow -q" else ["legacy command drift"]
    argv = s.get("argv")
    if (not isinstance(argv, list) or not argv or not isinstance(argv[0], str) or not argv[0]
            or argv[1:] != SUITE or s.get("command") != shlex.join(argv)):
        return ["unexpected suite command"]
    a = s.get("audit")
    expected = sorted(x["id"] for x in json.loads(
        (ROOT/"tests/data/ensemble/manifest.json").read_text(encoding="utf-8"))["cases"]
                      if x["cost"] == "slow")
    if (not isinstance(a, dict) or a.get("complete") is not True or a.get("release_passed") != expected
            or any(type(a.get(k)) is not int for k in ("collected", "selected", "finished", "deselected"))
            or a["deselected"] or not a["collected"] == a["selected"] == a["finished"]
            or type(s.get("passed")) is not int or s["passed"] < len(expected)
            or any(type(s.get(k)) is not int or s[k] < 0 for k in ("skipped", "xfailed", "xpassed"))
            or a["selected"] != sum(s[k] for k in ("passed", "skipped", "xfailed", "xpassed"))):
        return ["incomplete or filtered suite audit"]
    return []


def problems(acc, version, changed):
    """Every reason this acceptance does not license tagging `version`, given
    the paths that differ between the accepted commit and the tag."""
    if not isinstance(acc, dict) or acc.get("schema") != "espmap.acceptance/1":
        return ["not an espmap.acceptance/1 file"]
    out = []
    if acc.get("target_release") != version:
        out.append(f"accepts {acc.get('target_release')!r}, not {version!r}")
    if acc.get("declared_code_version") != version:
        out.append(f"the accepted code declared {acc.get('declared_code_version')!r}, not {version!r}")
    code = acc.get("acceptance_code")
    if commit_of(code) is None:
        out.append(f"accepted code {code!r} is unknown or dirty")
    if acc.get("all_pass") is not True:
        out.append("not every acceptance case passed")
    if acc.get("self_contained") is not True:
        out.append("members were computed by other code than the accepted code")
    out.extend(case_problems(acc.get("cases"), code, acc.get("member_compute_codes")))
    s = acc.get("suite")
    if not isinstance(s, dict):
        out.append("no full-suite result")
    else:
        if s.get("code") != code:
            out.append(f"the suite ran on {s.get('code')!r}, not the accepted {code!r}")
        out.extend(suite_problems(s, version))
        # the process's exit status is the verdict; the parsed counts only
        # describe it (an interrupted run or a collection error can leave
        # clean-looking counts: the user's review of R7-14)
        if type(s.get("returncode")) is not int or s["returncode"] != 0:
            out.append(f"the suite process exited {s.get('returncode')!r}, not 0")
        if (any(type(s.get(k)) is not int or s[k] != 0 for k in ("failed", "errors"))
                or type(s.get("passed")) is not int or s["passed"] <= 0):
            out.append(f"the suite did not pass: {s.get('passed')} passed, {s.get('failed')} failed, "
                       f"{s.get('errors')} errors")
    moved = [p for p in changed if p != f"bench/acceptance_v{version}.json" and not any(rx.fullmatch(p) for rx in MAY_DIFFER)]
    if moved:
        out.append("changed after acceptance: " + ", ".join(sorted(moved)))
    return out


def main(argv=None):
    tag = (argv or sys.argv[1:])[0]
    if not re.fullmatch(r"v[0-9]+[.][0-9]+[.][0-9]+", tag):
        return 1
    version = tag[1:]
    path = ROOT / "bench" / f"acceptance_v{version}.json"
    if not path.exists():
        print(f"{tag}: no {path.relative_to(ROOT)}")
        return 1
    def unique(items):
        result = dict(items)
        if len(result) != len(items):
            raise ValueError("duplicate receipt key")
        return result

    try:
        acc = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=unique)
    except ValueError as exc:
        print(f"{tag}: malformed receipt: {exc}")
        return 1
    if not isinstance(acc, dict):
        return 1
    base = commit_of(acc.get("acceptance_code"))
    changed = []
    if base:
        r = subprocess.run(["git", "-C", str(ROOT), "diff", "--no-renames", "--name-only", "-z", base, tag],
                           capture_output=True, text=True)
        if r.returncode != 0:
            print(f"{tag}: cannot diff the accepted commit {base}: {r.stderr.strip()}")
            return 1
        changed = list(filter(None, r.stdout.split("\0")))
    bad = problems(acc, version, changed)
    if version == "0.3.2":
        if __package__:
            from .release_stage import verify
        else:
            from release_stage import verify
        try:
            verify(ROOT, version)
        except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as exc:
            bad.append(f"release metadata: {exc}")
    for p in bad:
        print(f"{tag}: {p}")
    print(f"{tag}: {'NOT releasable' if bad else 'evidence is about this code'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
