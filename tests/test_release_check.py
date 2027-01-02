"""Review 7 R7-14: a release is tagged only on evidence about exactly that
code. bench/check_release.py reads the release's acceptance file and the
paths that differ between the accepted commit and the tag, and lists every
problem. Counterexamples first: each case is one way a tag could otherwise
go out on evidence about other code."""
import importlib.util
import json
from pathlib import Path

import pytest

_P = Path(__file__).resolve().parents[1] / "bench" / "check_release.py"


def _mod():
    if not _P.exists():
        pytest.fail("bench/check_release.py does not exist yet")
    spec = importlib.util.spec_from_file_location("check_release", _P)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _acc(**kw):
    a = json.loads((_P.parent/"acceptance_v0.3.1.json").read_text(encoding="utf-8"))
    a.update(kw)
    return a


def _problems(acc=None, version="0.3.1", changed=()):
    return _mod().problems(acc if acc is not None else _acc(), version, list(changed))


def test_clean_evidence_passes():
    assert _problems(changed=["README.md", "bench/acceptance_v0.3.1.json"]) == []


@pytest.mark.parametrize("why, acc, version, changed", [
    ("code changed after acceptance", None, "0.3.1", ["esp_map.py"]),
    ("a test changed after acceptance", None, "0.3.1", ["tests/test_fast.py"]),
    ("a schema changed after acceptance", None, "0.3.1", ["docs/record-schema.json"]),
    ("a fixture changed after acceptance", None, "0.3.1", ["fixtures/records/benzene.json"]),
    ("another release's acceptance", _acc(target_release="0.3.0"), "0.3.1", []),
    ("the code declared another version", _acc(declared_code_version="0.3.1.dev0"), "0.3.1", []),
    ("a case failed", _acc(all_pass=False), "0.3.1", []),
    ("members from other code", _acc(self_contained=False), "0.3.1", []),
    ("dirty code accepted", _acc(acceptance_code="v0.3.0-12-g0123456789ab-dirty"), "0.3.1", []),
    ("unknown code accepted", _acc(acceptance_code="unknown"), "0.3.1", []),
    ("no suite result", _acc(suite=None), "0.3.1", []),
    ("the suite failed", _acc(suite=dict(code="v0.3.0-12-g0123456789ab", passed=10, failed=1, errors=0,
                                         command="pytest --runslow")), "0.3.1", []),
    ("the suite ran without the slow tests", _acc(suite=dict(code="v0.3.0-12-g0123456789ab", passed=10,
                                                             failed=0, errors=0, command="pytest -q")),
     "0.3.1", []),
    ("the suite ran on other code", _acc(suite=dict(code="v0.3.0-9-gfedcba987654", passed=10, failed=0,
                                                    errors=0, command="pytest --runslow")), "0.3.1", []),
    ("not an acceptance file", {"hello": 1}, "0.3.1", []),
])
def test_a_tag_on_other_evidence_is_refused(why, acc, version, changed):
    assert _problems(acc, version, changed), why


def test_the_accepted_commit_is_read_from_its_describe():
    m = _mod()
    assert m.commit_of("v0.3.0-12-g0123456789ab") == "0123456789ab"
    assert m.commit_of("v0.3.0") == "v0.3.0"
    assert m.commit_of("unknown") is None and m.commit_of("v0.3.0-1-gabc1234-dirty") is None


# --- the user's review of the v0.3.1 branch: a failed suite process --------------
_SUITE_OK = _acc()["suite"].copy()
_SUITE_OK.pop("returncode")


def test_a_suite_whose_process_failed_does_not_license_a_tag():
    """pytest exited 1 (a collection error, a crash, an interrupted run) but
    the parsed counts look clean: the counts are not the verdict."""
    assert _problems(_acc(suite=dict(_SUITE_OK, returncode=1)))


def test_a_suite_without_a_return_code_does_not_license_a_tag():
    assert _problems(_acc(suite=dict(_SUITE_OK)))


def test_acceptance_with_a_failed_suite_exits_nonzero(tmp_path, monkeypatch):
    """bench/acceptance.py --suite must fail the command when the suite
    fails, whatever the acceptance cases did."""
    import sys
    import types
    spec = importlib.util.spec_from_file_location("acceptance", _P.parent / "acceptance.py")
    acc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(acc)
    stub = types.SimpleNamespace(_BY_ID={"E1": {}}, _run=lambda case, d: Path(d).mkdir(parents=True))
    monkeypatch.setitem(sys.modules, "test_ensemble_set", stub)
    monkeypatch.setattr(acc.em, "provenance", lambda: dict(
        code="v0.3.0-12-g0123456789ab", espmap_version="0.3.1", python="3", numpy="2", scipy=None,
        scikit_image=None, pyscf=None, rdkit=None, threads=4, blas=None))
    monkeypatch.setattr(acc, "run_suite", lambda code: dict(_SUITE_OK, code=code, returncode=1,
                                                            summary="interrupted"))
    rc = acc.main(["--release", "0.3.1", "--work", str(tmp_path / "w"), "--only", "E1",
                   "--out", str(tmp_path / "a.json"), "--suite"])
    assert rc != 0


def _modern():
    """In-memory shape test only. No acceptance file is created."""
    import shlex
    acc = _acc(target_release="0.3.2", declared_code_version="0.3.2")
    cmd = ["python", *_mod().SUITE]
    manifest = json.loads((_P.parents[1]/"tests/data/ensemble/manifest.json").read_text(encoding="utf-8"))
    required = sorted(row["id"] for row in manifest["cases"] if row["cost"] == "slow")
    s = acc["suite"]
    acc["acceptance_commit"] = acc["acceptance_code"].split("-g")[-1].ljust(40, "0")
    (n, digest), (xf, xdigest) = _mod().RELEASE_PINS["0.3.2"]
    s.update(passed=n-xf, skipped=0, xfailed=xf, summary=f"{n-xf} passed, {xf} xfailed in 123.40s (0:02:03)")
    s.update(argv=cmd, command=shlex.join(cmd), audit=dict(
        skips={}, census=digest, expected_failures=xdigest, passed=n-xf, xfailed=xf,
        complete=True, collected=n, selected=n, finished=n, deselected=0, release_passed=required))
    return acc


def test_audited_shape():
    mod = _mod()
    assert mod.RELEASE_PINS["0.3.2"] == (
        (1695, "90662f6b0d5c8f40383272d38cd9a0053865c8e34f3da662324064a18837a75b"),
        (17, "9deb256979ac0b0915a83ffff797ce7b431e576c7d18a8e2442f6853f363ab33"),
    )
    assert mod.suite_problems(_modern()["suite"], "0.4.0")
    assert not _problems(_modern(), "0.3.2")
    assert _problems(_modern(), "0.3.2", ["bench/acceptance_v0.3.1.json"])
    opt_node, opt_reason = next(iter(_mod().OPTIONAL_SKIP.items()))
    for reason in (opt_reason, "Skipped: " + opt_reason):
        acc = _modern()
        s = acc["suite"]
        s["passed"] -= 1
        s.update(skipped=1, summary=f"{s['passed']} passed, 1 skipped, {s['xfailed']} xfailed in 1.00s")
        s["audit"].update(passed=s["passed"], skips={opt_node: reason})
        assert not _problems(acc, "0.3.2")
    for bad_skips in (
        {opt_node: "Skipped: different reason"},
        {"tests/test_fixtures.py::test_pinned_values_name_their_contract": "Skipped: " + opt_reason},
        {"tests/test_fixtures.py::test_pinned_values_name_their_contract": "Skipped: dry"},
    ):
        acc = _modern()
        s = acc["suite"]
        s["passed"] -= 1
        s.update(skipped=1, summary=f"{s['passed']} passed, 1 skipped, {s['xfailed']} xfailed in 1.00s")
        s["audit"].update(passed=s["passed"], skips=bad_skips)
        assert _problems(acc, "0.3.2")


@pytest.mark.parametrize("mutate", [
    lambda a: a.pop("acceptance_commit"),
    lambda a: a.update(acceptance_commit="0"*40),
    lambda a: a.update(acceptance_commit=a["acceptance_commit"][:12]),
    lambda a: a["suite"].update(summary="1 passed in 0.01s"),
    lambda a: a["suite"]["audit"].update(census="0"*64),
    lambda a: a["suite"]["audit"].update(expected_failures="0"*64),
    lambda a: a["suite"]["audit"].update(passed=21),
    lambda a: a.pop("cases"),
    lambda a: a.update(cases={}),
    lambda a: a.update(cases={"E1": a["cases"]["E1"]}),
    lambda a: a["cases"].update(extra={}),
    lambda a: a["cases"]["E2"].update(verdict="FAIL"),
    lambda a: a.update(member_compute_codes=["unknown"]),
    lambda a: a["cases"]["E3"].update(member_compute_codes={"previous": ["conf_00"]}),
    lambda a: a["cases"]["E4"].update(member_compute_codes={}),
    lambda a: a["cases"]["E5"].update(excluded={}),
    lambda a: a["cases"]["E6"].update(k=[10, True]),
    lambda a: a["cases"]["E7"]["member_compute_codes"][a["acceptance_code"]].pop(),
    lambda a: a["cases"]["E10"]["member_compute_codes"][a["acceptance_code"]].append("conf_00"),
    lambda a: a["suite"].update(command="pytest --runslow -k one"),
    lambda a: a["suite"]["argv"].extend(["--collect-only"]),
    lambda a: a["suite"].update(returncode=False),
    lambda a: a["suite"].update(passed=1),
    lambda a: a["suite"].pop("audit"),
    lambda a: a["suite"]["audit"].update(complete=False),
    lambda a: a["suite"]["audit"].update(deselected=1),
    lambda a: a["suite"]["audit"].update(finished=1),
    lambda a: a["suite"]["audit"]["release_passed"].pop(),
])
def test_reject_contradictions(mutate):
    acc = _modern()
    mutate(acc)
    assert _problems(acc, "0.3.2")


def test_record_actual_filtered_command(tmp_path, monkeypatch):
    import shlex
    import sys
    from bench import acceptance
    monkeypatch.setenv("PYTEST_ADDOPTS", "--collect-only")
    command = [sys.executable, "-m", "pytest", "-p", "bench.release_audit", "-q",
               "tests/test_fixtures.py", "-k", "test_pinned_values_name_their_contract"]
    result = acceptance.run_suite("probe", cmd=command, log=tmp_path/"probe.log")
    assert result["returncode"] == 0 and result["passed"] == 1
    assert result["argv"] == command and result["command"] == shlex.join(command)
    assert result["audit"]["deselected"] > 0 and result["audit"]["finished"] == 1
    assert _mod().suite_problems(result, "0.3.2")


def test_explicit_precompute_refusal_only_for_e19():
    acc = _modern()
    row = dict(verdict="PASS", member_compute_codes={})
    acc["cases"]["E19"] = row
    assert _problems(acc, "0.3.2")
    row["outcome"] = "refused_before_compute"
    assert not _problems(acc, "0.3.2")
    acc["cases"]["E1"] = row
    assert _problems(acc, "0.3.2")


def test_candidate_pin_and_registry(tmp_path):
    import shutil
    from bench.release_stage import verify
    root = _P.parents[1]
    for name in ("esp_map.py", "CITATION.cff", "src/espmap/constants.py",
                 "notebooks/build_notebook.py", "notebooks/espmap_colab.ipynb"):
        (tmp_path/name).parent.mkdir(exist_ok=True, parents=True)
        shutil.copyfile(root/name, tmp_path/name)
    import esp_map
    version = esp_map.__version__
    pin = verify(tmp_path, version)
    assert pin == ("v0.3.1" if version.endswith(".dev0") else "v"+version)
    registry = tmp_path/"src/espmap/constants.py"
    original = registry.read_text(encoding="utf-8")
    registry.write_text(original.replace('"0.3.0": "espmap.numeric/1"', '"0.3.0": "espmap.numeric/999"'),
                        encoding="utf-8")
    with pytest.raises(ValueError, match="registry"):
        verify(tmp_path, version)
    registry.write_text(original, encoding="utf-8")
    notebook = tmp_path/"notebooks/espmap_colab.ipynb"
    notebook.write_bytes(notebook.read_bytes()+b" ")
    with pytest.raises(ValueError, match="regenerate"):
        verify(tmp_path, version)
    builder = tmp_path/"notebooks/build_notebook.py"
    builder.write_text(builder.read_text(encoding="utf-8").replace(pin, "v9.9.9"), encoding="utf-8")
    with pytest.raises(ValueError, match="release pin"):
        verify(tmp_path, version)


def test_reject_consistent_but_incomplete_counts():
    for subset in (True, False):
        acc = _modern()
        s = acc["suite"]
        a = s["audit"]
        passed = len(a["release_passed"])
        total = passed if subset else a["selected"]
        skipped = total - passed
        a.update(selected=total, collected=total, finished=total, passed=passed, xfailed=0)
        s.update(passed=passed, skipped=skipped, xfailed=0,
                 summary=f"{passed} passed, {skipped} skipped in 5.10s")
        assert _problems(acc, "0.3.2")


def test_reject_tag_as_its_own_base():
    acc = _modern()
    code = "v0.3.2"
    old = acc["acceptance_code"]
    acc.update(acceptance_code=code, member_compute_codes=[code])
    acc["suite"]["code"] = code
    for row in acc["cases"].values():
        groups = row["member_compute_codes"]
        if groups:
            groups[code] = groups.pop(old)
    assert _problems(acc, "0.3.2")


def test_strict_ancestry(tmp_path):
    import subprocess

    def git(*args):
        return subprocess.check_output(["git", "-C", tmp_path, "-c", "user.name=test",
                                        "-c", "user.email=test@example.org", *args], text=True).strip()

    git("init", "-q")
    git("commit", "--allow-empty", "-qm", "base")
    base = git("rev-parse", "HEAD")
    git("commit", "--allow-empty", "-qm", "receipt")
    tip = git("rev-parse", "HEAD")
    check = _mod().strict_ancestor
    assert check(tmp_path, base, tip)
    assert not check(tmp_path, tip, tip)
    assert not check(tmp_path, tip, base)
    git("checkout", "-q", "--detach", base)
    git("commit", "--allow-empty", "-qm", "sibling")
    assert not check(tmp_path, git("rev-parse", "HEAD"), tip)


def test_fixture_override_fails_before_launch(monkeypatch, tmp_path):
    from bench import acceptance
    for value in ("", str(_P.parents[1]/"fixtures/records")):
        monkeypatch.setenv("ESPMAP_FIXTURES", value)
        with pytest.raises(ValueError, match="ESPMAP_FIXTURES"):
            acceptance.run_suite("probe", cmd=["never-launch"], log=tmp_path/"log")
    assert not (tmp_path/"log").exists()


def test_summary_subtests_are_separate():
    parse = _mod().summary_counts
    assert parse("9 passed, 1 warning, 38 subtests passed in 1.02s")["passed"] == 9
    assert parse("9 passed, 1 error in 1.02s")["errors"] == 1
    assert parse("9 passed, 3 passed in 1.02s") is None
    assert parse("9 passed, 3 deselected in 1.02s") is None


def test_audit_detects_setup_skip(tmp_path, monkeypatch):
    import sys
    from bench import acceptance
    probe = tmp_path/"test_probe.py"
    probe.write_text("import pytest\ndef test_ok(): pass\n@pytest.mark.skip\ndef test_missing(): pass\n",
                     encoding="utf-8")
    monkeypatch.delenv("ESPMAP_FIXTURES", raising=False)
    result = acceptance.run_suite("probe", cmd=[sys.executable, "-m", "pytest", "-p", "bench.release_audit",
                                                "-q", str(probe)], log=tmp_path/"probe.log")
    assert result["returncode"] == 0 and result["skipped"] == 1
    assert result["audit"]["finished"] == 2 and not result["audit"]["complete"]


def test_release_audit_skip_matches_optional_skip(tmp_path, monkeypatch):
    import sys
    from bench import acceptance
    mod = _mod()
    opt_node, opt_reason = next(iter(mod.OPTIONAL_SKIP.items()))
    probe = tmp_path / "test_skip_probe.py"
    probe.write_text(
        "import pytest\n"
        f"def test_expected(): pytest.skip({opt_reason!r})\n"
        "def test_other(): pytest.skip('unexpected reason')\n",
        encoding="utf-8",
    )
    monkeypatch.delenv("ESPMAP_FIXTURES", raising=False)
    result = acceptance.run_suite(
        "probe",
        cmd=[sys.executable, "-m", "pytest", "-p", "bench.release_audit", "-q", str(probe)],
        log=tmp_path / "probe.log",
    )
    skips = result["audit"]["skips"]
    expected_reason = next(v for k, v in skips.items() if k.endswith("::test_expected"))
    other_reason = next(v for k, v in skips.items() if k.endswith("::test_other"))
    assert mod._skips_allowed({opt_node: expected_reason})
    assert not mod._skips_allowed({opt_node: other_reason})
    assert not mod._skips_allowed({"tests/other.py::test_expected": expected_reason})


def test_acceptance_captures_commit_unconditionally_across_releases(tmp_path, monkeypatch):
    import subprocess
    import sys
    import types
    spec = importlib.util.spec_from_file_location("acceptance", _P.parent / "acceptance.py")
    acc = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(acc)
    head = subprocess.check_output(["git", "-C", str(_P.parents[1]), "rev-parse", "HEAD"],
                                   text=True, encoding="utf-8").strip()
    short_code = f"v0.3.2-1-g{head[:7]}"
    stub = types.SimpleNamespace(
        _BY_ID={cid: {} for cid in acc.SLOW},
        _run=lambda case, d: Path(d).mkdir(parents=True, exist_ok=True),
    )
    monkeypatch.setitem(sys.modules, "test_ensemble_set", stub)
    monkeypatch.delenv("ESPMAP_FIXTURES", raising=False)
    monkeypatch.setattr(acc.em, "provenance", lambda: dict(
        code=short_code, espmap_version="0.3.3", python="3", numpy="2", scipy=None,
        scikit_image=None, pyscf=None, rdkit=None, threads=4, blas=None))
    monkeypatch.setattr(acc, "suite_problems", lambda s, v: [])
    monkeypatch.setattr(acc, "run_suite", lambda code: dict(_SUITE_OK, code=code, returncode=0,
                                                            summary="1 passed in 0.01s"))
    out = tmp_path / "acc_033.json"
    acc.main(["--release", "0.3.3", "--work", str(tmp_path / "w"), "--out", str(out), "--suite"])
    raw = out.read_bytes()
    assert b"\r" not in raw
    assert json.loads(raw.decode("utf-8"))["acceptance_commit"] == head
    # Mismatched describe hash must fail before launching the suite.
    bad_hash = ("0" if head[0] != "0" else "1") + head[1:7]
    monkeypatch.setattr(acc.em, "provenance", lambda: dict(
        code=f"v0.3.2-1-g{bad_hash}", espmap_version="0.3.3", python="3", numpy="2", scipy=None,
        scikit_image=None, pyscf=None, rdkit=None, threads=4, blas=None))
    monkeypatch.setattr(acc, "run_suite", lambda code: pytest.fail("suite must not run on bad commit"))
    with pytest.raises(SystemExit) as err:
        acc.main(["--release", "0.3.3", "--work", str(tmp_path / "w2"),
                  "--out", str(tmp_path / "bad.json"), "--suite"])
    assert err.value.code == 2


def test_release_census_matches_live_collection():
    """Fail fast in CI whenever tests are added/renamed without updating CENSUS/XFAIL."""
    import os
    import re
    import subprocess
    import sys
    env = dict(os.environ, PYTEST_DISABLE_PLUGIN_AUTOLOAD="1")
    env.pop("PYTEST_ADDOPTS", None)
    env.pop("PYTEST_PLUGINS", None)
    env.pop("ESPMAP_FIXTURES", None)
    proc = subprocess.run(
        [sys.executable, "-m", "pytest", "-p", "no:cacheprovider", "-p", "bench.release_audit",
         "--collect-only", "--runslow", "-q"],
        cwd=_P.parents[1], env=env, capture_output=True, text=True, encoding="utf-8",
    )
    assert proc.returncode == 0, proc.stdout + "\n" + proc.stderr
    m = re.search(
        r"Collected inventory: \((\d+), '([0-9a-f]{64})'\) \((\d+), '([0-9a-f]{64})'\)",
        proc.stdout,
    )
    assert m, proc.stdout
    got = ((int(m[1]), m[2]), (int(m[3]), m[4]))
    mod = _mod()
    assert got == (mod.CENSUS, mod.XFAIL), (
        f"Release collection inventory drifted: got {got!r}, pinned {(mod.CENSUS, mod.XFAIL)!r}"
    )
