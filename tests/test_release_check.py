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
    n = sum(s[k] for k in ("passed", "skipped", "xfailed", "xpassed"))
    s.update(argv=cmd, command=shlex.join(cmd), audit=dict(
        complete=True, collected=n, selected=n, finished=n, deselected=0, release_passed=required))
    return acc


def test_audited_shape():
    assert not _problems(_modern(), "0.3.2")
    assert _problems(_modern(), "0.3.2", ["bench/acceptance_v0.3.1.json"])


@pytest.mark.parametrize("mutate", [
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
    notebook = tmp_path/"notebooks/espmap_colab.ipynb"
    notebook.write_bytes(notebook.read_bytes()+b" ")
    with pytest.raises(ValueError, match="regenerate"):
        verify(tmp_path, version)
    builder = tmp_path/"notebooks/build_notebook.py"
    builder.write_text(builder.read_text(encoding="utf-8").replace(pin, "v9.9.9"), encoding="utf-8")
    with pytest.raises(ValueError, match="release pin"):
        verify(tmp_path, version)
