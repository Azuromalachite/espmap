"""Saved symmetry controls only. No electronic calculations."""
from pathlib import Path

import pytest

from espmap import symmetry as s

BENCH = Path(__file__).resolve().parents[1]/"bench"


def test_orbit_bound_and_area():
    sites = {str(i): dict(area_A2=w, V_area_mean=x)
             for i, (w, x) in enumerate([(1, -2), (2, 0), (3, 4)])}
    group = s.orbit(sites, list(sites))
    assert group["pooled"] == pytest.approx(10/6)
    assert group["mean"] == pytest.approx(2/3)
    assert sum(group["residuals"].values()) == pytest.approx(0)
    assert group["max_error_floor"] == 3
    for truth in [-5, 0, 1, 5]:
        assert max(abs(v-truth) for v in group["values"].values()) >= group["max_error_floor"]
    assert s.orbit(sites, list(reversed(sites))) == group
    for labels in (["0"], ["0", "0"], ["1", "absent"]):
        with pytest.raises(ValueError):
            s.orbit(sites, labels)
    sites["1"]["area_A2"] = 0
    with pytest.raises(ValueError):
        s.orbit(sites, list(sites))


def test_nitrite_and_benzene():
    audit = s.archive_audit(BENCH)
    assert audit["claims_allowed"] is False
    for rule, common, residual in zip(s.RULES, [-.04076976, -.04672995], [-.04046430, -.04325023]):
        n = audit["orbits"]["nitrite"][rule]
        step = n["steps"][1]
        assert step["common"] == pytest.approx(common)
        assert step["sites"]["O1"]["residual_change"] == pytest.approx(residual)
        assert "CANCELLATION:O2" in step["warnings"] and "CANCELLATION:O1" not in step["warnings"]
        assert "EQUIVALENT_SITE_ORDER_REVERSED" in step["warnings"]
        assert "SYMMETRY_GAP_GREW" in step["warnings"]
        assert "SYMMETRY_FLOOR_EXCEEDS_TOLERANCE" in step["warnings"]
        assert step["sites"]["O2"]["cancelled_fraction"] > .95
        b = audit["orbits"]["benzene"][rule]
        assert b["levels"][0]["max_error_floor"] > b["levels"][2]["max_error_floor"]
        for orbit in (n, b):
            for row in orbit["steps"]:
                for item in row["sites"].values():
                    assert item["change"] == pytest.approx(row["common"]+item["residual_change"])


def test_cluster_holdout():
    cases = s.archive_audit(BENCH)["grid_proxy"]
    assert len(cases) == 6
    for case in cases:
        assert (case["molecules_covered"], case["molecules"]) == (3, 4)
        failed = [k for k, v in case["folds"].items() if not v["covered"]]
        assert failed == (["nitrite"] if case["spacings"][0] == .2 else ["chlorobenzene"])
    nitrite = cases[3]["folds"]["nitrite"]
    assert len(nitrite["misses"]) == 2 and nitrite["missed_sites"] == ["O1"]
    assert nitrite["half_width"] == pytest.approx(.061143026)


def test_input_and_cli(tmp_path, capsys):
    (tmp_path/"site_partition.jsonl").write_bytes(b"{}")
    with pytest.raises(ValueError, match="digest"):
        s.archive_audit(tmp_path)
    for tol in (0, True, float("nan")):
        with pytest.raises(ValueError):
            s.archive_audit(BENCH, tol)
    s.main(["--archive", str(BENCH)])
    doc = s.read(capsys.readouterr().out)
    assert "control" not in doc and doc["decision"] == "descriptive_only"


def test_synthetic_rigid_vs_remeshed():
    d = s.synthetic(phases=8, angles=(0, 15, 45, 75))
    assert d["kind"] == "synthetic" and d["units"] == "angstrom"
    assert len(d["rows"]) == 4
    for row in d["rows"]:
        assert len(row["phase_gaps"]) == 8
        for diag in row["diagnostics"].values():
            assert diag["max_fixed_drift"] < 1e-10
            assert diag["phase_sign_flip"]
            lo, hi = diag["rotation_range"]
            assert hi-lo > 1e-6
