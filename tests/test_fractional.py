"""Opt-in integration checks, no electronic calculations."""
from pathlib import Path

import numpy as np
import pytest

from espmap import fractional as frac
from espmap.quadrature import integrate

FIX = Path(__file__).resolve().parents[1]/"fixtures"/"records"


def test_single_cut_exact_and_tie():
    points = np.array([[0., 0, 0], [2., 0, 0], [0., 2, 0]])
    faces = np.array([[0, 1, 2]])
    def split(sites):
        return frac.fractional(points, faces, sites, points[:, 0], np.ones(2), [0, 1])
    assert np.allclose(split(points[:2]), [[1.5, 2/3], [.5, 2/3]])
    assert np.allclose(split(points[[0, 0]]), [[2., 4/3], [0., 0.]])
    with pytest.raises(ValueError):
        frac.fractional(points, faces, points, points[:, 0], np.ones(3), [1, 1])


def test_conservation_and_reference():
    rng = np.random.default_rng(4201)
    points = rng.normal(size=(3090, 3))
    field = rng.normal(size=len(points))
    faces = np.arange(len(points)).reshape(-1, 3)
    sites = rng.normal(size=(4, 3))
    tri = points[faces]
    areas = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    for inv in (np.ones(4), np.array([.8, 1., .7, 1.3])):
        ids = list(range(4))
        got = frac.fractional(points, faces, sites, field, inv, ids)
        acc, _ = integrate(points, faces, field, sites, inv, ids, 0)
        assert np.allclose(got, acc[:, :, :2].sum(axis=1), atol=1e-10, rtol=0)
        assert np.allclose(got.sum(axis=0), [areas.sum(), areas@field[faces].mean(axis=1)])
        assert np.allclose(got, frac.fractional(points, faces[:, ::-1], sites, field, inv, ids))


def test_saved_bounds_and_cost():
    raw = (FIX/"nitrite.json").read_bytes()
    blob = (FIX/"nitrite.npz").read_bytes()
    d = frac.saved(raw, blob, "O2", 0, benchmark=True)
    assert d["claims_allowed"] is False and d["schema"] == "espmap.fractional/1"
    assert d["decision"] == "experimental_only"
    nn, rs = [d["rules"][k] for k in frac.RULES]
    assert nn["centroid"] == pytest.approx(-147.55025477)
    assert nn["preview"] == pytest.approx(-147.56378813)
    assert rs["preview_cost"]["peak_traced_bytes"] > 0
    assert rs["centroid_ownership_cost"]["seconds"] >= 0
    fine = frac.saved(raw, blob, "O2", 2)["rules"][frac.RULES[1]]
    lo, hi = rs["integration_interval"]
    a, b = fine["integration_interval"]
    assert lo <= a < b <= hi
    with pytest.raises(ValueError):
        frac.saved(raw, (FIX/"benzene.npz").read_bytes(), "O2")


def test_truth_and_signal():
    expected = frac.cap_truth(2.4, False, .001)
    assert np.allclose(expected, [1.0485, 1.0515])
    for transverse in (2.4, 1.9):
        mesh = frac._cap(transverse, .2, .25, .001)
        for rule in frac.RULES:
            truth = frac.cap_truth(transverse, rule == frac.RULES[1], .001)
            _, preview = frac._compare(mesh, rule)
            assert preview[0] < preview[1]
            assert abs(np.diff(preview-truth).item()) < .0002


def test_phase_rotation_controls():
    d = frac.controls(phases=2, angles=(0, 45))
    assert len(d["rows"]) == 24 and d["synthetic"] and not d["claims_allowed"]
    for row in d["rows"]:
        assert len(row["gaps"]) == 2
        if "wrong_sign" in row:
            assert row["wrong_sign"][1] == 0
        else:
            assert row["gap_rmse"][1] < .0002


def test_cli_migration(capsys):
    args = ["--saved", str(FIX/"nitrite.json"), str(FIX/"nitrite.npz")]
    with pytest.raises(SystemExit):
        frac.main(args)
    with pytest.raises(SystemExit):
        frac.main(["--controls", "--depth", "1"])
    frac.main(args+["--site", "O3", "--depth", "0"])
    import json
    result = json.loads(capsys.readouterr().out)
    assert "analysis_key" not in result and "measurement_contract" not in result
    assert result["rules"]["radius_scaled"]["preview_cost"] is None
