"""Analytic controls and pinned saved-field replay only."""
from pathlib import Path

import numpy as np
import pytest

from espmap import uq

ROOT = Path(__file__).resolve().parents[1]


def test_cdf_flat_ties_and_crossing():
    zero = ([[0, 0, 0]], [1])
    triangle = ([[-1, 1, 1]], [1])
    d = uq.continuous(triangle, zero)
    assert d["frames"][0]["negative_fraction"] == pytest.approx(.25)
    assert d["continuous_W1"] == pytest.approx(.5)
    assert d["face_W1"] == pytest.approx(1/3)
    assert uq.continuous(zero, triangle)["continuous_W1"] == pytest.approx(.5)
    assert uq.continuous(zero, zero)["continuous_W1"] == 0
    mirror = ([[-1, -1, 1]], [1])
    assert uq.continuous(mirror, zero)["frames"][0]["negative_fraction"] == pytest.approx(.75)
    a, b, c, h = map(np.array, [[.1875], [-1.], [1.], [1.]])
    assert uq._absolute_integral(a, b, c, h)[0] == pytest.approx(1/16)
    # Subnormal quadratic coefficient must not crash or drop interior linear root.
    for eps in (0., 1e-17, 1e-310):
        sa, sb, sc, sh = map(np.array, [[-.2], [.5], [eps], [1.]])
        assert uq._absolute_integral(sa, sb, sc, sh)[0] == pytest.approx(.13)


def test_subdivision_invariance():
    f = ([[-1, 0, 2]], [1])
    split = ([[-1, -.5, .5], [-.5, 0, 1], [.5, 1, 2], [-.5, .5, 1]], [1]*4)
    d = uq.continuous(f, split)
    assert d["continuous_W1"] == pytest.approx(0, abs=1e-12)
    assert d["face_W1"] > .1


def test_archive_holdout():
    d = uq.controls(ROOT/"bench")
    assert (len(d["rows"]), d["reversals"], d["growing"]) == (32, 13, 8)
    assert not d["transferable"]
    assert sum(f["covered"] for f in d["folds"]) == 30
    for f in d["folds"]:
        train = [abs(x["values"][2]-x["values"][1]) for x in d["rows"]
                 if x["molecule"] != f["held_out"]]
        assert f["width"] == 2*max(train)
    assert uq._grid([1, 2, 1])["extrapolation"] is None
    assert uq._grid([2+h*h for h in (.26, .2, .16)])["extrapolation"]["diagnostic_limit"] == pytest.approx(2)


def test_adversary_and_partial_identification():
    def row(x):
        return dict(means=[0, x], interval=[x-.01, x+.01], bound=.01)
    for signs in ([1, 2], [-2, -1], [-1, 2]):
        d = uq.stress(list(map(row, signs)), .02, .1)
        w = d["adversary"]
        a, b = w["offsets_at_edge"]
        assert w["closest_edge"]+b-a == pytest.approx(0)
        assert w["per_side_to_touch_zero"] == pytest.approx(.495)
        assert ("DIRECTION_STABLE" in d["labels"]) == (signs[0]*signs[1] > 0)
        assert w["hull_straddles_zero"] == (signs[0]*signs[1] <= 0)
    with pytest.raises(ValueError):
        uq.stress([row(1)], True, .1)
    assert uq.stress([row(1), dict(interval=None)], .01, .1)["envelope"] is None
    for sign in [-1, 1]:
        d = uq.dependence([[1, sign], [-1, -sign]])
        assert d["observed_sd"] == d["sd_bounds"][int(sign < 0)]


def test_pinned_uq():
    files = [ROOT/"fixtures"/"records"/("Z3Z13-18OAc_"+x) for x in ("extended", "folded")]
    raw, meshes = [[p.with_suffix(ext).read_bytes() for p in files] for ext in (".json", ".npz")]
    with pytest.raises(ValueError):
        uq.audit(raw, meshes, "head O", extra=[float("nan")])
    d = uq.audit(raw, meshes, "head O", depth=0)
    assert not d["claims_allowed"] and d["archive"] is None
    assert "NUMERICALLY_CONVERGED" not in d["diagnostics"]["labels"]
    assert d["surface"]["continuous_W1"] == pytest.approx(2.033735918, abs=1e-7)
    assert d["H_angstrom"] == [1.09, 1.2]
    assert d["scenarios"][1]["interval"][0] < .100757 < d["scenarios"][1]["interval"][1]
    import json
    spec = json.loads((ROOT/"contracts"/"uq.json").read_text(encoding="utf-8"))
    assert d["schema"] == spec["schema"] and set(spec["required_keys"]) <= set(d)
