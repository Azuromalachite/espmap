"""Offline CURVE controls, including cancellation and holdout isolation."""
import numpy as np
import pytest

from bench import curve as c


def example():
    p = np.array([[0., 0., 0.], [2., 0., 0.], [0., 2., 0.]])
    f = np.array([[0, 1, 2]])
    x = np.array([[.5, 0., 0.], [2., 0., 0.]])
    v = p[:, 0]+2*p[:, 1]
    return [], p, f, x, v, np.array([.5, 1.]), np.column_stack([p, v])[f], np.array([2.])


def test_quarter_disk_moment_and_complement():
    _, _, _, x, _, r, t, _ = example()
    assert np.allclose(c.circular_pair(t[0], x, r**-2), [np.pi/4, 1.])
    assert np.allclose(c.circular_pair(t[0, ::-1], x[::-1], r[::-1]**-2), [2-np.pi/4, 3.])
    with pytest.raises(ValueError):
        c.circular_pair(t[0], x, np.ones(2))


def test_bias_identity():
    _, p, _, x, _, r, t, _ = example()
    scores, _, _, bias = c.candidates(t, x, r**-2)
    b = np.array([.2, .3, .5])
    variance = b@(p*p).sum(1)-np.sum((b@p)**2)
    direct = ((b@p-x)**2).sum(1)/r**2
    assert np.allclose(b@scores[0]-direct, variance/r**2)
    assert bias[0] == pytest.approx(16/12)


def test_matched_transfers_and_equal_radius_control():
    mesh = example()
    scaled = c.audit(mesh, [0], 6)
    assert scaled["pairs"][0]["area"] < 0
    assert scaled["max_abs_area_moment"][0] < .01
    assert c.audit(mesh, [0], 5, scaled=False)["pairs"] == []
    with pytest.raises(ValueError):
        c.audit(mesh, [0], 9)


def test_offset_and_budget():
    mesh = example()
    keep = c.contenders(mesh[6], mesh[3], mesh[5]**-2)
    a, rows, n = c.predict(mesh, [0], keep)
    shifted = list(mesh)
    shifted[4] = mesh[4]+30
    shifted[6] = mesh[6]+np.array([0, 0, 0, 30])
    b, other, _ = c.predict(shifted, [0], keep)
    assert n == 1 and b-a == pytest.approx(30.)
    assert len(rows) == 9
    for u, v in zip(rows, other):
        assert u["selection"] == v["selection"]
        assert v["mean"]-u["mean"] == pytest.approx(30.)
        assert u["bound"] == pytest.approx(v["bound"])


def test_holdout_no_leakage_or_unmatched_cost():
    def row(group, means):
        return dict(identity=group, mesh=group, eligible=1, reference=0., drift=0.,
                    preview=5., site="A", results=[dict(method=m, fraction=.15, faces=1, mean=y)
                                                  for m, y in zip(c.METHODS, means)])
    rows = [row("C18", [1, 2, 3]), row("C18", [1, 2, 3]), row("other", [2, 1, 3])]
    for y in (1., 100.):
        rows[0]["reference"] = y
        ev = c.evaluate(rows, .15)
        assert ev["held_out"]["C18"]["chosen"] == "shell"
        assert set(ev["losses_by_method"]) == set(c.METHODS)
        assert ev["budget_model"]["ranking_overhead_excluded"] is True
        assert set(ev["held_out"]["C18"]["relative_rmse"]) == {"preview", *c.METHODS}
    rows[1]["results"][0]["faces"] = 2
    with pytest.raises(ValueError, match="unmatched"):
        c.evaluate(rows, .15)


def test_pinned_c17():
    data = c.read(c.PIN.read_bytes())
    mesh = c.load_mesh(c.EXT, data["pins"][c.EXT])
    ids = next(s["atoms"] for s in mesh[0] if s["label"] == "C17-H")
    check = c.audit(mesh, ids, 6)
    assert check["cancellation"][0] > .99
    assert check["means"][2] == pytest.approx(data["means"][c.EXT][c.RULES[1]]["C17-H"][2], abs=1e-8)
    assert {p["preview"] for p in check["pairs"] if p["contribution"] > .0004} == {16, 17}
    y, rows, n = c.predict(mesh, ids, c.contenders(mesh[6], mesh[3], mesh[5]**-2))
    ref = data["means"][c.EXT][c.RULES[1]]["C17-H"][-1]
    assert n == 155 and rows[0]["faces"] == 24
    assert abs(rows[0]["mean"]-ref) < .00025 < abs(y-ref)
    import json
    contracts_dir = c.PIN.parent.parent/"contracts"
    for name in ("partition-scan", "surface-audit", "uq", "symmetry", "fractional", "fractional-controls", "real-mesh", "curve"):
        spec = json.loads((contracts_dir/f"{name}.json").read_text(encoding="utf-8"))
        assert spec["target"] == "0.4.0" and spec["stage"] == "draft" and spec["claims_allowed"] is False
        assert spec["schema"].startswith("espmap.") and "schema" in spec["required_keys"]
