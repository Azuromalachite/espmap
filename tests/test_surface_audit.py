"""CPU-only checks of saved fields and numerical controls."""
from pathlib import Path

import numpy as np
import pytest

from espmap import surface_audit as s

ROOT = Path(__file__).resolve().parents[1]/"fixtures"/"records"
STEMS = [ROOT/("Z3Z13-18OAc_"+x) for x in ("extended", "folded")]
RAW = [p.with_suffix(".json").read_bytes() for p in STEMS]
MESH = [p.with_suffix(".npz").read_bytes() for p in STEMS]


def test_saved_pair():
    d = s.audit(RAW, MESH, "head O", cap=1, tolerance=.01)
    detail = d["first_pair"]
    assert detail["stop"] == "tolerance_met"
    assert [r["depth"] for r in detail["trace"]] == [0, 1]
    lo, hi = detail["trace"][-1]["intervals"]["radius_scaled"]
    assert (hi+lo)/2 == pytest.approx(.122293878)
    assert (hi-lo)/2 == pytest.approx(.008488128)
    assert set(detail["missing"]) == {"conformational", "method", "basis", "solvent", "grid", "geometry_source"}
    assert all(f["evidence"] == "measured" for f in d["frames"])
    assert not d["claims_allowed"] and d["decision"] == "descriptive_only"
    assert d["wasserstein"][0][1] == d["wasserstein"][1][0] > 0
    assert d["wasserstein"][0][1] == pytest.approx(2.034252296)
    d["site"] = "<script>alert(1)</script>"
    html = s.dashboard(d)
    assert "<script>" not in html and "&lt;script&gt;" in html and "Depth 1" in html
    assert html.isascii()
    import json
    spec = json.loads((ROOT.parents[1]/"contracts"/"surface-audit.json").read_text(encoding="utf-8"))
    assert d["schema"] == spec["schema"] and set(spec["required_keys"]) <= set(d)


def test_distribution_controls():
    left = np.array([0., 2.]), np.array([1., 3.])
    same = np.array([2., 0., 2.]), np.array([2., 2., 4.])
    shifted = same[0]+3, same[1]
    assert s._distance(left, same) == pytest.approx(0)
    assert s._distance(left, shifted) == pytest.approx(3)
    assert s._distance(shifted, left) == pytest.approx(3)


def test_partition_free():
    from io import BytesIO
    with np.load(BytesIO(MESH[0])) as z:
        buf = BytesIO()
        np.savez(buf, **{k: z[k] for k in ("verts", "faces", "V")})
    fp, _ = s._surface(buf.getvalue(), False)
    assert fp == s._surface(MESH[0], False)[0]
    assert 0 < fp["negative_fraction"] < 1 and fp["area_A2"] > 0
    assert sorted(fp["q05_q50_q95"]) == fp["q05_q50_q95"]


def test_refusals():
    for opts in (dict(cap=True), dict(tolerance=float("nan")), dict(tolerance=0), dict(cap=5)):
        with pytest.raises(ValueError):
            s.audit(RAW, MESH, "head O", **opts)
    with pytest.raises(ValueError, match="mesh"):
        s.audit(RAW, MESH[::-1], "head O")
    with pytest.raises(ValueError, match="missing mesh"):
        s.audit(RAW, [None, MESH[1]], "head O")
    with pytest.raises(ValueError, match="duplicate"):
        s.audit(RAW+RAW[:1], MESH+MESH[:1], "head O")
    with pytest.raises(SystemExit):
        s.main(["--pair", str(STEMS[0])+".json", str(STEMS[0])+".npz", "--site", "head O"])


def test_limit(monkeypatch):
    def control(*args, **kwargs):
        return dict(attribution=dict(site_evaluable=True), changes={}, coverage={
            "boundary": dict(status="unavailable", reason="insufficient boundary support")})
    monkeypatch.setattr(s, "paired", control)
    d = s._adaptive(RAW, MESH, "head O", .001, 1, True)
    assert d["stop"] == "depth_limit" and len(d["trace"]) == 2
    assert d["trace"][-1]["intervals"] is None and "boundary" in d["missing"]
