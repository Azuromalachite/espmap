"""Saved-mesh regression. No C++ compiler needed for the default fast suite."""
import shutil
import subprocess

import numpy as np
import pytest

from bench import real_mesh as real


def test_six_mesh_panel():
    result = real.run()
    assert result["default_change"] == "HOLD" and not result["claims_allowed"]
    assert not result["reference_rebuilt"]
    assert len(result["preview_cost"]) == 6
    for panel in result["by_depth"].values():
        pooled = panel["pooled"]
        assert (pooled["wins"], pooled["count"]) == (113, 114)
        assert panel["without_C18"]["wins"] == panel["without_C18"]["count"] == 30
        assert panel["without_acetyl"]["wins"] == 109
        assert len(panel["by_molecule"]) == 5
        assert set(panel["by_rule"]) == set(real.RULES)
        assert all(panel["by_rule"][r]["count"] == 57 for r in real.RULES)
        assert all(m["rmse"][1] < m["rmse"][0] for m in panel["by_mesh"].values())
        assert panel["macro_rmse"][1] < panel["macro_rmse"][0]
        for case in panel["contrasts"].values():
            assert case["wins"] == case["count"] == 21
            assert not case["sign_disagreements"]
            assert [r["method"] for r in case["rank_disagreements"]] == ["centroid"]
    assert result["by_depth"]["8"]["pooled"]["rmse"] == pytest.approx([.02316737, .00124548], abs=1e-7)
    miss, = result["exceptions"]
    assert (miss["mesh"], miss["rule"], miss["site"]) == (real.EXT, "radius_scaled", "C17-H")
    import json
    spec = json.loads((real.HERE.parent/"contracts"/"real-mesh.json").read_text(encoding="utf-8"))
    assert result["schema"] == spec["schema"] and set(spec["required_keys"]) <= set(result)


def test_c17_curve():
    data = real.read(real.PIN.read_bytes())
    mesh = real.load_mesh(real.EXT, data["pins"][real.EXT])
    site = next(x for x in mesh[0] if x["label"] == "C17-H")
    centroid, _, _, target = data["means"][real.EXT]["radius_scaled"]["C17-H"]
    result = real.refine(mesh, site["atoms"])
    trace = result["trace"]
    assert result["stop"] == "tolerance_met" and len(trace) == 3
    assert abs(trace[0]["mean"]-target) > abs(centroid-target) > abs(trace[1]["mean"]-target)
    assert all(abs(r["mean"]-target) <= r["bound"] for r in trace)
    assert trace[-1]["bound"] <= .003 < trace[-2]["bound"]
    enolate = real.load_mesh("enolate", data["pins"]["enolate"])
    ids = next(s["atoms"] for s in enolate[0] if s["label"] == "C2")
    shifted = (*enolate[:4], enolate[4]+150., *enolate[5:])
    base = real.refine(enolate, ids, cap=0)
    assert base["stop"] == "depth_limit"
    before = base["trace"][0]
    after = real.refine(shifted, ids, cap=0)["trace"][0]
    assert before["mean"]+150 == pytest.approx(after["mean"])
    assert before["centered_bound"] == pytest.approx(after["centered_bound"])
    assert before["centered_bound"] < before["original_bound"]
    with pytest.raises(ValueError, match="bad controls"):
        real.refine(enolate, ids, target=True, cap=0)


def test_rank_ties_and_drift():
    gap, = real.ranks({"left": [1., 0., 0.], "right": [0., 0., 0.]})
    assert gap["method"] == "centroid"
    with pytest.raises(ValueError, match="fixture drift"):
        real.load_mesh("benzene", ["bad", "bad"])
    with pytest.raises(ValueError, match="conservation"):
        real.site_means(np.zeros((2, 2)), [], np.ones((1, 3, 4)), np.ones(1))


def test_reference_triangle(tmp_path):
    if not shutil.which("c++"):
        return  # The full reference rebuild is a separate qualification gate.
    exe = tmp_path/"reference"
    subprocess.run(["c++", "-std=c++17", str(real.HERE/"real_reference.cpp"), "-o", str(exe)], check=True)
    xyz = np.array([[0., 0., 0.], [2., 0., 0.]])
    tri = np.array([[[0., 0., 0., 0.], [2., 0., 0., 2.], [0., 2., 0., 0.]]])
    parts = real.reference(exe, 1, xyz, np.ones(2), tri, np.array([2.]))
    assert np.allclose(parts, [[1.5, 2/3], [.5, 2/3]])
    with pytest.raises(subprocess.CalledProcessError):
        real.reference(exe, 1, xyz, np.array([1., float("inf")]), tri, np.array([2.]))
    with pytest.raises(subprocess.CalledProcessError):
        real.reference(exe, 1, xyz, np.ones(2), tri, np.array([-1.]))
