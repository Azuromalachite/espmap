"""Fast, zero-SCF unit tests for core espmap physical and geometric invariants.

Provides sub-second regression and mutation-kill coverage for invariants that
otherwise only execute during slow SCF runs (total_dm alpha+beta summation,
esp_at_points Coulomb sign convention, surface clipping/open-edge detection,
sign-change scale threshold, Bondi surface partitioning, and GPU validation).
"""

import numpy as np

import esp_map as em


class _FakeMF:
    def __init__(self, dm):
        self._dm = dm

    def make_rdm1(self):
        return self._dm


class _FakeNeutralAtomMol:
    """Minimal neutral 1-atom mock (Z = 2, 1 basis function, dm = [[2.0]])
    whose exact Coulomb kernel at distance r is 1/r, so exact V(r) == 0."""

    natm = 1
    nao = 1

    def atom_coord(self, idx):
        assert idx == 0
        return np.array([0.0, 0.0, 0.0])

    def atom_charge(self, idx):
        assert idx == 0
        return 2.0

    def intor(self, name, grids):
        assert name == "int1e_grids"
        r = np.linalg.norm(grids, axis=1)
        return (1.0 / np.maximum(r, 1e-12))[:, None, None]


def test_total_dm_sums_uks_alpha_and_beta_and_preserves_rks():
    rks = np.array([[1.5, 0.2], [0.2, 0.5]])
    assert np.allclose(em.total_dm(_FakeMF(rks)), rks)

    alpha = np.array([[1.0, 0.1], [0.1, 0.4]])
    beta = np.array([[0.5, -0.1], [-0.1, 0.2]])
    uks = np.stack([alpha, beta], axis=0)
    got = em.total_dm(_FakeMF(uks))
    assert got.shape == (2, 2)
    assert np.allclose(got, alpha + beta)


def test_esp_at_points_subtracts_positive_electronic_coulomb_kernel():
    mol = _FakeNeutralAtomMol()
    dm = np.array([[2.0]])
    pts = np.array([[5.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 25.0]])
    V = em.esp_at_points(mol, dm, pts)
    # Neutral atom: nuclear (+2/r) minus electronic (2/r) cancels to 0.
    # A flipped sign yields +4/r (> 0.15 Ha at 25 bohr).
    assert np.allclose(V, 0.0, atol=1e-12)


def test_gpu_untested_flags_open_shell_solvent_and_exact_integrals():
    assert em.gpu_untested(spin=0, solvent=None, density_fit=True) == []
    assert em.gpu_untested(spin=0, solvent="vacuum", density_fit=True) == []
    assert any("density-fit" in w for w in em.gpu_untested(spin=0, solvent=None, density_fit=False))
    assert any("open shell" in w for w in em.gpu_untested(spin=2, solvent=None, density_fit=True))
    assert any("PCM" in w for w in em.gpu_untested(spin=0, solvent="water", density_fit=True))


def test_sign_change_threshold_rejects_knife_edge_minority_sign():
    # Minority sign is 0.01 / 100 = 1e-4 << SIGN_CHANGE_MIN (0.05) -> sequential
    V_tiny = np.array([-0.01, 50.0, 100.0])
    assert em.sign_change_ratio(V_tiny) < em.SIGN_CHANGE_MIN
    _, kind, _ = em.choose_scale(V_tiny)
    assert kind == "sequential"

    # Minority sign is 20 / 100 = 0.20 > SIGN_CHANGE_MIN -> diverging
    V_div = np.array([-20.0, 0.0, 100.0])
    _, kind2, _ = em.choose_scale(V_div)
    assert kind2 == "diverging"


def test_mesh_topology_and_surface_problems_catch_open_and_clipped_surfaces():
    # Closed tetrahedron (4 triangles, 6 edges each shared by 2 faces)
    closed_faces = np.array([[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]])
    topo_closed = em.mesh_topology(closed_faces)
    assert topo_closed["closed"] is True
    assert topo_closed["open_edges"] == 0

    # Open mesh (remove 1 face -> 3 boundary edges)
    open_faces = closed_faces[:3]
    topo_open = em.mesh_topology(open_faces)
    assert topo_open["closed"] is False
    assert topo_open["open_edges"] == 3

    probs_open, _ = em.surface_problems(topo_open, face_max_rho=0.0, iso=0.002)
    assert any("OPEN" in p for p in probs_open)

    probs_clip, _ = em.surface_problems(topo_closed, face_max_rho=0.005, iso=0.002)
    assert any("CLIPPED" in p for p in probs_clip)


def test_partition_surface_radius_scaled_uses_bondi_division():
    # Put triangle centroid at x = 1.4 between H (r=1.20) at x=0 and Br (r=1.85) at x=3.0:
    # nearest nucleus: d_H = 1.4 < d_Br = 1.6 -> atom 0 (H)
    # radius_scaled: d_H/1.20 = 1.167 > d_Br/1.85 = 0.865 -> atom 1 (Br)
    P = np.array([[1.4, 0.0, 0.0], [1.4, 0.1, 0.0], [1.4, -0.1, 0.0]])
    faces = np.array([[0, 1, 2]])
    coords = np.array([[0.0, 0.0, 0.0], [3.0, 0.0, 0.0]])
    symbols = ["H", "Br"]
    assert int(em.partition_surface(P, faces, coords, symbols, "nearest_nucleus")[0]) == 0
    assert int(em.partition_surface(P, faces, coords, symbols, "radius_scaled")[0]) == 1


def test_build_maps_orients_cmcrameri_both_ways_and_fails_closed(monkeypatch):
    import sys
    import types
    import pytest
    from matplotlib.colors import LinearSegmentedColormap as LSC

    warm_to_cool = LSC.from_list("w2c", ["#803010", "#f0f0f0", "#103080"])
    cool_to_warm = warm_to_cool.reversed()
    gray = LSC.from_list("gray", ["#202020", "#808080", "#e0e0e0"])
    seq = LSC.from_list("seq", ["#101010", "#f0f0f0"])

    fake_cm = types.SimpleNamespace(
        vik=cool_to_warm,
        broc=warm_to_cool,
        cork=cool_to_warm,
        lajolla=seq,
        batlow=seq,
    )
    fake_pkg = types.SimpleNamespace(cm=fake_cm)
    monkeypatch.setitem(sys.modules, "cmcrameri", fake_pkg)
    maps = em.build_maps()
    for name in ("vik", "broc", "cork"):
        lo, hi = maps[name](0.0), maps[name](1.0)
        assert lo[0] > lo[2] and hi[2] > hi[0], name

    fake_cm.broc = gray
    with pytest.raises(RuntimeError, match="warm/cool diverging"):
        em.build_maps()


def test_layered_package_facade_version_doc_and_module_cli(monkeypatch):
    import os
    import subprocess
    import sys
    from pathlib import Path

    import espmap
    from espmap import constants as _c
    from espmap import electronic as _e

    assert espmap.__version__ == _c.__version__ == em.__version__
    assert em.__doc__ is _c.CLI_DESCRIPTION

    sentinel = object()
    monkeypatch.setattr(em, "run_scf", sentinel)
    assert _e.run_scf is sentinel

    monkeypatch.setattr(em, "__version__", "9.9.9-test")
    assert espmap.__version__ == "9.9.9-test"
    assert em.code_identity()["espmap_version"] == "9.9.9-test"

    env = dict(os.environ)
    src_dir = str(Path(espmap.__file__).resolve().parents[1])
    env["PYTHONPATH"] = src_dir + (os.pathsep + env["PYTHONPATH"] if env.get("PYTHONPATH") else "")
    proc = subprocess.run(
        [sys.executable, "-m", "espmap", "--help"],
        capture_output=True,
        text=True,
        encoding="utf-8",
        env=env,
        timeout=30,
        check=False,
    )
    assert proc.returncode == 0
    assert "--smiles" in proc.stdout
