"""Built-in physics and colormap orientation self-test."""

import numpy as np

from espmap import electronic as _mod_electronic
from espmap.colormaps import SEQUENTIAL, build_maps
from espmap.constants import BOHR, HA2KCAL
from espmap.electronic import HA2EV, alie_at_points, esp_at_points, total_dm


def selftest(basis="def2-svp"):
    """F7: the v1 sign error was caught by hand. Now it is an assertion.

    Water, B3LYP. The windows are deliberately wide enough to pass at any sane
    basis and narrow enough that a kernel-sign flip or a units error fails by
    orders of magnitude.
    """
    water = "O 0.0 0.0 0.1173; H 0.0 0.7572 -0.4692; H 0.0 -0.7572 -0.4692"
    mol, mf = _mod_electronic.run_scf(water, basis=basis)
    dm = total_dm(mf)
    B = 1.0 / BOHR
    probes = {
        "lone pair, +z 1.5 A from O": (np.array([0.0, 0.0, 1.6173]), (-70.0, -30.0)),
        "1.0 A beyond an O-H bond": (np.array([0.0, 1.546, -1.055]), (35.0, 80.0)),
        "far field, 25 A": (np.array([0.0, 0.0, 25.0]), (-2.0, 2.0)),
    }
    pts = np.array([p for p, _ in probes.values()]) * B
    V = esp_at_points(mol, dm, pts) * HA2KCAL
    ok = True
    print(f"--- selftest, B3LYP/{basis}, water ---")
    for (label, (_, (lo, hi))), v in zip(probes.items(), V):
        good = lo <= v <= hi
        ok &= good
        print(f"  {'PASS' if good else 'FAIL'}  {label:30s} {v:+8.2f} kcal/mol   "
              f"expect [{lo:+.0f}, {hi:+.0f}]")
    good = bool(V[0] < 0 < V[1])
    ok &= good
    print(f"  {'PASS' if good else 'FAIL'}  lone pair negative AND donor H positive")

    # ALIE (P4): exact identities, so a wrong sign on e or a dropped spin
    # channel fails by far more than rounding
    near = pts[:2]                      # the 25 A probe is outside every orbital
    I = alie_at_points(mol, mf, near) * HA2EV
    good = bool(np.all(np.isfinite(I)) and np.all(I > 0))
    ok &= good
    print(f"  {'PASS' if good else 'FAIL'}  ALIE positive at the probes "
          f"({', '.join(f'{x:.2f}' for x in I)} eV)")
    for label, atom, spin in (("H2, RKS, one doubly occupied orbital",
                               "H 0 0 0; H 0 0 0.74", 0),
                              ("H atom, UKS, one alpha orbital", "H 0 0 0", 1)):
        m1, f1 = _mod_electronic.run_scf(atom, basis=basis, spin=spin)
        e = np.atleast_2d(np.asarray(f1.mo_energy))
        occ = np.atleast_2d(np.asarray(f1.mo_occ)) > 0
        want = float(-e[occ].max())
        got = alie_at_points(m1, f1, near)
        good = bool(np.allclose(got, want, rtol=0, atol=1e-10))
        ok &= good
        print(f"  {'PASS' if good else 'FAIL'}  ALIE = -e_1 everywhere: {label} "
              f"(max dev {np.abs(got - want).max():.1e} Ha)")

    # review 6 S18: the identities above cannot see a dropped beta channel,
    # beta given alpha's energies, or a skipped chunk. OH radical (UKS, its
    # alpha and beta orbitals differ), 40 points, 16 per chunk, against the
    # definition evaluated directly per spin.
    from pyscf.dft import numint
    m1, f1 = _mod_electronic.run_scf("O 0 0 0; H 0 0 0.97", basis=basis, spin=1)
    rng = np.random.default_rng(0)
    probes = rng.normal(scale=1.8, size=(40, 3))
    ao = numint.eval_ao(m1, probes)
    num = den = 0.0
    for C, e, n in zip(f1.mo_coeff, f1.mo_energy, f1.mo_occ):
        w = (ao @ C[:, n > 0]) ** 2 * n[n > 0]
        num, den = num + w @ -e[n > 0], den + w.sum(axis=1)
    got = alie_at_points(m1, f1, probes, mem_budget_gb=16 * 8 * 2 * m1.nao / 1e9)
    good = bool(np.allclose(got, num / den, rtol=0, atol=1e-10))
    ok &= good
    print(f"  {'PASS' if good else 'FAIL'}  ALIE = direct definition: OH radical, UKS, "
          f"40 points in chunks of 16 (max dev {np.abs(got - num / den).max():.1e} Ha)")

    # colormap orientation. Caught two inverted sequential maps when added;
    # the convention is intense/warm = electron-rich on every scale.
    def _lum(c):
        return 0.2126 * c[0] + 0.7152 * c[1] + 0.0722 * c[2]
    cmaps = build_maps()
    for name, cmap in sorted(cmaps.items()):
        lo, hi = np.array(cmap(0.0)[:3]), np.array(cmap(1.0)[:3])
        if name in SEQUENTIAL:          # t=0 is V_min, which must be darkest
            good = _lum(lo) < _lum(hi)
            why = "V_min darkest"
        else:                           # t=0 is the negative end, which must be warm
            good = lo[0] > lo[2] and hi[2] > hi[0]
            why = "negative end warm, positive end cool"
        ok &= good
        print(f"  {'PASS' if good else 'FAIL'}  cmap {name:9s} {why}")

    print("selftest:", "PASS" if ok else "FAIL")
    return 0 if ok else 1
