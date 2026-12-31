"""PySCF DFT drivers, density evaluation, ESP, and ALIE kernels."""

import sys

import numpy as np

from espmap.constants import SOLVENTS, basis_is_small


def estimate_cost(spec, basis, charge=0, spin=0):
    """nao without running an SCF. gto.M is cheap; the SCF is not.

    spin is required: gto.M refuses an electron count inconsistent with it,
    so omitting it made the cost guard crash on every open-shell molecule.
    """
    from pyscf import gto
    m = gto.M(atom=spec, basis=basis, charge=charge, spin=spin,
              unit="Angstrom", verbose=0)
    return m.natm, m.nao


def total_dm(mf):
    """Total (alpha+beta) density matrix, whichever solver produced it.

    UKS make_rdm1() returns a (2, nao, nao) stack. Every consumer here wants
    the TOTAL density: rho on the grid and the ESP electronic term are both
    functions of rho_alpha + rho_beta.
    """
    dm = np.asarray(mf.make_rdm1())
    return dm[0] + dm[1] if dm.ndim == 3 else dm


def gpu_untested(spin=0, solvent=None, density_fit=False):
    """The parts of a --gpu run outside what bench/gpu_l4.json validated
    (closed shell, gas phase, density fitting). Empty means validated."""
    out = []
    if spin:
        out.append(f"an open shell (spin={spin}, UKS)")
    if solvent not in (None, "vacuum"):
        out.append(f"a PCM solvent ({solvent})")
    if not density_fit:
        out.append("exact integrals (no --density-fit)")
    return out


def run_scf(atom, basis="def2-tzvp", xc="b3lyp", charge=0, spin=0, verbose=0,
            solvent=None, density_fit=False, gpu=False):
    """Restricted for a closed shell, UNRESTRICTED when spin != 0.

    v3 built an RKS object whatever the spin. PySCF does not refuse: on
    O with spin=2 (nelec 5,3) RKS returned -74.998688 Ha against UKS
    -75.000759, i.e. a converged, plausible, physically meaningless number
    from a restricted wavefunction describing an open shell.

    density_fit is OFF by default and the error budget was measured without
    it. Measured since (bench/results.jsonl): it moves V_min/V_max by <= 0.02
    kcal/mol across 7 pairs up to 898 nao, always upward on V_max.

    gpu runs the SCF ONLY on GPU4PySCF and hands back a CPU object, so
    total_dm and everything downstream are unchanged. Validated once
    (bench/gpu_l4.json, at commits 2313965 and 183ccd7): RKS + density_fit,
    gas phase, decanoic acid, where V_min/V_max matched the CPU to <0.001
    kcal/mol. UKS, PCM and runs without density fitting are untested on the
    GPU, and say so (review 3 H9: the contract was written and not enforced).
    """
    if gpu:
        for why in gpu_untested(spin, solvent, density_fit):
            print(f"WARNING: --gpu with {why} is untested; validated only for "
                  f"closed-shell, gas-phase, density-fitted runs (bench/gpu_l4.json). "
                  f"Check one result against a CPU run before relying on it.",
                  file=sys.stderr)
        try:
            import gpu4pyscf  # noqa: F401
        except ImportError:
            raise RuntimeError("gpu=True needs gpu4pyscf (pip install "
                               "gpu4pyscf-cuda12x) and an NVIDIA GPU") from None
    from pyscf import dft, gto
    mol = gto.M(atom=atom, basis=basis, charge=charge, spin=spin,
                unit="Angstrom", verbose=verbose)
    mf = dft.UKS(mol) if spin else dft.RKS(mol)
    if density_fit:
        mf = mf.density_fit()
    mf.xc = xc
    if solvent is not None:
        eps = SOLVENTS[solvent] if isinstance(solvent, str) else float(solvent)
        if eps is not None:
            mf = mf.PCM()                 # polarises the solute density
            mf.with_solvent.eps = eps
    mf.grids.level = 3
    if gpu:
        mf = mf.to_gpu()
    mf.kernel()
    if not mf.converged:
        raise RuntimeError(f"SCF did not converge ({basis}/{xc}"
                           f"{', spin=%d' % spin if spin else ''})")
    if gpu:
        mf = mf.to_cpu()    # np.asarray in total_dm refuses CuPy arrays
    if basis_is_small(basis):
        print(f"WARNING: {basis} is double-zeta or smaller. Measured error on "
              f"the chlorobenzene sigma-hole V_max is +3.5 kcal/mol relative to "
              f"def2-TZVPP.\n         Adequate for a picture; do not quote a "
              f"number from it.", file=sys.stderr)
    return mol, mf


def density_on_grid(mol, dm, origin, n, spacing, block=20000):
    from pyscf.dft import numint
    ax = [origin[i] + np.arange(n[i]) * spacing for i in range(3)]
    X, Y, Z = np.meshgrid(*ax, indexing="ij")
    pts = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)
    rho = np.empty(len(pts))
    for s in range(0, len(pts), block):
        ao = numint.eval_ao(mol, pts[s:s + block], deriv=0)
        rho[s:s + block] = numint.eval_rho(mol, ao, dm, xctype="LDA")
    return rho.reshape(n)


def esp_at_points(mol, dm, pts, mem_budget_gb=0.5):
    """V(r) in Hartree/e at arbitrary points (bohr).

        V(r) = sum_A Z_A/|r-R_A|  -  integral rho(r')/|r-r'| d3r'

    int1e_grids returns the POSITIVE Coulomb kernel <u|1/|r-r'||v>, so the
    electronic term is SUBTRACTED. Getting this backwards produces a map that
    looks entirely plausible and is sign-inverted; --selftest asserts it.

    F5: chunk is sized from nao, not fixed. The allocation is
    (chunk, nao, nao) float64, quadratic in basis size.
    """
    pts = np.asarray(pts, float)
    V = np.zeros(len(pts))
    for A in range(mol.natm):
        d = np.linalg.norm(pts - mol.atom_coord(A), axis=1)
        V += mol.atom_charge(A) / np.maximum(d, 1e-12)

    chunk = int(mem_budget_gb * 1e9 / (8 * mol.nao ** 2))
    chunk = max(16, min(chunk, 2000))
    for s in range(0, len(pts), chunk):
        ints = mol.intor("int1e_grids", grids=pts[s:s + chunk])
        V[s:s + chunk] -= np.einsum("pij,ij->p", ints, dm)
    return V


class ALIEUnbound(ValueError):
    """An occupied orbital at or above zero energy: the system is unbound in
    this model (a gas-phase anion), and no ionisation energy exists to
    average. Code ALIE_UNBOUND."""
    code = "ALIE_UNBOUND"


def alie_at_points(mol, mf, pts, mem_budget_gb=0.5):
    """Average local ionisation energy (Hartree) at arbitrary points (bohr).

        I(r) = sum_i n_i |psi_i(r)|^2 (-e_i)  /  sum_i n_i |psi_i(r)|^2

    over occupied orbitals (Sjoberg et al. 1990; docs/p4-spec.md section 1),
    evaluated at the surface vertices like esp_at_points, never on a grid.
    RKS weights each spatial orbital by its occupation (2); UKS sums alpha and
    beta separately with occupation 1, so the denominator is rho_a + rho_b,
    as total_dm gives (invariant 5). Orbital energies are Kohn-Sham, so I
    depends on the functional far more than V does.

    -e_i, not |e_i| as Sjoberg 1990 writes it: the two agree for a bound
    system, and |e| turned a gas-phase anion's positive HOMO into a
    plausible ALIE (enolate, def2-SVP: 2.19 eV, review 6 S9). Any occupied
    orbital at or above zero raises ALIEUnbound instead.

    The one-orbital identity -- a single occupied orbital gives I = -e_1
    everywhere, whatever the basis -- is asserted in --selftest.
    """
    from pyscf.dft import numint
    pts = np.asarray(pts, float)
    C, e, n = (np.asarray(x, dtype=float) for x in (mf.mo_coeff, mf.mo_energy, mf.mo_occ))
    if C.ndim == 2:                     # RKS: one spin channel
        C, e, n = C[None], e[None], n[None]
    top = max(float(es[ns > 0].max()) for es, ns in zip(e, n) if (ns > 0).any())
    if top >= 0:
        raise ALIEUnbound(f"highest occupied orbital at {top * HA2EV:+.2f} eV: unbound "
                          f"in this model; compute it in solvent, or report no ALIE")
    chunk = max(16, min(int(mem_budget_gb * 1e9 / (8 * 2 * mol.nao)), 20000))
    out = np.empty(len(pts))
    for s in range(0, len(pts), chunk):
        ao = numint.eval_ao(mol, pts[s:s + chunk], deriv=0)
        num = np.zeros(len(ao))
        den = np.zeros(len(ao))
        for Cs, es, ns in zip(C, e, n):
            occ = ns > 0
            w = (ao @ Cs[:, occ]) ** 2 * ns[occ]    # n_i |psi_i|^2 at each point
            num += w @ -es[occ]
            den += w.sum(axis=1)
        # NaN where no occupied orbital reaches the point (den underflows to 0,
        # e.g. 25 A out); never on a rho = 0.002 vertex
        out[s:s + chunk] = np.divide(num, den, out=np.full(len(num), np.nan), where=den > 0)
    return out


def reaction_field_at_points(mf, pts):
    """Potential (Hartree/e) of the PCM surface charges at points (bohr).

    esp_at_points gives the potential of the PCM-POLARISED SOLUTE; the
    solvent's own response, the apparent surface charges on the cavity, is a
    second term. Review 3 H7: on the chlorobenzene sigma-hole the two
    conventions give solvent shifts of opposite sign, and only one was stated.
    PySCF's charges are Gaussian-smeared (exponent charge_exp; the
    switching/Gaussian scheme of Lange & Herbert 2010 and York & Karplus 1999,
    as cited in pyscf/solvent/pcm.py), so each contributes q erf(zeta r) / r:
    finite at a vertex that sits near the cavity, where a bare point charge
    would blow up.
    """
    from scipy.special import erf
    ws = mf.with_solvent
    q = np.asarray(ws._intermediates["q"]).ravel()
    centres = ws.surface["grid_coords"]
    zeta = ws.surface["charge_exp"]
    pts = np.asarray(pts, float)
    V = np.zeros(len(pts))
    for s in range(0, len(pts), 2000):
        d = np.linalg.norm(pts[s:s + 2000, None, :] - centres[None], axis=2)
        with np.errstate(invalid="ignore", divide="ignore"):
            k = np.where(d > 1e-12, erf(zeta * d) / d, 2.0 * zeta / np.sqrt(np.pi))
        V[s:s + 2000] = k @ q
    return V


HA2EV = 27.211386


def frontier_orbitals_eV(mf):
    """(HOMO, LUMO) in eV; for UKS the highest occupied and lowest virtual
    over both spins. LUMO is None when the basis has no virtual orbital."""
    e = np.atleast_2d(np.asarray(mf.mo_energy, dtype=float))
    occ = np.atleast_2d(np.asarray(mf.mo_occ, dtype=float))
    virt = e[occ == 0]
    return (float(e[occ > 0].max()) * HA2EV,
            float(virt.min()) * HA2EV if virt.size else None)


def unbound_anion_warning(mf, charge, solvent):
    """A gas-phase anion whose HOMO is above zero has an electron the basis
    is holding in place: in a complete basis it would leave. Its surface
    potential then depends on how diffuse the basis is rather than on the
    chemistry. A continuum binds it, so name --solvent as the remedy."""
    if charge >= 0 or solvent:
        return None
    homo = frontier_orbitals_eV(mf)[0]
    if homo <= 0:
        return None
    return (f"gas-phase anion with HOMO {homo:+.2f} eV: the outer "
            f"electron is unbound and held only by the basis, so the map tracks "
            f"the basis set, not the molecule. Compute it in a continuum "
            f"(--solvent water) or as the neutral/protonated form.")


def electronic_report(mf, charge, solvent):
    """results.electronic: frontier orbitals and the problems that make the
    electronic structure, and so the map, not the molecule's. Review 5 R3:
    the unbound-anion condition was a stderr warning, and the record of a
    gas-phase acetate at def2-SVP (HOMO +0.17 eV) said validity all true."""
    homo, lumo = frontier_orbitals_eV(mf)
    warn = unbound_anion_warning(mf, charge, solvent)
    # each problem leads with a stable code, so a consumer branches on the
    # code, not the prose (as gate findings do)
    return dict(homo_eV=homo, lumo_eV=lumo,
                problems=[f"UNBOUND_ANION_GAS: {warn}"] if warn else [])
