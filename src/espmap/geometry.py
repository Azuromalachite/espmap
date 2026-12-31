"""RDKit SMILES embedding, MMFF94s minimisation, and coordinate classification."""

import numpy as np


def from_smiles(smiles, n_confs=20, seed=0xC0FFEE, max_iters=2000):
    """SMILES -> (PySCF atom string, info dict) via ETKDGv3 + MMFF94s.

    seed is REQUIRED in effect: ETKDG is stochastic and an unseeded run makes
    the whole pipeline non-deterministic for the same input.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit could not parse SMILES: {smiles!r}")
    mol = Chem.AddHs(mol)
    # one embedding implementation, shared with from_file: v3 had two copies
    best, ff, spread, n_emb, n_conv, _ = _embed_and_minimise(mol, n_confs, seed,
                                                             max_iters=max_iters)
    info = dict(forcefield=ff, n_embedded=n_emb, n_converged=n_conv,
                e_spread=spread,
                charge=Chem.GetFormalCharge(mol),
                n_radical=int(sum(a.GetNumRadicalElectrons() for a in mol.GetAtoms())),
                formula=Chem.rdMolDescriptors.CalcMolFormula(mol),
                n_rot=int(AllChem.CalcNumRotatableBonds(mol)), seed=seed,
                source="3D generated from SMILES by ETKDGv3", n_found=1,
                smiles=smiles, mol=mol, h_source=_h_source(mol, 0, True))
    return _mol_to_spec(mol, best), info


def _h_source(mol, n_supplied, relaxed):
    """Per atom: None for heavy atoms; for hydrogens 'supplied' (index below
    n_supplied: AddHs appends), else 'generated_relaxed' or 'generated'. The
    site block flags a polar H that was not supplied (spec section 4)."""
    return [None if a.GetAtomicNum() > 1 else
            "supplied" if a.GetIdx() < n_supplied else
            "generated_relaxed" if relaxed else "generated"
            for a in mol.GetAtoms()]


def conformer_note(n_rot, e_spread):
    """The warning printed for a generated conformer of a flexible molecule.

    A function so tests/test_claims.py can check its numbers against the
    measurements in bench/: this text once kept a claim (~1 kcal/mol, from
    glycerol) for a day after the C18 data had disproved it.
    """
    return (f"note: {n_rot} rotatable bond(s), force-field conformer spread "
            f"{e_spread:.1f} kcal/mol. This map is ONE conformer (the "
            f"lowest-energy one). Measured: among extended conformers the ESP "
            f"extrema move ~1 kcal/mol, but a molecule that can fold onto "
            f"itself can move them much more (5.2 kcal/mol on V_min for a C18 "
            f"acetate) and the surface shape changes either way. For a long "
            f"flexible molecule, sample shape-diverse conformers before quoting "
            f"a number.")


def _mol_to_spec(mol, conf_id=-1):
    conf = mol.GetConformer(conf_id)
    syms = [a.GetSymbol() for a in mol.GetAtoms()]
    return "; ".join(
        f"{s} {conf.GetAtomPosition(i).x:.6f} {conf.GetAtomPosition(i).y:.6f} "
        f"{conf.GetAtomPosition(i).z:.6f}" for i, s in enumerate(syms))


def _embed_and_minimise(mol, n_confs, seed, max_iters=2000):
    """ETKDGv3 + MMFF94s over n_confs, embedded into mol. Returns (best_conf_id,
    forcefield, spread, n_embedded, n_converged, converged), where converged
    is [(conf_id, energy)] for every conformer the force field converged, in
    embedding order: a single map uses the best one, an ensemble
    (select_ensemble) chooses among all of them. The only embedder
    (invariant 1)."""
    from rdkit.Chem import AllChem
    p = AllChem.ETKDGv3()
    p.randomSeed = seed
    p.useSmallRingTorsions = True
    cids = AllChem.EmbedMultipleConfs(mol, numConfs=n_confs, params=p)
    if len(cids) == 0:
        raise RuntimeError("RDKit could not embed any conformer")
    if AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s") is None:
        res = AllChem.UFFOptimizeMoleculeConfs(mol, maxIters=max_iters)
        ff = "UFF (MMFF94s has no parameters for this molecule)"
    else:
        res = AllChem.MMFFOptimizeMoleculeConfs(mol, mmffVariant="MMFF94s",
                                                maxIters=max_iters)
        ff = "MMFF94s"
    ok = np.array([r[0] for r in res])
    en = np.where(ok == 0, np.array([r[1] for r in res], float), np.inf)
    if not np.isfinite(en).any():
        raise RuntimeError("no conformer converged under the force field")
    fin = en[np.isfinite(en)]
    converged = [(int(c), float(e)) for c, e in zip(cids, en) if np.isfinite(e)]
    return (int(cids[int(np.argmin(en))]), ff, float(fin.max() - fin.min()),
            len(cids), int((ok == 0).sum()), converged)


def coordinate_kind(mol, fmt, tol=0.03):
    """What the coordinates in a file are: "none", "geometry", "drawing", or
    "ambiguous" (which the reader turns into a BLOCK).

    Review 3 H5: the old rule ("every z is zero" = drawing) also discarded
    real planar geometries -- a DFT-optimised chlorobenzene in the xy plane,
    water from an .xyz -- and so depended on how many decimals a file printed.
      - .xyz and .pdb are never drawings;
      - MOL/SDF/CDXML whose header says 2D are drawings. The header is read
        from the file (_header_dim), not from RDKit's flag, which turns a
        3D header into 2D when every z is 0 and a bond carries a stereo mark
        (real C2F4 with an "either" double bond was discarded as a drawing);
      - a 3D file whose atoms all lie within FLAT_TOL of one plane is flat,
        wherever the plane is: a drawing tilted, moved to z = 5 or given z
        noise is still a drawing. A non-flat file is a geometry. A flat one:
      - an sp3 atom lying flat where no real molecule can put it
        (flat_sp3_problems) makes it a DRAWING; a flat sp3 four-membered
        ring (real cyclobutane puckers, oxetane nearly does not) makes it
        AMBIGUOUS;
      - every bond the same length (within tol) at a drawing program's
        standard (DRAWING_BOND_LENGTHS) makes it a DRAWING with two or more
        element pairs. With one pair a symmetric molecule could look the
        same, so it is AMBIGUOUS unless the length fits none of the bonds
        drawn: benzene and CO2 at 1.5 A are DRAWINGS (aromatic C-C +7.3 %,
        C=O +21 %), nitrate is AMBIGUOUS (its N-O single bond fits 1.5 A,
        +9.5 %). An acyclic two-coordinate sp3 atom at a
        real angle is evidence against a drawing and skips this test
        (anti-butane's carbon skeleton, 1.53 A, 112 deg);
      - otherwise it is a GEOMETRY if every bond is within tolerance of its
        reference length (flat_length_problems);
      - if not, a DRAWING when its bonds are uniform across two or more
        element pairs (a drawing at an unusual scale) and some bond is
        DRAWN_BOND_FACTOR tolerances off, else AMBIGUOUS: a real H-free
        isoxazole (N-O just over) is refused, not discarded.
    Review 5 R11: master discarded real C6F6 and C2F4, and computed a
    stretched drawing and a z-jittered one flat. Two rules written before a
    test set each opened a silent hole (a chlorobenzene drawing at 1.4 A;
    flat cyclohexanol and THF), and the first rule written against the
    frozen tests/data/r11 set opened more off it (squashed chains, tilted
    drawings, flat cyclobutane), found by an independent probe.
    Residual, by construction: a drawing within tolerance of a real
    geometry is computed as one (hexane drawn at 1.45 A with y stretched
    15 % has C-C 1.51 A and 113 deg).
    """
    import numpy as np
    if mol.GetNumConformers() == 0:
        return "none"
    if fmt in ("xyz", "pdb"):
        return "geometry"
    c = mol.GetConformer()
    header = mol.GetProp("_header_dim") if mol.HasProp("_header_dim") else None
    # Review 6 S8: a 2D header is the file's own statement, also when some z
    # is not 0 (an editor writing wedge depth, a nudged atom).
    if header == "2D" or not (c.Is3D() or header == "3D"):
        return "drawing"
    X = np.array([list(c.GetAtomPosition(i)) for i in range(mol.GetNumAtoms())])
    X -= X.mean(axis=0)
    # Flat when one plane holds every atom within FLAT_TOL. The least-squares
    # plane can tilt to fit z noise and leave a larger maximum deviation than
    # the z = const plane does (review 6 S16: a drawing with |z| <= 0.08 A
    # was 0.101 A off its fitted plane); both are planes, so take the smaller.
    # The best z = const plane sits at the midrange: half the z span.
    dev = (min(np.abs(X @ np.linalg.svd(X)[2][-1]).max(), np.ptp(X[:, 2]) / 2)
           if len(X) > 3 else 0.0)
    if dev > FLAT_TOL:
        # An edited drawing (one atom lifted out of the page) is not flat, but
        # its bonds still project to one drawing-program length; no real
        # non-flat molecule's do (held-out probe of the review 6 fix).
        return _projected_kind(mol, X) or "geometry"
    if mol.GetNumBonds() == 0:
        return "geometry"
    sp3_problems, real_angles, ring4 = flat_sp3_problems(mol)
    if sp3_problems:
        # a nearly flat real ring (H-free 1,3-cyclohexadiene, 0.09 A off its
        # plane) is refused, not discarded; a drawing is flat to ~0
        rings_only = all(p.startswith("flat ") for p in sp3_problems)
        return "ambiguous" if rings_only and dev > RING_OFF_PLANE else "drawing"
    if ring4:
        return "ambiguous"
    pairs, lengths = set(), []
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        pairs.add(tuple(sorted((b.GetBeginAtom().GetSymbol(),
                                b.GetEndAtom().GetSymbol()))))
        lengths.append((c.GetAtomPosition(i) - c.GetAtomPosition(j)).Length())
    mean = sum(lengths) / len(lengths)
    uniform = max(abs(x - mean) for x in lengths) <= tol * mean
    at_drawing_length = any(abs(mean - d) <= tol * d for d in DRAWING_BOND_LENGTHS)
    if uniform and at_drawing_length and not real_angles:
        if len(pairs) > 1:
            return "drawing"
        # one pair: a symmetric molecule could look the same, unless the
        # length fits none of the bonds drawn (benzene, CO2 at 1.5 A; nitrate's
        # N-O single bond fits 1.5 A, so it stays undecided)
        if len(flat_length_problems(mol, lengths, aromatic_cc=True)) == len(lengths):
            return "drawing"
        return "ambiguous"
    if not flat_length_problems(mol, lengths):
        return "geometry"
    if uniform and len(pairs) > 1 and flat_length_problems(mol, lengths, DRAWN_BOND_FACTOR):
        return "drawing"
    return "ambiguous"


def _projected_kind(mol, X):
    """"drawing", "ambiguous" or None for a non-flat file whose bonds,
    projected onto a plane, are all within PROJECTED_TOL of one
    drawing-program length (DRAWING_BOND_LENGTHS): a drawing with an atom
    lifted out of the page keeps its in-plane lengths. The planes tried are
    z = 0, the best-fit plane, and the best-fit plane with each atom left out
    in turn, so one lifted atom cannot tilt the plane (probe round 4: a lift
    on a drawing tilted 60 deg defeated the first two). Two or more element
    pairs make it a drawing; with one pair a symmetric real skeleton could
    project evenly, so it is refused. A real non-flat heavy-atom skeleton
    (piperidine, norbornane, C2F6, face-on too) projects far less evenly."""
    import numpy as np
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    if len(bonds) < 2:
        return None
    pairs = {tuple(sorted((mol.GetAtomWithIdx(i).GetSymbol(), mol.GetAtomWithIdx(j).GetSymbol())))
             for i, j in bonds}
    D = np.array([X[j] - X[i] for i, j in bonds])

    def even(L):
        return any(np.all(np.abs(L / d - 1) <= PROJECTED_TOL) for d in DRAWING_BOND_LENGTHS)

    def normal(Y):
        return np.linalg.svd(Y - Y.mean(axis=0))[2][-1]
    normals = [normal(X)] + [normal(np.delete(X, k, axis=0)) for k in range(len(X))
                             if len(X) > 3]
    # Probe round 5: two or three lifted atoms on a small tilted drawing move
    # every fitted plane. In a small file, try the plane through every triple
    # of atoms: three atoms left on the page define it exactly. Every bond
    # must still project evenly, so trying more planes cannot make a real
    # skeleton look drawn (its C-N or C-O bonds are shorter than any drawing
    # length, and projection only shortens). Larger files need none of this:
    # a few lifted atoms barely move their fit.
    if len(X) <= PROJECTED_TRIPLES_MAX:
        from itertools import combinations
        T = np.array(list(combinations(range(len(X)), 3)))
        N = np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]])
        size = np.linalg.norm(N, axis=1)
        normals += list(N[size > 1e-6] / size[size > 1e-6, None])
    if not (even(np.linalg.norm(D[:, :2], axis=1))
            or any(even(np.sqrt(np.maximum((D ** 2).sum(1) - (D @ n) ** 2, 0.0))) for n in normals)):
        return None
    return "drawing" if len(pairs) > 1 else "ambiguous"


# A non-flat file is still a drawing when every bond projects to within this
# fraction of one drawing length (_projects_to_a_drawing). A drawing program
# writes them equal to the last decimal; real skeletons differ by 4 % or more
# (C-C 1.53 vs C-N 1.47) before projection shortens them unevenly.
PROJECTED_TOL = 0.01


# Up to this many atoms, _projected_kind tries the plane through every atom
# triple (2024 planes at 24 atoms, milliseconds); above it a few lifted atoms
# barely move the fitted plane (a 160-atom drawing with two lifts is caught).
PROJECTED_TRIPLES_MAX = 24


# A file is flat when every atom lies within this of its best-fit plane (A).
# A real non-planar molecule leaves it by far more (a CH2's hydrogens by
# ~0.9, ammonia's N by ~0.3); a converter's z noise stays well inside it.
FLAT_TOL = 0.1


# A flat file whose only sp3 problem is a ring is refused rather than called
# a drawing when it sits further than this off its plane (A).
RING_OFF_PLANE = 0.01


# Standard bond lengths drawing programs write (A): RDKit and most editors
# 1.5, Marvin 1.54, ChemDraw 0.825 (its 14.4 pt default in MOL units).
DRAWING_BOND_LENGTHS = (1.5, 1.54, 0.825)


# A bond in a flat file may sit this far from its reference length and still
# be real. Measured on the R11 set's real geometries: worst aromatic +4.0
# (furan C-O); worst non-aromatic -9.8 (enolate C-O), -9.2 carbonate, -8.8
# nitrate, where one Kekule form is compared with a delocalised bond. Ozone,
# +11.3, falls outside and is refused rather than computed. A chlorobenzene
# drawing at 1.4 A has C-Cl -21 %.
PLAUSIBLE_TOL = 0.10


# A bond to an sp3 carbon or a localised C=C has no Kekule ambiguity, and
# real ones sit within 4 % of the reference (C-C 1.50-1.54, C-O 1.43, C-N
# 1.47, C-F up to 1.38, C-Cl 1.78; C=C 1.33, the enolate's 1.37 +3.6 %). A
# squashed hexane drawn at 1.5 A has C-C +5.3 %; cyclopentadiene drawn at
# 1.45 A has C=C +9.6 %. Aromatic C-C joins only in the one-pair test (all
# carbon; worst real +2.3 %, furan; benzene drawn at 1.5 A is +7.3 %).
TIGHT_BOND_TOL = 0.05


# single, aromatic, double, triple: fraction of the single-bond length
_ORDER_FACTOR = {1.0: 1.0, 1.5: 0.92, 2.0: 0.87, 3.0: 0.79}


# An implausible flat file is called a drawing only when some bond is this
# many tolerances off; nearer, it is refused. Measured: every drawing that
# reaches that step is 1.58x or more (phenylacetate drawn at 1.4 A), real
# H-free isoxazole 1.00x (aromatic N-O +10.0 %).
DRAWN_BOND_FACTOR = 1.3


# Angles a real acyclic two-coordinate sp3 atom takes (deg): H2S 92, water
# 104.5, chains ~112-114. A drawing's zigzag is 120.
SP3_REAL_ANGLE = (90.0, 118.0)


def bond_reference_length(bond):
    """A rough expected length (A) for an RDKit bond: the sum of the two
    atoms' covalent radii (RDKit's table, Cordero et al. 2008) scaled for
    bond order. Used only to ask whether a flat file could be a real
    geometry (coordinate_kind)."""
    from rdkit import Chem
    pt = Chem.GetPeriodicTable()
    r = (pt.GetRcovalent(bond.GetBeginAtom().GetAtomicNum())
         + pt.GetRcovalent(bond.GetEndAtom().GetAtomicNum()))
    return r * _ORDER_FACTOR.get(bond.GetBondTypeAsDouble(), 1.0)


def flat_length_problems(mol, lengths, factor=1.0, aromatic_cc=False):
    """Bonds of a flat file further from their reference length than a real
    bond goes (TIGHT_BOND_TOL for a bond to an sp3 carbon or a C=C, else
    PLAUSIBLE_TOL, each times factor); empty if every bond could be real.

    aromatic_cc puts aromatic C-C in the tight class too. Only the one-pair
    test asks for it, where the file is all carbon: in a heteroaromatic
    lactam RDKit's aromatic C-C is localised (uracil's C4-C5 1.477 A, +5.6 %,
    and C5=C6 1.335 A), and a 5 % class refused real uracil and cytosine."""
    from rdkit import Chem
    sp3 = Chem.HybridizationType.SP3
    out = []
    for b, L in zip(mol.GetBonds(), lengths):
        ref = bond_reference_length(b)
        ends = (b.GetBeginAtom(), b.GetEndAtom())
        tight = (any(a.GetSymbol() == "C" and a.GetHybridization() == sp3 for a in ends)
                 or (b.GetBondTypeAsDouble() in ((1.5, 2.0) if aromatic_cc else (2.0,))
                     and ends[0].GetSymbol() == ends[1].GetSymbol() == "C"))
        tol = (TIGHT_BOND_TOL if tight else PLAUSIBLE_TOL) * factor
        if abs(L / ref - 1) > tol:
            out.append(f"{ends[0].GetSymbol()}-{ends[1].GetSymbol()} {L:.3f} A vs {ref:.2f}")
    return out


def flat_sp3_problems(mol):
    """(problems, real_angles, ring4) for the sp3 atoms of a flat file.

    problems name sp3 atoms that no real molecule puts in a plane:
    - three or more neighbours: a tetrahedral centre is never flat
      (t-butanol, 1-amino-2-propanol's C2, cyclohexanol's C1);
    - in a ring of five to eight with a bond between two sp3 ring atoms:
      the eclipsed bond puckers it (cyclopentane, THF, cyclohexane). A lone
      sp3 atom between sp2 ones stays flat (fluorene's and
      cyclopentadiene's CH2, 1,4-cyclohexadiene);
    - acyclic, two neighbours, outside SP3_REAL_ANGLE: a drawn hexane at
      120 deg, or one squashed to 130.
    real_angles counts acyclic two-coordinate sp3 atoms inside it: evidence
    the coordinates were computed, not drawn (anti-butane's skeleton,
    water). Ring angles are fixed by the ring in a drawing too, so they
    count for neither. ring4 lists flat four-membered rings with such a
    bond: cyclobutane puckers but oxetane barely does, so they are refused.
    Hybridisation is RDKit's, which calls conjugated N and O (amides,
    anilines, pyrrole, furan) sp2."""
    import math
    from rdkit import Chem
    sp3 = Chem.HybridizationType.SP3
    out, real, ring4 = [], 0, []
    c = mol.GetConformer()
    for ring in mol.GetRingInfo().BondRings():
        if any(mol.GetBondWithIdx(k).GetBeginAtom().GetHybridization() == sp3
               and mol.GetBondWithIdx(k).GetEndAtom().GetHybridization() == sp3
               for k in ring):
            if len(ring) == 4:
                ring4.append(ring)
            elif 5 <= len(ring) <= 8:
                out.append(f"flat {len(ring)}-ring with an sp3-sp3 bond")
    for a in mol.GetAtoms():
        if a.GetHybridization() != sp3:
            continue
        # Review 6 S17: O and N bonded to silicon are wide or planar in
        # reality (Si-O-Si 142-150 deg, N(SiH3)3 planar), so their angle and
        # flatness say nothing about a drawing; the bond lengths still decide.
        if a.GetSymbol() in ("O", "N") and any(n.GetSymbol() == "Si" for n in a.GetNeighbors()):
            continue
        nb = [n.GetIdx() for n in a.GetNeighbors()]
        tag = f"sp3 {a.GetSymbol()}{a.GetIdx()}"
        if len(nb) >= 3:
            out.append(f"{tag} with {len(nb)} neighbours lies flat")
        elif len(nb) == 2 and not a.IsInRing():
            p, q, r = (c.GetAtomPosition(i) for i in (nb[0], a.GetIdx(), nb[1]))
            u, v = p - q, r - q
            ang = math.degrees(math.acos(max(-1.0, min(1.0, u.DotProduct(v)
                                                       / (u.Length() * v.Length())))))
            if SP3_REAL_ANGLE[0] <= ang <= SP3_REAL_ANGLE[1]:
                real += 1
            else:
                out.append(f"{tag} bent {ang:.0f} deg")
    return out, real, ring4
