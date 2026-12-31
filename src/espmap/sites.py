"""Surface partitioning, per-site ESP statistics, error budgets, and sigma-hole metrics."""

import numpy as np

from espmap.constants import (
    BONDI,
    BUDGET,
    GIPF_MIN_AREA_FRACTION,
    H_SOURCES,
    PARTITION_RULES,
    SITES_SCHEMA,
    _POLAR,
    basis_is_small,
)
from espmap.records import sigma_axis_partner


def sigma_hole_record(verts, V, mol, i_sub, reason=None):
    """results.sigma_hole for the JSON (review 3 H6: the number every
    error-budget row is about was printed and never written). Returns
    (record or None, reason or None)."""
    if i_sub is None:
        return None, reason or "no Cl/Br/I"
    i_bond = sigma_axis_partner(mol.atom_coords(), i_sub)
    sh, ns = sigma_hole(verts, V, mol, i_sub=i_sub, i_bond=i_bond)
    return dict(V_max_kcal_mol=None if np.isnan(sh) else sh, n_cap_vertices=ns,
                i_sub=int(i_sub), i_bond=i_bond), None


def triangle_areas(P, faces):
    tri = P[faces]
    return 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)


def _area_quantile(v, w, q):
    o = np.argsort(v, kind="stable")
    c = np.cumsum(w[o]) / w.sum()
    return float(v[o][min(int(np.searchsorted(c, q)), len(v) - 1)])


def area_stats(P, faces, V):
    """Area-weighted statistics of V over a set of triangles (P in A).

    Weighted by triangle area, with V averaged over each triangle's three
    vertices, as bench/conformers.py measured. Never over vertices:
    marching-cubes vertex density follows grid orientation and curvature,
    not chemistry. Extrema are over the triangles' vertices, where V is
    computed exactly, and are NOT robust on a small set: lead with the mean
    and percentiles. One helper for the whole surface and for every site.
    V_area_sd is about the overall mean; GIPF's variances, each about its
    own sign's mean, are gipf_stats.
    """
    keys = ("V_area_mean_kcal_mol", "V_area_sd_kcal_mol", "V_p05_kcal_mol",
            "V_p50_kcal_mol", "V_p95_kcal_mol", "V_min_kcal_mol", "V_min_at_A",
            "V_max_kcal_mol", "V_max_at_A")
    a = triangle_areas(P, faces) if len(faces) else np.zeros(0)
    if a.sum() == 0:
        return dict(area_A2=0.0, area_pos_A2=0.0, area_neg_A2=0.0, **dict.fromkeys(keys))
    vf = V[faces].mean(axis=1)
    mean = float((a * vf).sum() / a.sum())
    idx = np.unique(faces)
    i_min, i_max = idx[np.argmin(V[idx])], idx[np.argmax(V[idx])]
    return dict(area_A2=float(a.sum()), area_pos_A2=float(a[vf > 0].sum()),
                area_neg_A2=float(a[vf < 0].sum()),
                V_area_mean_kcal_mol=mean,
                V_area_sd_kcal_mol=float(np.sqrt((a * (vf - mean) ** 2).sum() / a.sum())),
                V_p05_kcal_mol=_area_quantile(vf, a, 0.05),
                V_p50_kcal_mol=_area_quantile(vf, a, 0.50),
                V_p95_kcal_mol=_area_quantile(vf, a, 0.95),
                V_min_kcal_mol=float(V[i_min]), V_min_at_A=[float(x) for x in P[i_min]],
                V_max_kcal_mol=float(V[i_max]), V_max_at_A=[float(x) for x in P[i_max]])


def gipf_stats(P, faces, V):
    """GIPF's global surface statistics (Murray et al. 1994, murray1994gipf):
    the mean of each sign, sigma_+^2 and sigma_-^2 each about its own sign's
    mean, sigma^2_tot = sigma_+^2 + sigma_-^2, and the balance
    nu = sigma_+^2 sigma_-^2 / (sigma^2_tot)^2, at most 0.25.

    Review 4 N11: area_stats' V_area_sd is one SD about the overall mean and
    was cited as GIPF's variance; it is not, and stays as what it is. GIPF
    averaged over surface points; here, as everywhere in espmap, over
    triangles weighted by area (V averaged per triangle), so compare with
    Multiwfn only when its weighting is the same. A sign covering less than
    GIPF_MIN_AREA_FRACTION of the surface has a null mean and variance
    (undefined, not zero), and nu is then null, with the reason: review 5
    R14 found one triangle at +0.01 kcal/mol turning nu from null into 0.0,
    the knife-edge review 3 H11 removed from the scale. surface_stats holds
    the signed areas that decide it.
    """
    a = triangle_areas(P, faces)
    vf = V[faces].mean(axis=1)
    total = a.sum()
    small = []

    def part(m, name):
        if total == 0 or a[m].sum() / total < GIPF_MIN_AREA_FRACTION:
            small.append(name)
            return None, None
        mu = float((a[m] * vf[m]).sum() / a[m].sum())
        return mu, float((a[m] * (vf[m] - mu) ** 2).sum() / a[m].sum())
    mp, sp = part(vf > 0, "positive")
    mn, sn = part(vf < 0, "negative")
    # Review 6 S19: a sign below the floor is undefined, not zero, so the
    # sum is undefined too; it was 8.64 at 4.9 % positive area and 17.65 at
    # 5.0 %. Only a sign with no area at all contributes a true zero.
    zero = {"positive": not (vf > 0).any(), "negative": not (vf < 0).any()}
    parts = [(sp, zero["positive"]), (sn, zero["negative"])]
    tot = (None if any(s is None and not z for s, z in parts) or all(s is None for s, _ in parts)
           else sum(s or 0.0 for s, _ in parts))
    nu = (sp * sn / tot ** 2 if sp is not None and sn is not None and tot > 0 else None)
    reason = (None if not small else
              f"{' and '.join(small)} area below {GIPF_MIN_AREA_FRACTION:.0%} of the surface: "
              f"that sign's statistics and nu are undefined")
    return dict(V_pos_mean_kcal_mol=mp, V_neg_mean_kcal_mol=mn,
                sigma2_pos_kcal2_mol2=sp, sigma2_neg_kcal2_mol2=sn,
                sigma2_tot_kcal2_mol2=tot, nu=nu, reason=reason,
                min_area_fraction=GIPF_MIN_AREA_FRACTION,
                weighting="triangle area, V averaged per triangle")


def record_bonds(probe):
    """The approved structure's bonds, hydrogens included, in record atom
    order: [[i, j, order], ...] with i < j and one Kekule structure (orders
    1-3). Review 5 A1: a consumer could rebuild bonds only from a mapped
    SMILES. Valid only when verify_mapping confirmed the order (main writes
    null otherwise). The SCF never sees bond orders (invariant 3), so they
    are the drawing's, not a computed property."""
    from rdkit import Chem
    m = Chem.AddHs(probe)
    Chem.Kekulize(m, clearAromaticFlags=True)
    return sorted([min(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   max(b.GetBeginAtomIdx(), b.GetEndAtomIdx()),
                   int(b.GetBondTypeAsDouble())] for b in m.GetBonds())


def partition_surface(P, faces, coords, symbols, rule):
    """The atom owning each triangle, by its centroid: nearest nucleus, or
    nearest by d / r_Bondi. Triangles, not vertices, so atom areas sum to the
    surface area exactly. None if rule needs a radius an element lacks."""
    X = np.asarray(coords, float)
    d = np.linalg.norm(P[faces].mean(axis=1)[:, None, :] - X[None], axis=2)
    if rule == "radius_scaled":
        if any(s not in BONDI for s in symbols):
            return None
        d = d / np.array([BONDI[s] for s in symbols])[None, :]
    return np.argmin(d, axis=1)


def site_parents(coords, symbols):
    """Each hydrogen's heavy atom (the nearest one); None for heavy atoms,
    and None for every atom of a molecule with no heavy atom (H2): review 4
    N7, argmin over an empty list crashed the run after the SCF."""
    X = np.asarray(coords, float)
    heavy = [i for i, s in enumerate(symbols) if s != "H"]
    if not heavy:
        return [None] * len(symbols)
    return [None if s != "H" else
            heavy[int(np.argmin(np.linalg.norm(X[heavy] - X[i], axis=1)))]
            for i, s in enumerate(symbols)]


_DELTA = ("area_A2", "V_area_mean_kcal_mol", "V_p05_kcal_mol", "V_p95_kcal_mol",
          "V_min_kcal_mol", "V_max_kcal_mol")


def _delta(nn, rs):
    if rs is None:
        return None
    return {k: None if nn[k] is None or rs[k] is None else rs[k] - nn[k] for k in _DELTA}


def load_site_groups(path):
    """--sites file: {"by": "map" | "index", "groups": [{"label", "atoms"}, ...]}."""
    import json
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def resolve_site_groups(spec, symbols, coords, atom_maps):
    """Caller-named reaction sites -> (by, [(label, sorted atom indices)]).

    The file says how it counts atoms (review 4 N6): "by": "map" names atoms
    by atom-map number and is refused on an input with no maps; "by": "index"
    names them by RDKit atom index in FILE order, hydrogens included, and
    refuses an index that is a hydrogen (name its heavy atom with "N+H").
    Before, a name meant a map on mapped input and an index otherwise,
    silently: maps are 1-based and indices 0-based, so a lost map always
    landed on a plausible neighbour. "3+H" adds that atom's hydrogens (a C-H
    site is the unit a desaturation or oxidation question is about). espmap
    only checks that every named atom exists: it does not know what an
    enolate is. Raises ValueError naming the fault. Groups may overlap.
    """
    if not isinstance(spec, dict) or spec.get("by") not in ("map", "index"):
        raise ValueError('a --sites file says how it counts atoms: {"by": "map" | "index", '
                         '"groups": [{"label": ..., "atoms": [...]}, ...]}')
    by, groups = spec["by"], spec.get("groups")
    if not isinstance(groups, list):
        raise ValueError('"groups" must be a list of {label, atoms}')
    if by == "map":
        if not atom_maps:
            raise ValueError('"by": "map", but the input has no atom maps (were they lost '
                             'on the way?); write the input with maps, or use "by": "index"')
        by_name = {m: i for i, m in atom_maps.items()}
    else:
        by_name = {i: i for i, s in enumerate(symbols)}
    naming = "atom map" if by == "map" else "atom index"
    parent = site_parents(coords, symbols)
    out, seen = [], set()
    for g in groups:
        label = g.get("label") if isinstance(g, dict) else None
        if not isinstance(label, str) or not label:
            raise ValueError(f"group {g!r} has no label")
        if label in seen:
            raise ValueError(f"label {label!r} is used twice")
        seen.add(label)
        members = set()
        for tok in g.get("atoms") or []:
            name, with_h = tok, False
            if isinstance(tok, str):
                head, plus, tail = tok.partition("+")
                if not head.isdigit() or (plus and tail != "H"):
                    raise ValueError(f"{label!r}: {tok!r} is not an atom ('3' or '3+H')")
                name, with_h = int(head), bool(plus)
            if not isinstance(name, int) or name not in by_name:
                raise ValueError(f"{label!r}: no {naming} {tok} in this molecule")
            i = by_name[name]
            if symbols[i] == "H":
                raise ValueError(f"{label!r}: {naming} {tok} is a hydrogen; a site names "
                                 f"heavy atoms, and 'N+H' adds a heavy atom's hydrogens")
            members.add(i)
            if with_h:
                members.update(j for j, p in enumerate(parent) if p == i)
        if not members:
            raise ValueError(f"{label!r} names no atoms")
        out.append((label, sorted(members)))
    return by, out


def site_report(P, faces, V, coords, symbols, atom_maps=None, h_source=None, groups=None,
                source="caller"):
    """atoms and reaction_sites under both partition rules (spec sections
    1-3). P and coords in A. Reaction sites are the caller's groups
    [(label, atom indices)], recorded with `source` ("caller:map" or
    "caller:index", how the --sites file named them), or by default each
    heavy atom with its hydrogens ("default"). Every atom is listed, a buried
    one with area 0 and null potentials, so 'not on the surface' never reads
    as 'not computed'."""
    parent = site_parents(coords, symbols)
    owner = {r: partition_surface(P, faces, coords, symbols, r) for r in PARTITION_RULES}

    def per_rule(members):
        out = {}
        for r in PARTITION_RULES:
            out[r] = (None if owner[r] is None else
                      area_stats(P, faces[np.isin(owner[r], members)], V))
        out["delta"] = _delta(out["nearest_nucleus"], out["radius_scaled"])
        return out

    atoms = []
    for i, s in enumerate(symbols):
        atoms.append(dict(index=i, atom_map=(atom_maps or {}).get(i), element=s,
                          parent=parent[i],
                          h_source=(h_source[i] if h_source and s == "H" else None),
                          **per_rule([i])))
    if groups is None:
        # review 5 R5: labelled by atom map on a mapped input, as caller sites
        # are, so nitrite's O sites read O2/O3 (its maps), not O1/O2 (indices)
        # (a partial map, BLOCKed by the gate unless forced, falls back to indices)
        by_map = bool(atom_maps) and all(h in atom_maps for h, s in enumerate(symbols)
                                         if s != "H")
        source = "default:map" if by_map else "default:index"
        groups = [(f"{symbols[h]}{atom_maps[h] if by_map else h}",
                   [h] + [i for i, p in enumerate(parent) if p == h])
                  for h, s in enumerate(symbols) if s != "H"]
    sites = []
    for label, members in groups:
        # a generated hydrogen in the group, on a polar atom of the group
        polar_gen = h_source is not None and any(
            symbols[i] == "H" and h_source[i] not in (None, "supplied")
            and parent[i] in members and symbols[parent[i]] in _POLAR for i in members)
        sites.append(dict(label=label, source=source, atoms=list(members),
                          h_generated_polar=bool(polar_gen), **per_rule(list(members))))
    # Caller groups may overlap or leave atoms out; then site areas do not
    # sum to the surface (the C18 fixtures summed to 1.041). Say so.
    for s in sites:
        s["overlaps"] = [t["label"] for t in sites
                         if t is not s and set(t["atoms"]) & set(s["atoms"])]
    counts = np.bincount([i for s in sites for i in s["atoms"]], minlength=len(symbols))
    compared = owner["radius_scaled"] is not None
    return dict(schema=SITES_SCHEMA,
                partition=dict(primary="nearest_nucleus",
                               compared="radius_scaled" if compared else None,
                               unit="triangle",
                               radii="Bondi; Mantina 2009 for B" if compared else None),
                atoms=atoms, reaction_sites=sites,
                sites_tile_surface=bool((counts == 1).all()))


def site_checks(rep, P, faces, V):
    """What validity.sites now rests on (review 4 N5): the atoms' areas add
    up to the surface under each rule, every atom is listed once, and a
    zero-area entry has null potentials while a non-zero one has values.
    Returns the problems found; empty means the block passed."""
    out = []
    total = float(triangle_areas(P, faces).sum())
    if [a["index"] for a in rep["atoms"]] != list(range(len(rep["atoms"]))):
        out.append("atoms are not listed once each, in index order")
    for r in PARTITION_RULES:
        rows = [a[r] for a in rep["atoms"] if a[r] is not None]
        if not rows:
            continue
        s = sum(x["area_A2"] for x in rows)
        if abs(s - total) > 1e-9 * max(total, 1.0):
            out.append(f"{r}: atom areas {s:.6f} do not conserve the surface {total:.6f} A^2")
    for e in rep["atoms"] + rep["reaction_sites"]:
        for r in PARTITION_RULES:
            x = e[r]
            if x is not None and (x["area_A2"] == 0) != (x["V_area_mean_kcal_mol"] is None):
                name = e.get("label", e.get("index"))
                out.append(f"{name} {r}: potentials must be null exactly when the area is 0")
    return out


def tri_atom_arrays(has_sites, P, faces, coords, symbols):
    """The NPZ's per-triangle partition, {"tri_atom_<rule>": owner index}.

    Written exactly when the record has a site table: review 4 N8 withheld it
    from invalid input or surface, and review 5 R9 found it still written for
    H2 (no heavy atom) and for a block that failed its own checks. A rule
    that cannot run (an element without a Bondi radius) is omitted rather
    than filled with -1: absence has one encoding, a missing array."""
    if not has_sites:
        return {}
    out = {}
    for r in PARTITION_RULES:
        t = partition_surface(P, faces, coords, symbols, r)
        if t is not None:
            out[f"tri_atom_{r}"] = t
    return out


def sites_block(valid, P, faces, V, coords, symbols, input_reason=None, **kw):
    """(site report, None), or (None, reason) when the record is not valid:
    per-site values near a clipped box face, or for a forced-through
    structure, would be worse than the global ones (spec section 3). A block
    that fails its own checks is withheld the same way. input_reason is
    input_invalid_reason(...), which names the failing check (review 5 R8)."""
    if not valid["input"]:
        return None, input_reason or "input not valid"
    if not valid["surface"]:
        return None, "surface not valid (see results.surface.problems)"
    if not valid.get("electronic", True):
        return None, "electronic structure not valid (see results.electronic.problems)"
    if all(s == "H" for s in symbols):
        return None, ("no heavy atom: sites are heavy atoms with their hydrogens, "
                      "and this molecule has none")
    rep = site_report(P, faces, V, coords, symbols, **kw)
    problems = site_checks(rep, P, faces, V)
    if problems:
        return None, "site block failed its own checks: " + "; ".join(problems)
    return rep, None


def site_context(*, solvent_esp, heavy_atoms, h_source, relaxation, n_rot, surface,
                 identity, budget):
    """The run-level fields main() adds to a site block (spec sections 4-6).
    Every hydrogen source is counted, zeros included: an absent key read as
    zero only if the consumer guessed so (review 4 N5)."""
    n_h = [x for x in h_source if x is not None]
    return dict(
        solvent_esp=solvent_esp,
        geometry_provenance=dict(
            heavy_atoms=heavy_atoms,
            hydrogens={k: n_h.count(k) for k in H_SOURCES},
            relaxation=relaxation,
            caveat="hydrogens not supplied were placed for the isolated molecule, "
                   "without any protein or other environment"),
        conformer_scope=(f"single conformer; {n_rot} rotatable bond(s)"
                         if n_rot is not None else "single geometry, as given"),
        topology=dict(genus=surface["genus"], components=surface["components"]),
        identity=identity, budget=budget)


def budget_rows(*, basis, solvent, charge, n_rot, geometry_method):
    """The BUDGET rows that apply to a run with these settings: the basis
    row for a double-zeta run (it measures def2-SVP -> def2-TZVPP), solvent
    rows for a gas-phase run, the anion-geometry row for an anion whose
    geometry is not a DFT one, and the conformer row unless the molecule is
    known to be rigid.

    Review 5 R1: the anion row ("MMFF -> DFT geometry, up to 6.5") was
    attached on charge alone, so the DFT-geometry P3 fixtures carried an
    uncertainty they do not have; the basis row was attached to def2-TZVP
    runs, which it does not describe."""
    keep = {"basis": basis_is_small(basis),
            "solvent water": solvent is None, "solvent chloroform": solvent is None,
            "anion geometry": charge < 0 and not geometry_method.startswith("dft:"),
            "conformer C18": n_rot is None or n_rot > 0}
    return [dict(r) for r in BUDGET if keep.get(r["id"], True)]


def sigma_hole(verts, V, mol, i_sub=6, pr_min=0.3, pe_max=1.6, i_bond=None):
    """V_max on the outer cap of the substituent, along the X-to-neighbour axis.

    The sigma-hole and its surface V_s,max are established (Clark et al.
    2007; Murray, Lane & Politzer 2009; docs/prior-art.md). What is espmap's
    own is this implementation: the cone around the bond axis, below.

    v3 took the axis as (X - mean of atoms 0..5), hard-coding "the first six
    atoms are the benzene ring". For any other molecule that reference point
    is meaningless: measured axis errors of 25-40 degrees on simple alkyl
    halides, and on CC(=O)OCCCl it reported -0.05 kcal/mol where the correct
    axis gives +1.84 -- a sign flip on the reported quantity.

    The axis is now the bond vector from the substituent's single heavy
    neighbour to the substituent, which is what a sigma-hole is defined along.
    i_bond may be supplied; otherwise the nearest atom is used and that
    choice is reported.

    The cone thresholds were a review concern that tested NEGATIVE: V_max was
    identical (+9.84) across pr_min in {0, 0.3, 0.6} x pe_max in {1.0, 1.6,
    2.2}, because the maximum is interior to even the tightest cone. Returned
    with its vertex count so an empty or boundary-hugging selection is visible.
    """
    co = mol.atom_coords()
    X = co[i_sub]
    if i_bond is None:
        i_bond = sigma_axis_partner(co, i_sub)
    axis = X - co[i_bond]
    axis /= np.linalg.norm(axis)
    rel = verts - X
    pr = rel @ axis
    pe = np.linalg.norm(rel - np.outer(pr, axis), axis=1)
    m = (pr > pr_min) & (pe < pe_max)
    if not m.any():
        return float("nan"), 0
    return float(V[m].max()), int(m.sum())
