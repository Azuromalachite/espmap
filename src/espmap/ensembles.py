"""Conformer ensemble planning, selection, isolated member execution, and assembly."""

import json
import sys
from pathlib import Path

import numpy as np

from espmap import constants as _mod_constants
from espmap import gate as _mod_gate
from espmap import geometry as _mod_geometry
from espmap import records as _mod_records
from espmap.constants import BLOCK, BONDI, HA2KCAL, PARTITION_RULES
from espmap.gate import (
    check_structure,
    configuration_signs,
    coordinates_fix_stereo,
    parse_for_check,
    print_check,
    verify_mapping,
)
from espmap.geometry import _mol_to_spec
from espmap.records import _sha1


# docs/ensemble-spec.md sections 1-3, written against tests/data/ensemble.
# Everything here runs BEFORE any SCF: an ensemble that mixes molecules,
# tautomers or stereoisomers is refused here, not averaged later.
# Measured in docs/ensemble-spec.md section 8.2 (bench/ensemble_rdkit.jsonl,
# bench/ensemble_dft.jsonl). Contacts at 5 bonds are the g+g- and cis-alkene
# neighbourhoods (53 of 58 contacts over 100 C18 conformers); every 5-bond-only
# conformer computed had genus 0, and >= 7 bonds missed conformer 70 (genus 2).
# Over 17 conformers with a measured genus, >= 6 bonds misses no folded one.
CONTACT_MIN_BONDS = 6          # heavy-atom pairs at least this many bonds apart


CONTACT_SLACK = 0.5            # A over the Bondi sum


# 0.5 A merged real conformers from n-pentane on, and every merged pair
# differed in a site mean by 0.48-0.86 kcal/mol, beyond the 0.15 grid row;
# 0.35 A lost no backbone-torsion class in the chains measured.
DEDUP_RMSD = 0.35              # A, heavy atoms


CONTACT_RULE_STATUS = "measured: docs/ensemble-spec.md 8.2"


DEDUP_STATUS = "measured: docs/ensemble-spec.md 8.2"


N_EMBED = 100


SELECTION_RULES = ("rg_spread",)


class EnsembleRefused(ValueError):
    """An ensemble that may not be computed. .findings holds the gate-style
    (severity, code, message, remedy) tuples, every one a BLOCK."""

    def __init__(self, findings):
        self.findings = findings
        super().__init__("; ".join(f"{c}: {m}" for _, c, m, _ in findings))


def _heavy_xyz(mol, conf_id=-1):
    conf = mol.GetConformer(conf_id)
    idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    return idx, np.array([list(conf.GetAtomPosition(i)) for i in idx])


def intramolecular_contacts(mol, conf_id=-1):
    """Heavy-atom pairs at least CONTACT_MIN_BONDS bonds apart and closer than
    their Bondi radii plus CONTACT_SLACK (spec section 3). Returns
    [(i, j, distance, limit)]. A pair with an atom BONDI lacks is not judged."""
    from rdkit import Chem
    topo = Chem.GetDistanceMatrix(mol)
    idx, X = _heavy_xyz(mol, conf_id)
    out = []
    for a in range(len(idx)):
        for b in range(a + 1, len(idx)):
            i, j = idx[a], idx[b]
            if topo[i, j] < CONTACT_MIN_BONDS:
                continue
            ri = BONDI.get(mol.GetAtomWithIdx(i).GetSymbol())
            rj = BONDI.get(mol.GetAtomWithIdx(j).GetSymbol())
            if ri is None or rj is None:
                continue
            d = float(np.linalg.norm(X[a] - X[b]))
            if d < ri + rj + CONTACT_SLACK:
                out.append((i, j, d, ri + rj + CONTACT_SLACK))
    return out


def shape_descriptors(mol, conf_id=-1):
    """Per-member shape (spec section 3), heavy atoms, unweighted, in A:
    radius of gyration, maximum extent, asphericity normalised to [0, 1]
    (0 a sphere, 1 a rod: (l1 - (l2 + l3)/2) / (l1 + l2 + l3) of the gyration
    tensor's eigenvalues, l1 largest), the contacts, and folded, which is
    'has a contact'. Surface genus is added per member once its surface
    exists; it is a diagnostic, never part of the folded rule. With no heavy
    atom (H2) there is no shape: null descriptors, not folded (review 6 S12)."""
    _, X = _heavy_xyz(mol, conf_id)
    if len(X) == 0:
        return dict(rg=None, extent=None, asphericity=None, contacts=[], folded=False)
    Y = X - X.mean(axis=0)
    lam = np.sort(np.linalg.eigvalsh(Y.T @ Y / len(Y)))[::-1]
    D = np.linalg.norm(X[:, None] - X[None], axis=-1)
    contacts = intramolecular_contacts(mol, conf_id)
    return dict(rg=float(np.sqrt(lam.sum())), extent=float(D.max()),
                asphericity=float((lam[0] - 0.5 * (lam[1] + lam[2])) / lam.sum())
                if lam.sum() > 0 else 0.0,
                contacts=[[int(i), int(j), round(d, 3)] for i, j, d, _ in contacts],
                folded=bool(contacts))


def prochiral_labels(mol, conf_id=-1):
    """{(centre, a, b): CIP label} for every atom with exactly two
    graph-equivalent heavy-atom neighbours a < b (equal canonical rank,
    breakTies=False): the label the centre takes, from conformer conf_id,
    when a is tagged with an isotope. In a chiral molecule a and b are
    diastereotopic, and the label says which of the two sits where. Three or
    more equivalent groups (tert-butyl methyls) rotate into each other and
    carry no fixed label, so they are not used; hydrogens (CH2) are not
    either."""
    from rdkit import Chem
    from rdkit.Chem import rdCIPLabeler
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    one = Chem.Mol(mol, confId=conf_id) if conf_id != -1 else Chem.Mol(mol)
    out = {}
    for c in mol.GetAtoms():
        groups = {}
        for n in c.GetNeighbors():
            if n.GetAtomicNum() > 1:
                groups.setdefault(ranks[n.GetIdx()], []).append(n.GetIdx())
        for same in groups.values():
            if len(same) != 2:
                continue
            a, b = sorted(same)
            x = Chem.Mol(one)
            tag = x.GetAtomWithIdx(a)
            tag.SetIsotope(int(round(tag.GetMass())) + 1)
            Chem.AssignStereochemistryFrom3D(x, replaceExistingTags=True)
            rdCIPLabeler.AssignCIPLabels(x)
            ca = x.GetAtomWithIdx(c.GetIdx())
            out[(c.GetIdx(), a, b)] = ca.GetProp("_CIPCode") if ca.HasProp("_CIPCode") else None
    return out


def relabel_prochiral(mol, conf_id, target, max_matches=None):
    """Review 6 S10, the user's decision: give conformer conf_id of mol the
    same diastereotopic labels as `target` (prochiral_labels of member 1) by
    exchanging the coordinates of graph-equivalent groups, never by
    refusing. ETKDG embeds each conformer independently and places
    diastereotopic groups either way round, so without this "methyl 4" is the
    pro-R methyl in some members and pro-S in others, and per-atom rows and
    maps on it mix the two.

    For each centre whose label differs, the heavy-atom graph automorphism
    that exchanges its two groups and moves the fewest atoms is applied to
    the coordinates, each heavy atom's hydrogens following it in index order
    (a methyl's three are interchangeable). The set of points is unchanged;
    only which index sits where. Modifies the conformer in place and returns
    the moved index pairs [[i, j], ...] (i now holds what j held), or raises
    ValueError when no automorphism reaches the target."""
    from rdkit import Chem
    max_matches = max_matches or SYMMETRY_MATCH_CAP
    have = prochiral_labels(mol, conf_id)
    if have == target:
        return []
    heavy = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    pos_of = {i: k for k, i in enumerate(heavy)}
    hm = Chem.RemoveHs(Chem.Mol(mol), sanitize=False)
    hm.UpdatePropertyCache(strict=False)
    autos = hm.GetSubstructMatches(hm, uniquify=False, useChirality=False, maxMatches=max_matches)
    if len(autos) >= max_matches:
        raise ValueError(f"{max_matches} or more automorphisms; cannot relabel")
    conf = mol.GetConformer(conf_id)
    moved = []
    for (c, a, b), want in sorted(target.items()):
        if prochiral_labels(mol, conf_id).get((c, a, b)) == want:
            continue
        ka, kb = pos_of[a], pos_of[b]
        cands = [s for s in autos if s[ka] == kb and s[kb] == ka]
        if not cands:
            raise ValueError(f"no automorphism exchanges atoms {a} and {b}")
        s = min(cands, key=lambda s: sum(1 for k, v in enumerate(s) if k != v))
        P = conf.GetPositions()
        perm = {heavy[k]: heavy[v] for k, v in enumerate(s) if k != v}
        for i, j in list(perm.items()):
            hi = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(i).GetNeighbors() if n.GetAtomicNum() == 1)
            hj = sorted(n.GetIdx() for n in mol.GetAtomWithIdx(j).GetNeighbors() if n.GetAtomicNum() == 1)
            perm.update(zip(hi, hj))
        for i, j in perm.items():
            conf.SetAtomPosition(i, P[j].tolist())
        moved += [[int(i), int(j)] for i, j in sorted(perm.items())]
    if prochiral_labels(mol, conf_id) != target:
        raise ValueError("relabelling did not reach member 1's labels")
    return moved


def _is_achiral(mol):
    """True when the molecule is its own mirror image as specified: inverting
    every tetrahedral centre gives the same canonical SMILES. Then a
    conformer and its mirror image are the same conformer (gauche+ and
    gauche- butane); for a chiral molecule the mirror image is the other
    enantiomer and is never compared."""
    from rdkit import Chem
    m = Chem.RemoveHs(Chem.Mol(mol))
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    mirror = Chem.Mol(m)
    flip = {Chem.ChiralType.CHI_TETRAHEDRAL_CW: Chem.ChiralType.CHI_TETRAHEDRAL_CCW,
            Chem.ChiralType.CHI_TETRAHEDRAL_CCW: Chem.ChiralType.CHI_TETRAHEDRAL_CW}
    for a in mirror.GetAtoms():
        a.SetChiralTag(flip.get(a.GetChiralTag(), a.GetChiralTag()))
    return Chem.MolToSmiles(m) == Chem.MolToSmiles(mirror)


def _rg_spread(rg, energy, k):
    """The lowest-energy conformer, plus k-1 spread evenly across the Rg
    range: the question is how much SHAPE moves the ESP, and the k lowest
    minima of a long chain are often near-duplicates.

    Exactly bench/conformers.py select(), the rule the measured conformer
    rows (5.1 / 2.69 / 5.2) used, collisions included: when an Rg pick is
    the lowest-energy conformer, the next most compact unpicked one tops up.
    On the C18 acetate that happens (its lowest energy sits at rank 87 of
    100), so re-spreading instead would change the members those rows were
    measured on. Review 6 S4 found the top-up crowding the compact end
    (1-octanol, K = 3); changing it is a protocol change for section 8, with
    the rows re-measured, not a fix here."""
    best = int(np.argmin(energy))
    order = np.argsort(rg)
    picks = [best]
    for q in np.linspace(0, len(order) - 1, max(k - 1, 0)):
        i = int(order[int(round(q))])
        if i not in picks:
            picks.append(i)
    for i in order:                         # top up if Rg ties collapsed picks
        if len(picks) >= k:
            break
        if int(i) not in picks:
            picks.append(int(i))
    return picks[:k]


SYMMETRY_MATCH_CAP = 10000


def select_ensemble(mol, converged, k, dedup_rmsd=DEDUP_RMSD, rule="rg_spread",
                    max_matches=SYMMETRY_MATCH_CAP):
    """Choose up to k members from the conformers embedded in mol (spec
    section 2). converged is _embed_and_minimise's [(conf_id, energy)].

    1. Deduplicate by symmetry-aware heavy-atom RMSD below dedup_rmsd, in
       order of increasing energy, so the lower-energy copy is kept. The
       symmetry matches are found once and passed to GetBestRMS. For an
       achiral molecule the mirror image of a conformer is compared too.
       A molecule with max_matches or more automorphisms is refused
       (ValueError): a truncated list kept symmetry copies as distinct
       conformers (review 6 S5; three tBu groups give 1296).
    2. Choose by `rule`; only "rg_spread" exists. It ranks by RDKit's
       mass-weighted all-atom radius of gyration, the one bench/conformers.py
       ranked by (review 6 S4); shape_descriptors' heavy-atom rg is the
       per-member descriptor, not the selection key.
    Never pads: k_obtained may be smaller than k (benzene gives 1). The force
    field's energies order and choose; they are returned, never used as
    weights. Returns a dict: members [(conf_id, energy)] in selection order,
    k_requested, k_obtained, n_converged, n_unique, and the parameters."""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    if rule not in SELECTION_RULES:
        raise ValueError(f"unknown selection rule {rule!r}; one of {SELECTION_RULES}")
    if not converged:
        raise ValueError("no converged conformer to select from")
    heavy = Chem.RemoveHs(mol)              # its own copy: GetBestRMS moves the probe
    matches = heavy.GetSubstructMatches(heavy, uniquify=False, useChirality=False,
                                        maxMatches=max_matches)
    if len(matches) >= max_matches:
        raise ValueError(f"{max_matches} or more symmetry matches; deduplication "
                         f"would keep symmetry copies")
    maps = [list(zip(m, range(heavy.GetNumAtoms()))) for m in matches]
    achiral = _is_achiral(mol)
    mirror = None
    if achiral:
        mirror = Chem.Mol(heavy)
        for c in mirror.GetConformers():
            for i in range(mirror.GetNumAtoms()):
                p = c.GetAtomPosition(i)
                c.SetAtomPosition(i, (p.x, p.y, -p.z))
    ordered = sorted(converged, key=lambda ce: (ce[1], ce[0]))
    kept = []
    for cid, e in ordered:
        dup = False
        for kid, _ in kept:
            for probe in (heavy, mirror) if achiral else (heavy,):
                if rdMolAlign.GetBestRMS(probe, heavy, cid, kid, map=maps) < dedup_rmsd:
                    dup = True
                    break
            if dup:
                break
        if not dup:
            kept.append((cid, e))
    from rdkit.Chem import Descriptors3D
    rg = np.array([Descriptors3D.RadiusOfGyration(mol, confId=cid) for cid, _ in kept])
    energy = np.array([e for _, e in kept])
    picks = _rg_spread(rg, energy, k)
    return dict(members=[kept[i] for i in picks], k_requested=int(k),
                k_obtained=len(picks), n_converged=len(converged), n_unique=len(kept),
                rule=rule, dedup_rmsd=dedup_rmsd, mirror_images_merged=achiral,
                n_symmetry_matches=len(maps))


def _ensemble_block(code, message, remedy):
    return (BLOCK, code, message, remedy)


def _weight_problems(weight, optimize):
    """MMFF energies never weight (section 2); DFT energies weight only
    DFT-optimised members, because single points on force-field geometries
    carry the force field's strain."""
    if weight in (None, "none"):
        return []
    if weight == "mmff":
        return [_ensemble_block(
            "WEIGHT_MMFF", "force-field energies may order members, never weight them",
            "drop the weights (statistics are unweighted), or use --weight dft "
            "with --optimize")]
    if weight == "dft":
        return [] if optimize else [_ensemble_block(
            "WEIGHT_NEEDS_OPTIMIZE",
            "DFT single points on force-field geometries are not conformer energies",
            "add --optimize so every member is a DFT minimum, or drop --weight")]
    return [_ensemble_block("WEIGHT_UNKNOWN", f"no weighting called {weight!r}",
                            "use --weight dft (with --optimize), or none")]


def _gate(probe, smiles, basis, spin, charge, require_stereo):
    from rdkit import Chem
    verdict, findings = check_structure(Chem.RemoveHs(probe), basis, spin=spin,
                                        maps_from=probe, smiles=smiles, charge=charge,
                                        require_stereo=require_stereo)
    return verdict, findings


def _identity(mol):
    """Canonical isomeric SMILES (the check) and InChIKey (a label only:
    standard InChI merges mobile-H tautomers, test_E8)."""
    from rdkit import Chem
    m = Chem.RemoveHs(Chem.Mol(mol))
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return dict(smiles=Chem.MolToSmiles(m), inchikey=Chem.MolToInchiKey(m))


def supplied_members(path, charge=None, basis="def2-tzvp", spin=0):
    """Read every record of a multi-record file through read_structure (the
    one reader) and check that they are conformers of ONE molecule in ONE
    configuration with ONE atom order (spec section 1). Record 1 is the
    approval. Returns (probe, [mol]); raises EnsembleRefused with every
    problem found, not only the first.

    Per member: a real 3D geometry with every hydrogen supplied (adding
    hydrogens would be generating geometry), verify_computed against the
    approval (another molecule, isomer or tautomer fails here), the same
    stereo completion as record 1 assigned from each member's own 3D
    coordinates (verify_computed alone accepts SOME completion), and
    verify_mapping index by index: a reordered record is refused, never
    trusted by file order.

    Review 6: every record passes the gate (S2: only record 1 was gated, so
    the ethyl cation, radical and anion made one ensemble, and the outcome
    depended on which came first), has record 1's formal charge, radical
    count and heavy-atom maps (the SCF gets one charge and spin; a site named
    by map must name the same atom in every member), and keeps its own record
    number (S6). No trans ring bond, allene axis or biaryl axis may differ
    from record 1's (S1: RDKit's stereo model sees none of them)."""
    from rdkit import Chem
    q = charge or 0
    records, probs, n_found = _mod_gate.read_structure(path, charge=q, record="all")
    if not records:
        raise EnsembleRefused(probs)
    first, probs = records[0]
    if first is None:
        raise EnsembleRefused(probs or [_ensemble_block(
            "MEMBER_UNREADABLE", "record 1 could not be read", "fix record 1")])
    if n_found < 2:
        raise EnsembleRefused([_ensemble_block(
            "ENSEMBLE_ONE_RECORD", f"{path} holds one record",
            "supply a multi-record SDF, or use --ensemble K to generate conformers")])
    members, out = [first], []
    for r, (m, p) in enumerate(records[1:], start=2):
        if m is None:
            out += [(s, c, msg if msg.startswith(f"record {r} ") else f"record {r}: {msg}", fix)
                    for s, c, msg, fix in p] or [
                _ensemble_block("MEMBER_UNREADABLE", f"record {r} could not be read",
                                f"fix or remove record {r}")]
        members.append(m)
    approval = Chem.RemoveHs(first)
    ref_smiles = None

    def state(m):
        return (Chem.GetFormalCharge(m), sum(a.GetNumRadicalElectrons() for a in m.GetAtoms()),
                tuple(a.GetAtomMapNum() for a in m.GetAtoms() if a.GetAtomicNum() > 1),
                tuple(a.GetIsotope() for a in m.GetAtoms()))

    ref_state, ref_signs = state(first), None
    for r, m in enumerate(members, start=1):
        if m is None:
            continue
        if r > 1:
            verdict, found = check_structure(Chem.RemoveHs(m), basis, spin=spin, maps_from=m,
                                             charge=charge)
            blocks = [(s, c, f"record {r}: {msg}", fix) for s, c, msg, fix in found if s == BLOCK]
            if blocks:
                out += blocks
                continue
            got = state(m)
            # isotopes are compared atom by atom only when the atom counts agree;
            # a member with other atoms is refused below (hydrogens, identity)
            same_n = len(got[3]) == len(ref_state[3])
            iso = [i for i, (x, y) in enumerate(zip(got[3], ref_state[3])) if x != y] if same_n else []
            for code, what, a, b in (("MEMBER_CHARGE", "formal charge", got[0], ref_state[0]),
                                     ("MEMBER_SPIN", "unpaired electrons", got[1], ref_state[1]),
                                     ("MEMBER_MAPS", "atom maps", got[2], ref_state[2]),
                                     # S11, the user's decision: one isotopologue per
                                     # ensemble, never normalised away
                                     ("MEMBER_ISOTOPES", "isotope labels at atoms",
                                      [(i, got[3][i]) for i in iso],
                                      [(i, ref_state[3][i]) for i in iso])):
                if a != b:
                    out.append(_ensemble_block(
                        code, f"record {r}: {what} {a}, record 1 {b}",
                        f"remove record {r}: one ensemble is one species, its atoms "
                        f"named the same way in every record"))
            if got[:3] != ref_state[:3] or iso:
                continue
        if not coordinates_fix_stereo(m):
            out.append(_ensemble_block(
                "MEMBER_NOT_3D", f"record {r} is not a 3D geometry",
                f"supply real 3D coordinates for record {r}, or remove it"))
            continue
        if Chem.AddHs(m).GetNumAtoms() != m.GetNumAtoms():
            out.append(_ensemble_block(
                "MEMBER_MISSING_H", f"record {r} lacks hydrogens",
                f"supply every hydrogen in record {r}: adding them would generate geometry"))
            continue
        spec = _mol_to_spec(m)
        ok, computed, why = _mod_gate.verify_computed(spec, approval)
        if r == 1:
            ref_smiles = computed
        if not ok:
            code = "MEMBER_STEREO" if "stereo" in why else "MEMBER_IDENTITY"
            out.append(_ensemble_block(
                code, f"record {r} is not record 1's molecule: {why} "
                      f"(record 1 {ref_smiles}, record {r} {computed or 'no match'})",
                f"remove record {r}: one ensemble is one molecule, one tautomer, "
                f"one protonation state and one stereoisomer"))
            continue
        if computed != ref_smiles:
            out.append(_ensemble_block(
                "MEMBER_STEREO", f"record {r} is another stereoisomer ({computed}, "
                                 f"record 1 {ref_smiles})",
                f"remove record {r}, or compute each stereoisomer as its own ensemble"))
            continue
        mapped, why_m = verify_mapping(spec, first)
        if not mapped:
            out.append(_ensemble_block(
                "MEMBER_ATOM_ORDER", f"record {r}: {why_m}",
                f"write record {r} with record 1's atom order"))
            continue
        signs = configuration_signs(Chem.RemoveHs(m))
        if ref_signs is None:
            ref_signs = signs
        elif signs != ref_signs:
            diff = sorted(k for k in signs if signs[k] != ref_signs.get(k))
            out.append(_ensemble_block(
                "MEMBER_STEREO", f"record {r} is another stereoisomer: {', '.join(diff)} "
                                 f"differ from record 1 (RDKit does not see these)",
                f"remove record {r}, or compute each stereoisomer as its own ensemble"))
    if out:
        raise EnsembleRefused(out)
    # review 6 S10: one labelling of diastereotopic groups across the members
    if not _is_achiral(first):
        target = prochiral_labels(first)
        for r, m in enumerate(members[1:], start=2):
            try:
                moved = relabel_prochiral(m, -1, target)
            except ValueError as e:
                raise EnsembleRefused([_ensemble_block(
                    "MEMBER_ATOM_ORDER", f"record {r}: {e}",
                    f"write record {r} with record 1's atom order")]) from None
            m.SetProp("_relabelled", json.dumps(moved))
    return first, members


def plan_ensemble(smiles=None, path=None, ensemble=None, charge=None, spin=0,
                  basis="def2-tzvp", weight=None, optimize=False, n_embed=N_EMBED,
                  seed=0xC0FFEE, dedup_rmsd=DEDUP_RMSD, rule="rg_spread", max_iters=2000):
    """Everything an ensemble needs before its first SCF: parse, gate, then
    either generate and select (ensemble = K) or read and check the supplied
    members (ensemble = "supplied"). Raises EnsembleRefused before any
    compute; with no --force, because an ensemble record has no
    validity.input to carry a forced member.

    Returns a dict: source, identity (the approved canonical isomeric SMILES
    and its InChIKey), gate findings, protocol, and members, each with its
    spec (the coordinates PySCF will receive), its shape descriptors, and
    for a generated ensemble its embedding conformer id and force-field
    energy (ordering only, never a weight)."""
    from rdkit import Chem
    problems = _weight_problems(weight, optimize)
    supplied = ensemble == "supplied"
    if not supplied and not (isinstance(ensemble, int) and not isinstance(ensemble, bool)
                             and ensemble >= 1):
        problems.append(_ensemble_block(
            "ENSEMBLE_K", f"--ensemble must be a positive K or 'supplied', not {ensemble!r}",
            "give the number of conformers to compute"))
    if supplied and not path:
        problems.append(_ensemble_block(
            "ENSEMBLE_SOURCE", "a supplied ensemble is read from a multi-record file",
            "pass the conformers as one SDF, or use --ensemble K with --smiles"))
    if not supplied and isinstance(ensemble, int) and ensemble > n_embed:
        problems.append(_ensemble_block(
            "ENSEMBLE_K", f"K = {ensemble} is more than the {n_embed} conformers embedded",
            "lower K, or embed more conformers"))
    if problems:
        raise EnsembleRefused(problems)
    q = charge or 0
    probe, probs = parse_for_check(smiles=smiles, path=path, charge=q,
                                   record=1 if supplied else None)
    if probe is None:
        raise EnsembleRefused(probs)
    # one stereoisomer per ensemble: a generated one must have nothing open,
    # or ETKDG picks a configuration per embedding (E13)
    verdict, findings = _gate(probe, smiles, basis, spin, charge, not supplied)
    if verdict == BLOCK:
        raise EnsembleRefused([f for f in findings if f[0] == BLOCK])
    if supplied:
        first, mols = supplied_members(path, charge=charge, basis=basis, spin=spin)
        members = [dict(record=r, spec=_mol_to_spec(m), _mol=m, _cid=-1,
                        relabelled=json.loads(m.GetProp("_relabelled")) if m.HasProp("_relabelled") else [],
                        geometry_origin=next((m.GetProp(k) for k in ("espmap_geometry_origin",
                                                                      "geometry")
                                              if m.HasProp(k)), None),
                        configuration=configuration_signs(Chem.RemoveHs(m)),
                        **shape_descriptors(m))
                   for r, m in enumerate(mols, start=1)]
        protocol = dict(source="supplied", path=str(path), k_requested=len(mols),
                        k_obtained=len(mols))
        identity = _identity(first)
    else:
        mol = Chem.AddHs(Chem.RemoveHs(probe))
        mol.RemoveAllConformers()
        _, ff, spread, n_emb, n_conv, converged = _mod_geometry._embed_and_minimise(
            mol, n_embed, seed, max_iters=max_iters)
        # Review 6 S1: the embedder works from the graph, which carries no
        # trans-ring helicity, allene axis or biaryl axis. A 3D input fixes
        # them: keep only the conformers in the file's configuration. From a
        # SMILES, --require-stereo has already refused any such element.
        heavy = Chem.RemoveHs(mol)
        ref = (configuration_signs(Chem.RemoveHs(probe))
               if coordinates_fix_stereo(probe) else None)
        n_other = 0
        if ref:
            keep = [(c, e) for c, e in converged if configuration_signs(heavy, c) == ref]
            n_other = len(converged) - len(keep)
            if not keep:
                raise EnsembleRefused([_ensemble_block(
                    "ENSEMBLE_CONFIGURATION",
                    f"no embedded conformer has the input's configuration {ref}",
                    "supply the conformers (--ensemble supplied)")])
            converged = keep
        try:
            sel = select_ensemble(mol, converged, ensemble, dedup_rmsd=dedup_rmsd, rule=rule)
        except ValueError as e:
            raise EnsembleRefused([_ensemble_block(
                "SYMMETRY_TOO_LARGE", str(e),
                "supply the conformers (--ensemble supplied)")]) from None
        signs = [configuration_signs(heavy, c) for c, _ in sel["members"]]
        if any(s != signs[0] for s in signs):
            raise EnsembleRefused([_ensemble_block(
                "MEMBER_STEREO", f"the selected members differ in {signs}",
                "fix every stereo element in the input")])
        approval = Chem.RemoveHs(probe)
        members, bad = [], []
        # review 6 S10: ETKDG places diastereotopic groups either way round
        target = None if _is_achiral(mol) else prochiral_labels(mol, sel["members"][0][0])
        for cid, e in sel["members"]:
            moved = []
            if target is not None:
                try:
                    moved = relabel_prochiral(mol, cid, target)
                except ValueError as err:
                    bad.append(_ensemble_block("MEMBER_ATOM_ORDER", f"embedded conformer {cid}: {err}",
                                               "report this"))
            spec = _mol_to_spec(mol, cid)
            ok, computed, why = _mod_gate.verify_computed(spec, approval)
            mapped, why_m = verify_mapping(spec, approval)
            if not (ok and mapped):
                bad.append(_ensemble_block(
                    "MEMBER_IDENTITY", f"embedded conformer {cid}: {why or why_m}",
                    "report this: the embedder changed the approved structure"))
            members.append(dict(embed_conf_id=cid, mmff_energy=e, spec=spec, _mol=mol,
                                _cid=cid, relabelled=moved,
                                geometry_origin=("etkdg_mmff94s" if ff == "MMFF94s"
                                                 else "etkdg_uff"),
                                configuration=signs[len(members)],
                                **shape_descriptors(mol, cid)))
        if bad:
            raise EnsembleRefused(bad)
        protocol = dict(source="generated", n_embed=n_embed, n_embedded=n_emb,
                        seed=seed, forcefield=ff,
                        forcefield_spread=spread, n_other_configuration=n_other,
                        **{k: v for k, v in sel.items() if k != "members"})
        identity = _identity(probe)
    identity.update(charge=Chem.GetFormalCharge(probe),
                    n_radical=int(sum(a.GetNumRadicalElectrons() for a in probe.GetAtoms())),
                    atom_maps=[a.GetAtomMapNum() for a in probe.GetAtoms() if a.GetAtomicNum() > 1],
                    isotope_labels=[[a.GetIdx(), a.GetIsotope()] for a in probe.GetAtoms()
                                    if a.GetIsotope()],
                    configuration=members[0].get("configuration", {}) if members else {})
    return dict(identity=identity, source=protocol["source"], protocol=protocol,
                gate=findings, members=members,
                folded_count=sum(m["folded"] for m in members),
                weight=weight or "none")


ENSEMBLE_SCHEMA = "espmap.ensemble/1"


# CONV_TOL_KCAL is the one ensemble constant still PROVISIONAL: section 5's
# convergence tolerance has not been measured, and the record says so
# (convergence.status). The thresholds that decide membership are measured
# (DEDUP_RMSD, CONTACT_MIN_BONDS: section 8.2).
CONV_TOL_KCAL = 1.0


BOOTSTRAP_N = 1000


# what --weight dft weights are, in the record (review 7 R7-3)
WEIGHTS_ARE = ("Boltzmann factors of the SCF electronic energies of the retained, "
               "deduplicated optimised minima at temperature_K: not a thermodynamic "
               "population (no zero-point, thermal or entropic terms, no unsampled minima)")


BOLTZMANN_T = 298.15


KB_KCAL = 0.0019872043


def member_label(i):
    """conf_00, conf_01, ... in selection order: zero-based, so files the
    Atlas already holds under spa.espmap_ensemble/0 (conf_00 = the lowest
    MMFF member) stay valid under espmap.ensemble/1."""
    return f"conf_{i:02d}"


def spec_sha1(spec):
    """geometry.sha1 of the record the member run will write, from its spec:
    the same canonical text as geometry_record."""
    rows = [r.split() for r in spec.split(";")]
    return _sha1("\n".join(f"{r[0]} {float(r[1]):.8f} {float(r[2]):.8f} {float(r[3]):.8f}"
                           for r in rows))


def write_member_sdf(path, mol, conf_id, origin):
    """One member as a one-record SDF, hydrogens and atom maps kept, its
    geometry origin declared so it reaches analysis_key (geometry_method)."""
    from rdkit import Chem
    m = Chem.Mol(mol, confId=conf_id) if conf_id != -1 else Chem.Mol(mol)
    if origin:
        m.SetProp("espmap_geometry_origin", origin)
    w = Chem.SDWriter(str(path))
    w.write(m, confId=conf_id)
    w.close()


def ensemble_identity(plan):
    """The molecule an ensemble is of, as the record states it. One function,
    so the record, the run manifest and ensemble_key cannot disagree."""
    ident = plan["identity"]
    return dict(smiles=ident["smiles"], inchikey=ident["inchikey"],
                charge=ident["charge"], n_radical=ident["n_radical"],
                atom_maps=ident.get("atom_maps", []),
                configuration=ident.get("configuration", {}),
                isotopes="must_match", isotope_labels=ident.get("isotope_labels", []))


RUN_MANIFEST = "run_manifest.json"


def _check_run_manifest(out, manifest):
    """Review 7 R7-1: resume authenticated the geometry, not the calculation.
    A rerun under another basis or solvent in the same directory kept every
    member, and a deterministic failure under one protocol suppressed the run
    under another. The directory now holds the manifest of the run that made
    it, and a rerun that asks for anything else is refused: recomputing into
    the same namespace would leave two protocols' files under one name."""
    import json
    path = out / RUN_MANIFEST
    if path.exists():
        old = json.loads(path.read_text(encoding="utf-8"))
        if old != manifest:
            diff = sorted(k for k in set(old) | set(manifest) if old.get(k) != manifest.get(k))
            raise EnsembleRefused([_ensemble_block(
                "ENSEMBLE_RESUME_PROTOCOL_MISMATCH",
                f"{out} was computed with another {', '.join(diff)}",
                "use a new output directory for another protocol, molecule or member set")])
        return
    if any((out / "conformers").glob("*.json")) or (out / "run_log.jsonl").exists():
        raise EnsembleRefused([_ensemble_block(
            "ENSEMBLE_RESUME_PROTOCOL_MISMATCH",
            f"{out} holds member runs but no {RUN_MANIFEST}, so what computed them is unknown",
            "use a new output directory")])
    path.write_text(json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def _member_complete(json_path, npz_path, sha1):
    """Resume only a member whose record parses, carries the expected
    geometry, and whose NPZ exists with the same geometry. The runner renames
    finished outputs into place NPZ first, so a killed run leaves no file
    that looks complete; this check is the second line."""
    import json
    try:
        rec = json.loads(json_path.read_text(encoding="utf-8"))
        with np.load(npz_path) as z:
            npz_sha1 = str(z["geometry_sha1"])
    except Exception:
        return False
    # an optimised member's record holds the optimised geometry and names
    # the input it started from (E11, found by the v0.3.0 acceptance run)
    g = rec.get("geometry", {})
    started_from = g.get("sha1") if g.get("optimised_from_sha1") is None else g["optimised_from_sha1"]
    return started_from == sha1 and g.get("sha1") == npz_sha1


def failure_kind(rc, stderr):
    """Whether a failed member run may be retried. Only an infrastructure
    failure may: a signal or OOM kill, a timeout, a MemoryError. A kill is
    infrastructure whatever partial output it left: *.part files are not
    records, and they are never renamed into place. Anything else (a gate refusal, a failed surface check, an
    SCF that did not converge) is a property of the geometry under the
    protocol, and rerunning until it passes would be selection on outcome
    (Arrowfield's review of #76)."""
    if rc == 0:
        return "ok"
    killed = rc < 0 or rc in (137, 139) or "MemoryError" in (stderr or "")
    return "infrastructure" if killed else "deterministic"


def _run_member_process(argv, cwd, env, timeout):
    import os
    import subprocess
    import time
    from pathlib import Path
    t0 = time.time()
    try:
        src_entry = Path(_mod_records._SOURCE_FILE).resolve()
        child_env = env
        if src_entry.name == "esp_map.py" and src_entry.is_file():
            cmd = [sys.executable, str(src_entry)] + argv
        else:
            cmd = [sys.executable, "-m", "espmap"] + argv
            child_env = dict(os.environ if env is None else env)
            pkg_root = str(Path(__file__).resolve().parents[1])
            cur_pp = child_env.get("PYTHONPATH", "")
            if pkg_root not in cur_pp.split(os.pathsep):
                child_env["PYTHONPATH"] = pkg_root + (os.pathsep + cur_pp if cur_pp else "")
        r = subprocess.run(cmd, cwd=cwd,
                           env=child_env, capture_output=True, text=True, timeout=timeout)
        rc, err = r.returncode, r.stderr
        if rc != 0 and r.stdout.strip():
            # the gate prints its refusal (READ_ERROR, a BLOCK) to stdout: without
            # it the run log said nothing about why the member failed (v0.3.1,
            # found by use)
            err = (err or "").rstrip() + "\n" + "\n".join(r.stdout.strip().splitlines()[-5:])
    except subprocess.TimeoutExpired as e:
        rc, err = -9, f"timeout after {timeout} s\n{e.stderr or ''}"
    return rc, time.time() - t0, err


def run_ensemble(plan, outdir, member_args=(), runner=None, timeout=None, log=print,
                 subject=None):
    """Compute every planned member as an ordinary espmap.record/1, one
    process per member, and write the ensemble record (docs/ensemble-spec.md
    section 4) beside them. Resumable: a member whose record and NPZ already
    hold its geometry is not recomputed.

    Layout under outdir: conformers/conf_NN.sdf (the input), conformers/
    conf_NN.json (the member record), conf_NN.npz (its surface), run_log.jsonl
    (rc, wall time and stderr tail of every run), ensemble.json.

    member_args are passed to every member run (--xc, --basis, --solvent,
    --density-fit, --sites ...). Each run writes to *.part names, renamed
    into place NPZ first and only on success. A failed member is excluded
    with its reason, Rg and folded call: never dropped, never retried under
    the same name. Each run gets its own PYSCF_TMPDIR.

    runner(argv, cwd, env, timeout) -> (rc, wall_s, stderr) is injectable
    for tests; the default starts this file as a new process."""
    import json
    import os
    if subject is not None:
        plan = dict(plan, subject=subject)
    runner = runner or _run_member_process
    # absolute: each member runs with cwd = out, where a path relative to the
    # caller does not resolve (v0.3.1: every member failed in a second)
    out = Path(outdir).resolve()
    conf_dir = out / "conformers"
    conf_dir.mkdir(parents=True, exist_ok=True)
    log_path = out / "run_log.jsonl"
    from rdkit import Chem
    inputs = []
    for i, m in enumerate(plan["members"]):
        # the SDF is the member's input, and it keeps 4 decimals: the record
        # will carry the geometry as written, so the expected sha1 is read back
        sdf = conf_dir / f"{member_label(i)}.sdf"
        write_member_sdf(sdf, m["_mol"], m["_cid"], m.get("geometry_origin"))
        inputs.append(spec_sha1(_mol_to_spec(Chem.MolFromMolFile(str(sdf), removeHs=False))))
    _check_run_manifest(out, dict(schema="espmap.ensemble_run/1",
                                  identity=ensemble_identity(plan),
                                  member_args=[str(x) for x in member_args],
                                  member_inputs=inputs,
                                  # R7-7: one numerical behaviour per directory
                                  measurement_contract=_mod_constants.MEASUREMENT_CONTRACT))
    history = {}
    if log_path.exists():
        for line in log_path.read_text(encoding="utf-8").splitlines():
            x = json.loads(line)
            history.setdefault(x["conformer"], []).append(x)
    done, failed = [], []
    for i, m in enumerate(plan["members"]):
        label = member_label(i)
        sdf, js, nz = conf_dir / f"{label}.sdf", conf_dir / f"{label}.json", out / f"{label}.npz"
        sha1 = inputs[i]
        if _member_complete(js, nz, sha1):
            log(f"{label}: done earlier, kept")
            done.append((i, label))
            continue
        final = next((x for x in history.get(label, []) if x.get("kind") == "deterministic"), None)
        if final:
            log(f"{label}: failed deterministically earlier, not retried")
            failed.append((i, label, final["rc"], final["stderr_tail"]))
            continue
        part_js, part_nz = conf_dir / f"{label}.part.json", out / f"{label}.part.npz"
        tmp = out / "pyscf_tmp" / label
        tmp.mkdir(parents=True, exist_ok=True)
        env = dict(os.environ, PYSCF_TMPDIR=str(tmp))
        argv = ["--file", str(sdf), "--json", str(part_js), "--npz", str(part_nz),
                "--out", str(out / f"{label}.png")] + list(member_args)
        rc, wall, err = runner(argv, str(out), env, timeout)
        ok = rc == 0 and part_js.exists() and part_nz.exists()
        if ok:
            os.replace(part_nz, nz)
            os.replace(part_js, js)
            ok = _member_complete(js, nz, sha1)
        tail = "\n".join((err or "").strip().splitlines()[-5:])
        kind = "ok" if ok else failure_kind(rc if rc != 0 else 1, err)
        entry = dict(conformer=label, rc=rc, wall_s=round(wall, 1), ok=ok, kind=kind,
                     stderr_tail=tail)
        history.setdefault(label, []).append(entry)
        with log_path.open("a", encoding="utf-8") as f:
            f.write(json.dumps(entry) + "\n")
        log(f"{label}: {'ok' if ok else f'FAILED rc={rc}'} ({wall:.0f} s)")
        (done if ok else failed).append((i, label) if ok else (i, label, rc, tail))
    rec = assemble_ensemble(plan, out, done, failed, history)
    (out / "ensemble.json").write_text(json.dumps(rec, indent=2) + "\n", encoding="utf-8")
    return rec


def _optimised_mol(m, rec):
    """Plan member m's molecule (bonds, maps, hydrogens) carrying the final
    coordinates of its optimised record, or None when the record's atoms are
    not m's atoms in m's order."""
    from rdkit import Chem
    from rdkit.Geometry import Point3D
    g = rec.get("geometry", {})
    mc = Chem.Mol(m["_mol"], confId=m["_cid"]) if m["_cid"] != -1 else Chem.Mol(m["_mol"])
    if g.get("symbols") != [a.GetSymbol() for a in mc.GetAtoms()] or not g.get("xyz_angstrom"):
        return None
    conf = mc.GetConformer()
    for i, (x, y, z) in enumerate(g["xyz_angstrom"]):
        conf.SetAtomPosition(i, Point3D(x, y, z))
    return mc


def _same_minimum(a, b, dedup_rmsd=DEDUP_RMSD, max_matches=SYMMETRY_MATCH_CAP):
    """Symmetry-aware heavy-atom RMSD of two final geometries of one molecule
    (mirror image included for an achiral one, as select_ensemble does), and
    whether it is below dedup_rmsd."""
    from rdkit import Chem
    from rdkit.Chem import rdMolAlign
    ha, hb = Chem.RemoveHs(a), Chem.RemoveHs(b)
    matches = ha.GetSubstructMatches(ha, uniquify=False, useChirality=False,
                                     maxMatches=max_matches)
    maps = [list(zip(mt, range(ha.GetNumAtoms()))) for mt in matches]
    probes = [ha]
    if _is_achiral(a):
        mirror = Chem.Mol(ha)
        c = mirror.GetConformer()
        for i in range(mirror.GetNumAtoms()):
            p = c.GetAtomPosition(i)
            c.SetAtomPosition(i, (p.x, p.y, -p.z))
        probes.append(mirror)
    r = min(rdMolAlign.GetBestRMS(Chem.Mol(p), hb, map=maps) for p in probes)
    return float(r), bool(r < dedup_rmsd)


def _stats(values):
    """mean, sd (ddof 1), min, max, range, n over the finite values."""
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if len(v) == 0:
        return dict(mean=None, sd=None, min=None, max=None, range=None, n=0)
    return dict(mean=float(v.mean()), sd=float(v.std(ddof=1)) if len(v) > 1 else None,
                min=float(v.min()), max=float(v.max()), range=float(v.max() - v.min()),
                n=int(len(v)))


def _bootstrap_mean(values, n=BOOTSTRAP_N, seed=0):
    v = np.array([x for x in values if x is not None and np.isfinite(x)], float)
    if len(v) < 2:
        return None
    rng = np.random.default_rng(seed)
    means = rng.choice(v, size=(n, len(v)), replace=True).mean(axis=1)
    return [float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))]


def _site_values(rec):
    """{site key: {rule: V_area_mean}} for one member record: reaction sites
    by label and atom list, single atoms by index and map. Keyed by the
    definition, never by a label alone (review 5 R5)."""
    out = {}
    s = rec.get("sites") or {}
    for e in s.get("reaction_sites") or []:
        key = f"site {e.get('label')} {e.get('atoms')}"
        out[key] = {r: (e.get(r) or {}).get("V_area_mean_kcal_mol") for r in PARTITION_RULES}
    for e in s.get("atoms") or []:
        key = f"atom {e['index']} map {e.get('atom_map') or 0} {e['element']}"
        out[key] = {r: (e.get(r) or {}).get("V_area_mean_kcal_mol") for r in PARTITION_RULES}
    return out


def _convergence(series):
    """Section 5 for one statistic over members in selection order: the
    running mean and range, and converged = adding the last third moved the
    mean by no more than CONV_TOL_KCAL."""
    v = [x for x in series if x is not None and np.isfinite(x)]
    if len(v) < 3:
        return dict(running_mean=[float(np.mean(v[:k + 1])) for k in range(len(v))],
                    running_range=[float(np.ptp(v[:k + 1])) for k in range(len(v))],
                    shift_last_third=None, converged=None)
    cut = len(v) - max(1, len(v) // 3)
    shift = abs(float(np.mean(v)) - float(np.mean(v[:cut])))
    return dict(running_mean=[float(np.mean(v[:k + 1])) for k in range(len(v))],
                running_range=[float(np.ptp(v[:k + 1])) for k in range(len(v))],
                shift_last_third=shift, converged=bool(shift <= CONV_TOL_KCAL))


def assemble_ensemble(plan, outdir, done, failed, history=None):
    """The espmap.ensemble/1 record from the member records on disk. Every
    member must share one analysis_key (E10): a mixed-level ensemble raises
    EnsembleRefused here, after compute, rather than being averaged."""
    import hashlib
    import json
    import re
    from pathlib import Path
    out = Path(outdir)
    members, excluded, recs = [], [], []
    history = history or {}

    def attempts(label):
        h = history.get(label, [])
        return dict(attempts=len(h),
                    earlier_failures=[f"{x['kind']}, rc {x['rc']}: "
                                      f"{(x['stderr_tail'] or '').splitlines()[-1:] or ''}"
                                      for x in h if not x.get("ok")])
    for i, label in done:
        js = out / "conformers" / f"{label}.json"
        rec = json.loads(js.read_text(encoding="utf-8"))
        recs.append((i, label, rec, js))
    keys = {r["analysis_key"] for _, _, r, _ in recs}
    if len(keys) > 1:
        raise EnsembleRefused([_ensemble_block(
            "ENSEMBLE_MIXED_ANALYSIS", f"members carry {len(keys)} analysis_keys",
            "compute every member with one protocol")])
    for i, label, rc, tail in failed:
        m = plan["members"][i]
        excluded.append(dict(conformer=label, embed_conf_id=m.get("embed_conf_id"),
                             source_record=m.get("record"), code="MEMBER_RUN_FAILED",
                             reason=f"member run failed, rc {rc}: {tail.splitlines()[-1] if tail else ''}",
                             folded=m["folded"], rg_angstrom=m["rg"], **attempts(label)))
    kept = []
    for i, label, rec, js in recs:
        m = plan["members"][i]
        v = rec["validity"]
        if not (v.get("input") and v.get("surface") and v.get("electronic")):
            why = [k for k in ("input", "surface", "electronic") if not v.get(k)]
            excluded.append(dict(conformer=label, embed_conf_id=m.get("embed_conf_id"),
                                 source_record=m.get("record"), code="MEMBER_INVALID",
                                 reason=f"member validity false: {', '.join(why)}",
                                 folded=m["folded"], rg_angstrom=m["rg"], **attempts(label)))
            continue
        kept.append((i, label, rec, js))
    # Review 7 R7-3: with --optimize, the ESP and the energy are the final
    # geometry's but Rg, extent, asphericity, contacts, folded and the
    # configuration were the start's, and starts that reached one minimum
    # were each weighted. Shape and configuration are now read from the
    # record's final coordinates; a member whose optimisation changed the
    # configuration is excluded; and of the starts that reach one minimum
    # (symmetric heavy-atom RMSD below DEDUP_RMSD) the first in selection
    # order is kept, the rest excluded with duplicate_minimum_of.
    from rdkit import Chem
    shape, final_mol, retained = {}, {}, []
    ref_conf = plan["identity"].get("configuration", {})
    for i, label, rec, js in kept:
        m = plan["members"][i]
        if not rec["settings"].get("optimize"):
            shape[i] = dict(rg=m["rg"], extent=m["extent"], asphericity=m["asphericity"],
                            contacts=m["contacts"], folded=m["folded"],
                            configuration=m.get("configuration", {}), shape_from="input")
            retained.append((i, label, rec, js))
            continue
        mc = _optimised_mol(m, rec)
        if mc is None:
            excluded.append(dict(conformer=label, embed_conf_id=m.get("embed_conf_id"),
                                 source_record=m.get("record"), code="MEMBER_GEOMETRY_UNREADABLE",
                                 reason="optimised record's atoms are not the member's atoms in "
                                        "its order, so its final shape cannot be read",
                                 folded=None, rg_angstrom=None, **attempts(label)))
            continue
        d = shape_descriptors(mc)
        shape[i] = dict(d, configuration=configuration_signs(Chem.RemoveHs(mc)),
                        shape_from="optimised")
        if shape[i]["configuration"] != ref_conf:
            excluded.append(dict(conformer=label, embed_conf_id=m.get("embed_conf_id"),
                                 source_record=m.get("record"), code="MEMBER_CONFIGURATION_CHANGED",
                                 reason=f"optimisation changed the configuration to "
                                        f"{shape[i]['configuration']}, not {ref_conf}",
                                 folded=d["folded"], rg_angstrom=d["rg"], **attempts(label)))
            continue
        twin = None
        for j, other, *_ in retained:
            if j in final_mol:
                rms, same = _same_minimum(mc, final_mol[j])
                if same:
                    twin = (other, rms)
                    break
        if twin:
            excluded.append(dict(conformer=label, embed_conf_id=m.get("embed_conf_id"),
                                 source_record=m.get("record"), code="MEMBER_DUPLICATE_MINIMUM",
                                 reason=f"optimised to the same minimum as {twin[0]} (heavy-atom "
                                        f"RMSD {twin[1]:.3f} A < {DEDUP_RMSD} A); counted once",
                                 duplicate_minimum_of=twin[0],
                                 folded=d["folded"], rg_angstrom=d["rg"], **attempts(label)))
            continue
        final_mol[i] = mc
        retained.append((i, label, rec, js))
    kept = retained
    rg_by = {i: shape[i]["rg"] for i, *_ in kept}
    ext_i = max(rg_by, key=lambda i: rg_by[i] if rg_by[i] is not None else -1) if rg_by else None
    genus_ref = next((r["results"]["surface"].get("genus") for i, _, r, _ in kept if i == ext_i), None)
    weights = None
    if plan.get("weight") == "dft" and kept:
        e = np.array([r["results"]["e_tot_Ha"] for *_, r, _ in kept]) * HA2KCAL
        w = np.exp(-(e - e.min()) / (KB_KCAL * BOLTZMANN_T))
        weights = w / w.sum()
    for k, (i, label, rec, js) in enumerate(kept):
        m = plan["members"][i]
        genus = rec["results"]["surface"].get("genus")
        g_ex = genus - genus_ref if genus is not None and genus_ref is not None else None
        npz = out / f"{label}.npz"
        sh = shape[i]
        members.append(dict(
            conformer=label, member_id=rec["geometry"]["sha1"],
            embed_conf_id=m.get("embed_conf_id"), source_record=m.get("record"),
            record=f"conformers/{label}.json",
            record_sha256=hashlib.sha256(js.read_bytes()).hexdigest(),
            npz=f"{label}.npz" if npz.exists() else None,
            npz_sha256=hashlib.sha256(npz.read_bytes()).hexdigest() if npz.exists() else None,
            geometry_sha1=rec["geometry"]["sha1"],
            mmff_dE_kcal=(m["mmff_energy"] - min(x["mmff_energy"] for x in plan["members"])
                          if m.get("mmff_energy") is not None else None),
            rg_angstrom=sh["rg"], extent_angstrom=sh["extent"], asphericity=sh["asphericity"],
            contacts=sh["contacts"], folded=sh["folded"], shape_from=sh["shape_from"],
            genus=genus, genus_excess=g_ex,
            folded_genus_disagree=bool(g_ex is not None and sh["folded"] != (g_ex > 0)),
            configuration=sh["configuration"],
            relabelled=m.get("relabelled", []),
            optimized=bool(rec["settings"].get("optimize")),
            scf_energy_Ha=rec["results"].get("e_tot_Ha"),
            weight=float(weights[k]) if weights is not None else None,
            validity=rec["validity"], **attempts(label)))
    ext = [mm["conformer"] for mm in members if not mm["folded"]]
    pops = {"all": [mm["conformer"] for mm in members], "extended": ext}
    by_label = {label: rec for _, label, rec, _ in kept}
    results = {"per_member": {lab: dict(V_min_kcal_mol=r["results"]["V_min_kcal_mol"],
                                        V_max_kcal_mol=r["results"]["V_max_kcal_mol"])
                              for lab, r in by_label.items()}}
    for q in ("V_min_kcal_mol", "V_max_kcal_mol"):
        results[q] = {p: _stats([by_label[l]["results"][q] for l in labs])
                      for p, labs in pops.items()}
    site_vals = {lab: _site_values(r) for lab, r in by_label.items()}
    sites, conv, not_conv = None, {}, []
    if site_vals and all(site_vals.values()):
        sites = {}
        for key in site_vals[members[0]["conformer"]]:
            sites[key] = {}
            for rule in PARTITION_RULES:
                per = {lab: site_vals[lab].get(key, {}).get(rule) for lab in pops["all"]}
                entry = {"per_member": per}
                for p, labs in pops.items():
                    entry[p] = dict(_stats([per[l] for l in labs]),
                                    bootstrap95_mean=_bootstrap_mean([per[l] for l in labs]))
                sites[key][rule] = entry
                c = _convergence([per[l] for l in pops["all"]])
                conv[f"{key} | {rule}"] = c
                if c["converged"] is False:
                    not_conv.append(f"{key} | {rule}")
    # per site: true, false, or null (fewer than 3 usable values, e.g. an
    # atom with no surface under one rule). Overall: false if any judgeable
    # site fails, true if any is judgeable and none fails, null if none is
    # judgeable. A never-judgeable site used to make the whole ensemble null,
    # hiding E4's 7 non-converged sites (the v0.3.0 acceptance run).
    judged = [c["converged"] for c in conv.values() if c["converged"] is not None]
    not_judgeable = [k for k, c in conv.items() if c["converged"] is None]
    converged = (False if False in judged else True) if judged else None
    first = recs[0][2] if recs else None
    sel = plan["protocol"]
    generated = plan["source"] == "generated"
    protocol = dict(
        source=plan["source"], input_file=sel.get("path"),
        n_embed=sel.get("n_embed"), n_embedded=sel.get("n_embedded"),
        n_converged=sel.get("n_converged"), seed=sel.get("seed"),
        forcefield=sel.get("forcefield"),
        n_other_configuration=sel.get("n_other_configuration"),
        selection=dict(
            method=(f"lowest MMFF + {sel['k_requested'] - 1} across Rg of {sel.get('n_embed')} "
                    f"ETKDG, heavy-atom RMSD {sel.get('dedup_rmsd')} A" if generated
                    else "every record of the supplied file"),
            rule="rg_spread" if generated else "supplied_all",
            rg_definition="rdkit_Descriptors3D_mass_weighted_all_atoms",
            dedup_rmsd_A=sel.get("dedup_rmsd") if generated else None,
            dedup_atoms="heavy" if generated else None,
            dedup_status=DEDUP_STATUS.split(": ", 1)[0] if generated else None,
            dedup_source=DEDUP_STATUS.split(": ", 1)[1] if generated else None,
            mirror_images_merged=bool(sel.get("mirror_images_merged")),
            n_unique=sel.get("n_unique", sel.get("k_obtained")),
            n_symmetry_matches=sel.get("n_symmetry_matches"),
            symmetry_match_cap=SYMMETRY_MATCH_CAP if "SYMMETRY_MATCH_CAP" in globals() else None),
        weighting=plan.get("weight", "none"),
        weights_are=(WEIGHTS_ARE if plan.get("weight") == "dft" else None),
        temperature_K=BOLTZMANN_T if plan.get("weight") == "dft" else None)
    akey = first["analysis_key"] if first else None
    timing_free = {k: v for k, v in protocol.items() if k != "input_file"}
    prov = (first or {}).get("provenance", {})
    identity = ensemble_identity(plan)
    # a start that reached a kept minimum is represented by it: not a failure
    failures = [e for e in excluded if e.get("code") != "MEMBER_DUPLICATE_MINIMUM"]
    # Review 7 R7-2: (analysis_key, protocol) alone collided across molecules
    # and across supplied conformer sets of one molecule. The key now names
    # what exists: the molecule, the protocol, and the ordered members.
    ensemble_key = _sha1(json.dumps(dict(
        schema=ENSEMBLE_SCHEMA, identity=identity, analysis_key=akey, protocol=timing_free,
        members=[[mm["conformer"], mm["member_id"]] for mm in members],
        excluded=[e["conformer"] for e in excluded]), sort_keys=True))
    return dict(
        schema=ENSEMBLE_SCHEMA, subject=plan.get("subject"),
        ensemble_key=ensemble_key,
        analysis_key=akey, analysis=first["key_fields"]["analysis"] if first else None,
        espmap=dict(version=prov.get("espmap_version", _mod_constants.__version__),
                    commit=(prov.get("code") if re.fullmatch(r"[0-9a-f]{7,40}", str(prov.get("code")))
                            else None),
                    code=prov.get("code"), rdkit=prov.get("rdkit"), pyscf=prov.get("pyscf")),
        identity=identity,
        protocol=protocol, k_requested=sel["k_requested"], k_obtained=len(members),
        folded_rule=dict(min_bonds=CONTACT_MIN_BONDS, slack_A=CONTACT_SLACK,
                         radii="Bondi; Mantina 2009 for B",
                         status=CONTACT_RULE_STATUS.split(": ", 1)[0],
                         source=CONTACT_RULE_STATUS.split(": ", 1)[1]),
        members=members, excluded=excluded,
        convergence=dict(conv_tol_kcal=CONV_TOL_KCAL, status="provisional",
                         converged=converged, not_converged=not_conv,
                         not_judgeable=not_judgeable, per_site=conv),
        kish_n=(float(1 / np.sum(weights ** 2)) if weights is not None else None),
        results=results, sites=sites,
        validity=dict(members=bool(members) and not failures,
                      # null when not judgeable (fewer than 3 usable values, or no
                      # site table): not measured is not failed
                      convergence=converged,
                      # review 7 R7-9: means only "no folded member was
                      # excluded", never "the sample is unbiased"; the name
                      # stays because ensemble/1 is frozen (ensemble/2 may
                      # rename it)
                      unbiased=not any(e["folded"] for e in failures)))


# flags the ensemble command sets per member, never passed through
_ENSEMBLE_OWN = {"--smiles": 1, "--file": 1, "--record": 1, "--json": 1, "--npz": 1,
                 "--out": 1, "--html": 1, "--ensemble": 1, "--ensemble-dir": 1,
                 "--subject": 1, "--n-embed": 1, "--weight": 1, "--seed": 1,
                 "--nconfs": 1, "--geometry-origin": 1, "--check": 0}


# flags passed through to members whose value is a file: a member runs in the
# ensemble directory, so they are made absolute against the caller's directory
_ENSEMBLE_PATHS = {"--sites"}


def member_argv(argv, cwd=None):
    """The command line every member run gets: everything the user gave
    (--xc, --basis, --solvent, --density-fit, --sites, --optimize ...)
    except the flags the ensemble command sets per member. With cwd, a
    relative file argument is resolved against it."""
    def where(p):
        return str((Path(cwd) / p).resolve()) if cwd is not None else p
    out, skip, path_next = [], 0, False
    for x in argv:
        if skip:
            skip -= 1
            continue
        if path_next:
            out.append(where(x))
            path_next = False
            continue
        flag = x.split("=", 1)[0]
        if flag in _ENSEMBLE_OWN:
            skip = _ENSEMBLE_OWN[flag] if "=" not in x else 0
            continue
        if flag in _ENSEMBLE_PATHS:
            if "=" in x:
                out += [flag, where(x.split("=", 1)[1])]
            else:
                out.append(flag)
                path_next = True
            continue
        out.append(x)
    return out


def ensemble_main(a, argv):
    """--ensemble: plan (parse, gate, select or check the supplied records:
    every refusal before any SCF), then run_ensemble. Returns the exit code."""
    if a.atoms or not (a.smiles or a.file):
        raise SystemExit("--ensemble needs --smiles or --file")
    if a.record is not None:
        raise SystemExit("--record picks one record; --ensemble supplied uses every "
                         "record, and --ensemble K needs a one-record file")
    if a.force:
        raise SystemExit("--force does not apply to ensembles: an ensemble record has "
                         "no validity.input to carry a forced member")
    if a.geometry_origin is not None and a.ensemble != "supplied":
        raise SystemExit("--geometry-origin describes supplied coordinates; a "
                         "generated ensemble labels its own (etkdg_mmff94s)")
    # every member reads --sites; a missing file failed each one after it started
    # (v0.3.1), so it is refused here, before planning or any SCF
    if a.sites and not (Path.cwd() / a.sites).is_file():
        raise SystemExit(f"--sites {a.sites}: no such file (looked in {Path.cwd()}); "
                         "give the path to the sites JSON")
    try:
        k = a.ensemble if a.ensemble == "supplied" else int(a.ensemble)
    except ValueError:
        raise SystemExit(f"--ensemble {a.ensemble!r}: give a number of conformers, "
                         f"or 'supplied'") from None
    label = a.smiles or str(a.file)
    try:
        plan = plan_ensemble(smiles=a.smiles, path=a.file, ensemble=k, charge=a.charge,
                             spin=a.spin, basis=a.basis, weight=a.weight,
                             optimize=a.optimize, n_embed=a.n_embed or N_EMBED,
                             seed=a.seed)
    except EnsembleRefused as e:
        print_check(BLOCK, e.findings, label)
        return 1
    if a.geometry_origin is not None:
        for m in plan["members"]:
            m["geometry_origin"] = m.get("geometry_origin") or a.geometry_origin
    pr = plan["protocol"]
    print(f"ensemble of {label}: {pr['k_obtained']} member(s) "
          f"({pr['source']}{', ' + str(pr['k_requested']) + ' requested' if pr['source'] == 'generated' else ''}), "
          f"{plan['folded_count']} folded (heavy-atom contact >= {CONTACT_MIN_BONDS} bonds "
          f"apart, Bondi + {CONTACT_SLACK} A; measured, ensemble-spec 8.2)")
    if a.check:
        return 0
    rec = run_ensemble(plan, a.ensemble_dir, member_argv(argv, cwd=Path.cwd()), subject=a.subject)
    print(f"wrote {Path(a.ensemble_dir) / 'ensemble.json'}: {rec['k_obtained']} computed, "
          f"{len(rec['excluded'])} excluded; validity {rec['validity']}")
    if rec["k_obtained"] == 0:
        # the record is written (it says why each member failed), but an ensemble
        # with no member is not a result: v0.3.1 exited 0 here
        print("no member was computed: see run_log.jsonl and each exclusion's reason",
              file=sys.stderr)
        return 1
    return 0
