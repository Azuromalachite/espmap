"""Opt-in, single-thread replay for a particular MMFF94s basin protocol. No SCF."""
import argparse
from pathlib import Path

from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdMolAlign, rdMolTransforms

if __package__:
    from . import study
else:
    import study

require = study.require


def stereo(mol, cid, spec):
    """Check the actual coordinates, clearing all inherited stereo tags first."""
    m = Chem.Mol(mol)
    Chem.RemoveStereochemistry(m)
    Chem.AssignStereochemistryFrom3D(m, confId=cid)
    center, ch2 = spec["center"], spec["methylene"]
    target = m.GetAtomWithIdx(center)
    require(target.HasProp("_CIPCode") and target.GetProp("_CIPCode") == spec["cip"], "wrong stereocentre")
    carbon = m.GetAtomWithIdx(ch2)
    hydrogens = [a.GetIdx() for a in carbon.GetNeighbors() if a.GetAtomicNum() == 1]
    require(carbon.GetAtomicNum() == 6 and carbon.GetDegree() == 4 and len(hydrogens) == 2,
            "expected explicit methylene")
    labels = {}
    for h in hydrogens:
        probe = Chem.Mol(m)
        Chem.RemoveStereochemistry(probe)
        probe.GetAtomWithIdx(h).SetIsotope(2)
        Chem.AssignStereochemistryFrom3D(probe, confId=cid)
        atom = probe.GetAtomWithIdx(ch2)
        require(atom.HasProp("_CIPCode"), "unresolved isotope probe")
        labels["pro"+atom.GetProp("_CIPCode")] = h
    require(set(labels) == {"proR", "proS"}, "ambiguous methylene")
    oxygen = [a for a in m.GetAtomWithIdx(spec["anchor"]).GetNeighbors() if a.GetAtomicNum() == 8]
    expected = spec["optional_oh"]
    require([a.GetIdx() for a in oxygen] == ([] if expected is None else [expected]),
            "optional oxygen mismatch")
    hs = [h.GetIdx() for a in oxygen for h in a.GetNeighbors() if h.GetAtomicNum() == 1]
    require(len(hs) == len(oxygen), "hydroxyl mismatch")
    return dict(labels, hydroxyl=[expected, hs[0]] if oxygen else None)


def molecule(spec, identity=None):
    base = Chem.MolFromSmiles(Chem.MolToSmiles(Chem.MolFromSmiles(spec["smiles"])))
    if identity is not None:
        require(Chem.MolToInchiKey(base) == identity["inchi_key"] and
                Chem.GetFormalCharge(base) == identity["formal_charge"], "structure mismatch")
    require(Chem.FindMolChiralCenters(base, includeUnassigned=True) == [(spec["center"], spec["cip"])],
            "expected one stereocentre")
    m = Chem.AddHs(base)
    indices = [spec["center"], spec["anchor"], spec["methylene"], *spec["dihedral"]]
    require(len(set(spec["dihedral"])) == len(spec["dihedral"]) == 4 and
            all(type(i) is int and 0 <= i < base.GetNumAtoms() for i in indices), "indices")
    require(all(base.GetBondBetweenAtoms(i, j) is not None for i, j in
                zip(spec["dihedral"], spec["dihedral"][1:])), "disconnected dihedral")
    return m


def minimize(m, ids, spec):
    props = AllChem.MMFFGetMoleculeProperties(m, mmffVariant="MMFF94s")
    require(props is not None, "missing MMFF parameters")
    opt = []
    for cid in ids:
        ff = AllChem.MMFFGetMoleculeForceField(m, props, confId=cid)
        require(ff.Minimize(maxIts=500) == 0, "minimization failed")
        Chem.AssignStereochemistryFrom3D(m, confId=cid)
        require(m.GetAtomWithIdx(spec["center"]).GetProp("_CIPCode") == spec["cip"], "CIP drift")
        opt.append((study.number(ff.CalcEnergy()), cid))
    return opt


def cluster(m, opt):
    kept, assignment = [], {}
    for energy, cid in sorted(opt):
        for cluster in kept:
            if rdMolAlign.GetBestRMS(m, m, prbId=cid, refId=cluster[1]) < 0.25:
                assignment[cid] = cluster[1]
                cluster[2] += 1
                break
        else:
            assignment[cid] = cid
            kept.append([energy, cid, 1])
    return kept, assignment


def generate(group, identity, spec, draws):
    require(all(type(spec[k]) is int for k in ("methylene", "center", "anchor")) and
            (spec["optional_oh"] is None or type(spec["optional_oh"]) is int), "site indices")
    require(group["generator_version"] == rdBase.rdkitVersion, "RDKit version mismatch")
    require(type(draws) is int and 1 <= draws <= 100, "draw count")
    require(group["attrition"]["status"] == "reconciled" and
            group["attrition"]["mmff_failed"] == group["attrition"]["cip_failed"] == 0,
            "requires complete zero-failure inventory")
    m = molecule(spec, identity)
    params = AllChem.ETKDGv3()
    params.randomSeed = group["seed"]
    params.numThreads = 1
    ids = AllChem.EmbedMultipleConfs(m, numConfs=draws, params=params)
    require(len(ids) == group["embedded"], "embedding drift")
    opt = minimize(m, ids, spec)
    return summarize(group, spec, m, opt)


def summarize(group, spec, m, opt):
    # Save every minimum before best-RMS alignment changes probe coordinates.
    minima = [dict(kcal_mol=e, xyz_angstrom=m.GetConformer(i).GetPositions().tolist())
              for e, i in opt]
    kept, _ = cluster(m, opt)
    low = [(e-kept[0][0], i, n) for e, i, n in kept if e-kept[0][0] <= 3.]
    differences, result = [], []
    if len(low) != len(group["basins"]):
        differences.append("retained census")
    attrition = group["attrition"]
    if len(kept) != len(group["basins"])+attrition["outside_basins"]:
        differences.append("total census")
    for rank, (de, cid, count) in enumerate(low, 1):
        conf = m.GetConformer(cid)
        angle = study.number(rdMolTransforms.GetDihedralDeg(conf, *spec["dihedral"]))
        state = "equatorial" if abs(angle) >= 140 else "axial"
        if rank <= len(group["basins"]):
            row = group["basins"][rank-1]
            for k, v in (("relative_kcal_mol", round(de, 3)), ("embeddings", count), ("state", state)):
                if v != row[k]:
                    differences.append(f"{rank}/{k}")
            if "angle_deg" in row and round(angle, 1) != row["angle_deg"]:
                differences.append(f"{rank}/angle")
        geometry = dict(symbols=[a.GetSymbol() for a in m.GetAtoms()],
                        xyz_angstrom=conf.GetPositions().tolist())
        result.append(dict(regenerated_rank=rank, geometry=geometry, source_id=cid,
                           relative_kcal_mol=de, embeddings=count, state=state,
                           geometry_sha256=study.digest(study.stable(geometry)),
                           stereo=stereo(m, cid, spec), angle_deg=angle))
    return dict(ligand_id=group["ligand_id"], seed=group["seed"], total_basins=len(kept),
                minima=minima,
                status="quarantined" if differences else "summary_consistent",
                discrepancies=differences, conformers=result)


def recover(plan, blobs, raw_spec):
    require(plan["kind"] == "basins", "expected basin manifest")
    report = study.replay(plan, blobs)
    inventory = report["result"]
    spec = study.read(raw_spec)
    require(set(spec["ligands"]) == set(inventory["ligands"]), "ligand census")
    groups = [generate(g, inventory["ligands"][g["ligand_id"]], spec["ligands"][g["ligand_id"]],
                       spec["draws"]) for g in inventory["groups"]]
    return dict(schema="espmap.basin-coordinates/2", level="regenerated", claims_allowed=False,
                status="quarantined" if any(g["discrepancies"] for g in groups) else "summary_consistent",
                rdkit_build=rdBase.rdkitBuild,
                inventory_sha256=study.digest(study.stable(report)), spec_sha256=study.digest(raw_spec),
                implementation_sha256=study.digest(Path(__file__).read_bytes()),
                rdkit_version=rdBase.rdkitVersion, groups=groups)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("plan", "summary", "detail", "spec", "out"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    data = recover(study.read(args.plan.read_bytes()), [args.summary.read_bytes(), args.detail.read_bytes()],
                   args.spec.read_bytes())
    payload = study.stable(data)
    with args.out.open("xb") as handle:
        handle.write(payload)
    print(study.digest(payload))
    if data["status"] == "quarantined":
        parser.exit(2, "quarantined replay, inspect group discrepancies before any use\n")
