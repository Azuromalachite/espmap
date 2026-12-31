"""Diagnostic coordinate experiments. No prediction, SCF or replacement of archived weights."""
import argparse
import os
import platform
from statistics import fmean
from pathlib import Path

import numpy as np
from rdkit import Chem, rdBase
from rdkit.Chem import AllChem, rdDistGeom, rdForceFieldHelpers, rdMolAlign, rdMolTransforms

if __package__:
    from . import basin_coords as bc
else:
    import basin_coords as bc

study = bc.study
require = study.require


def sha(obj):
    return study.digest(study.stable(obj))


def build():
    modules = (rdBase, rdDistGeom, rdForceFieldHelpers, rdMolAlign, Chem.rdchem)
    binaries = {Path(module.__file__) for module in modules}
    root = Path(rdBase.__file__).resolve().parent
    for folder in (root.parent/"rdkit.libs", root/"lib", Path(os.sys.prefix)/"lib"):
        for prefix in ("DistGeom", "ForceField", "MolAlign", "RDGeometry", "GraphMol"):
            binaries.update(p for p in folder.glob("*RDKit"+prefix+"*") if p.is_file())
    return dict(rdkit=rdBase.rdkitVersion, build=rdBase.rdkitBuild, boost=rdBase.boostVersion,
                python=platform.python_version(), numpy=np.__version__, platform=platform.platform(),
                libc=platform.libc_ver(), threads={k: os.getenv(k) for k in
                    ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS")},
                binaries={p.name: study.digest(p.read_bytes()) for p in sorted(binaries)},
                sources={p.name: study.digest(p.read_bytes()) for p in
                         map(Path, (__file__, bc.__file__, study.__file__))})


def seal(kind, payload):
    return dict(schema="espmap."+kind+"/1", claims_allowed=False, payload=payload, sha256=sha(payload))


def unpack(record, kind):
    require(record == seal(kind, record["payload"]) and record["claims_allowed"] is False,
            "artifact schema or digest mismatch")
    return record["payload"]


def frame(m, ids):
    coords = [m.GetConformer(i).GetPositions().tolist() for i in ids]
    return dict(xyz_angstrom=coords, f64le_sha256=study.digest(np.asarray(coords, dtype="<f8").tobytes()))


def restore(m, coords):
    for xyz in coords:
        require(len(xyz) == m.GetNumAtoms(), "atom count")
        conf = Chem.Conformer(len(xyz))
        for i, point in enumerate(xyz):
            require(len(point) == 3, "coordinate dimension")
            conf.SetAtomPosition(i, [study.number(x) for x in point])
        m.AddConformer(conf, assignId=True)


def capture(spec, ligand, seed):
    draws, case = spec["draws"], spec["ligands"][ligand]
    require(type(seed) is int and 0 <= seed < 2**31 and type(draws) is int and 1 <= draws <= 100,
            "bounded deterministic draw request")
    m = bc.molecule(case)
    p = AllChem.ETKDGv3()
    p.randomSeed, p.numThreads = seed, 1
    options = rdDistGeom.EmbedParametersToJSON(p) if hasattr(rdDistGeom, "EmbedParametersToJSON") else None
    ids = list(AllChem.EmbedMultipleConfs(m, numConfs=draws, params=p))
    require(ids == list(range(draws)), "incomplete embedding")
    contract = dict(ligand=ligand, case=case, seed=seed, draws=draws,
                    symbols=[a.GetSymbol() for a in m.GetAtoms()],
                    bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()])
    return seal("draws", dict(contract=contract, environment=build(), options=options, raw=frame(m, ids)))


def minimize(raw):
    contract = raw["contract"]
    case = contract["case"]
    m = bc.molecule(case)
    require([a.GetSymbol() for a in m.GetAtoms()] == contract["symbols"] and
            [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
            == contract["bonds"], "atom order drift")
    require(type(contract["seed"]) is int and 0 <= contract["seed"] < 2**31, "seed drift")
    require(type(contract["draws"]) is int and 1 <= contract["draws"] <= 100, "draw count")
    ids = list(range(contract["draws"]))
    restore(m, raw["raw"]["xyz_angstrom"])
    require(m.GetNumConformers() == len(ids) and frame(m, ids) == raw["raw"], "raw coordinates drift")
    opt = bc.minimize(m, ids, case)
    # GetBestRMS aligns its probe in place. Snapshot before any comparisons.
    optimized = frame(m, ids)
    kept, assignment = bc.cluster(m, opt)
    baseline = kept[0][0]
    stages = dict(raw=raw["raw"], minimized=optimized, kcal_mol=[v for v, _ in opt],
                  clusters=[assignment[i] for i in ids],
                  retained=[dict(id=i, relative_kcal_mol=e-baseline, count=n)
                            for e, i, n in kept if e-baseline <= 3])
    return dict(input_sha256=sha(raw), stages=stages, hashes={k: sha(v) for k, v in stages.items()})


def row(a, b):
    inputs = [unpack(x, "draws") for x in (a, b)]
    require(sha(inputs[0]["contract"]) == sha(inputs[1]["contract"]), "incompatible draws")
    require(a["sha256"] != b["sha256"], "duplicate input")
    return seal("cross-row", dict(environment=build(), contract=inputs[0]["contract"],
                                  cells=[minimize(x) for x in inputs]))


def verify_cell(contract, stages):
    """Reconstruct cluster membership and retention independently of stage digests."""
    n = contract["draws"]
    require(type(n) is int and 1 <= n <= 100, "invalid draw count")
    for key in ("raw", "minimized"):
        m = bc.molecule(contract["case"])
        restore(m, stages[key]["xyz_angstrom"])
        require(m.GetNumConformers() == n and frame(m, range(n)) == stages[key], "frame drift")
    energies = list(map(study.number, stages["kcal_mol"]))
    require(len(energies) == n, "energy census")
    kept, assignment = bc.cluster(m, [(e, i) for i, e in enumerate(energies)])
    low = kept[0][0]
    expected = [dict(id=i, relative_kcal_mol=e-low, count=count)
                for e, i, count in kept if e-low <= 3]
    require(sha(stages["clusters"]) == sha([assignment[i] for i in range(n)]) and
            sha(stages["retained"]) == sha(expected), "cluster or retention drift")


def verify_report(report, spec_bytes, inventory):
    require(report["schema"] == "espmap.basin-coordinates/2" and report["claims_allowed"] is False
            and report["level"] == "regenerated" and study.digest(spec_bytes) == report["spec_sha256"]
            and report["inventory_sha256"] == sha(inventory)
            and inventory["result"]["level"] == "inventory_only", "coordinate provenance")
    plan = study.read(spec_bytes)
    original = inventory["result"]
    n = plan["draws"]
    require(type(n) is int and 1 <= n <= 100 and set(plan["ligands"]) == set(original["ligands"])
            and len(report["groups"]) == len(original["groups"]), "inventory census")
    failed = False
    seen = set()
    for g, ref in zip(report["groups"], original["groups"]):
        key = (ref["ligand_id"], ref["seed"])
        attr = ref["attrition"]
        require(key not in seen and type(key[1]) is int and 0 <= key[1] < 2**31
                and ref["generator_version"] == report["rdkit_version"]
                and attr["status"] == "reconciled" and attr["mmff_failed"] == attr["cip_failed"] == 0
                and ref["embedded"] == len(g["minima"]) == n, "inventory drift")
        seen.add(key)
        case = plan["ligands"][key[0]]
        m = bc.molecule(case, original["ligands"][key[0]])
        restore(m, [x["xyz_angstrom"] for x in g["minima"]])
        opt = [(study.number(x["kcal_mol"]), i) for i, x in enumerate(g["minima"])]
        rebuilt = bc.summarize(ref, case, m, opt)
        require(sha(g) == sha(rebuilt), "geometry drift or inconsistent group")
        failed |= bool(rebuilt["discrepancies"])
    require(report["status"] == ("quarantined" if failed else "summary_consistent"), "status drift")


def square(a, b, left, right):
    raw = [unpack(x, "draws") for x in (a, b)]
    rows = [unpack(x, "cross-row") for x in (left, right)]
    require(len({sha(x["environment"]["binaries"]) for x in raw}) == 2, "duplicate binaries")
    require(raw[0]["environment"]["sources"] == raw[1]["environment"]["sources"], "code drift")
    require(len({sha(x["contract"]) for x in raw+rows}) == 1, "incompatible contracts")
    for i, r in enumerate(rows):
        require(sha(r["environment"]) == sha(raw[i]["environment"]) and len(r["cells"]) == 2,
                "minimizer environment or shape")
        for x, cell in zip(raw, r["cells"]):
            stages = cell["stages"]
            require(set(stages) == {"raw", "minimized", "kcal_mol", "clusters", "retained"},
                    "stage census")
            require(cell["input_sha256"] == sha(x) and stages["raw"] == x["raw"] and
                    {k: sha(v) for k, v in stages.items()} == cell["hashes"], "stage drift")
            verify_cell(x["contract"], stages)

    def contrast(x, y):
        e, f = x["stages"]["kcal_mol"], y["stages"]["kcal_mol"]
        require(len(e) == len(f) == raw[0]["contract"]["draws"], "energy census")
        return dict(equal={k: x["hashes"][k] == y["hashes"][k] for k in x["hashes"]},
                    max_abs_energy_delta=max(abs(p-q) for p, q in zip(e, f)),
                    retained_counts=[len(c["stages"]["retained"]) for c in (x, y)])
    return seal("cross", dict(inputs=[x["sha256"] for x in (a, b, left, right)],
                              fixed_input=[contrast(x, y) for x, y in zip(*(r["cells"] for r in rows))],
                              fixed_minimizer=[contrast(*r["cells"]) for r in rows]))


def rotamers(m, cid):
    """Fixed-index X-C-O-H torsions for terminal OH groups, in degrees."""
    result = {}
    for atom in m.GetAtoms():
        if atom.GetAtomicNum() != 8 or atom.GetDegree() != 2:
            continue
        h = [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() == 1]
        c = [a for a in atom.GetNeighbors() if a.GetAtomicNum() == 6]
        if len(h) == len(c) == 1:
            adjacent = sorted(a.GetIdx() for a in c[0].GetNeighbors()
                              if a.GetAtomicNum() > 1 and a.GetIdx() != atom.GetIdx())
            if adjacent:
                indices = [adjacent[0], c[0].GetIdx(), atom.GetIdx(), h[0]]
                angle = rdMolTransforms.GetDihedralDeg(m.GetConformer(cid), *indices)
                result[str(atom.GetIdx())] = dict(indices=indices, degrees=study.number(angle))
    return result


def partition(m):
    """Require complete, unambiguous RMSD groups at the fixed cutoff."""
    groups, labels = [], []
    for i in range(m.GetNumConformers()):
        hits = []
        for j, members in enumerate(groups):
            matches = [rdMolAlign.GetBestAlignmentTransform(m, m, i, k, numThreads=1)[0] < .25
                       for k in members]
            require(all(matches) or not any(matches), "non-transitive RMSD linkage")
            if all(matches):
                hits.append(j)
        require(len(hits) <= 1, "ambiguous RMSD linkage")
        if not hits:
            groups.append([])
        label = hits[0] if hits else len(groups)-1
        groups[label].append(i)
        labels.append(label)
    return labels


def sensitivity(rows):
    """Drop a whole matched basin, never remove individual draws selectively."""
    def fractions(items):
        eq = [x for x in items if x["state"] == "equatorial"]
        n = sum(x["embeddings"] for x in items)
        return dict(equal_basin=len(eq)/len(items), draw_weighted=sum(x["embeddings"] for x in eq)/n)
    baseline = fractions(rows)
    drops = []
    for key in sorted({x["basin"] for x in rows}):
        keep = [x for x in rows if x["basin"] != key]
        if not keep:
            drops.append(dict(basin=key, delta=None, lost_mass=None))
            continue
        reduced = fractions(keep)
        drops.append(dict(basin=key, delta={k: reduced[k]-baseline[k] for k in baseline},
                          lost_mass=dict(equal_basin=1-len(keep)/len(rows),
                                         draw_weighted=1-sum(x["embeddings"] for x in keep) /
                                         sum(x["embeddings"] for x in rows))))
    return dict(equatorial=baseline, omissions=drops)


def occupancy(rows):
    seeds = sorted({x["seed"] for x in rows})
    require(len(seeds) >= 2, "need independent seed groups")
    result = []
    for key in sorted({x["basin"] for x in rows}):
        counts = [sum(x["embeddings"] for x in rows if x["seed"] == s and x["basin"] == key)
                  for s in seeds]
        hits = sum(n > 0 for n in counts)
        # Exact nonparametric seed bootstrap probability of missing this basin in all resampled seeds.
        result.append(dict(basin=key, retained_draws=counts, seeds_present=hits,
                           bootstrap_absence=((len(seeds)-hits)/len(seeds))**len(seeds)))
    holdouts = [dict(seed=s, missing=[r["basin"] for r in result
                                     if r["seeds_present"] == 1 and r["retained_draws"][i]])
                for i, s in enumerate(seeds)]
    return dict(seeds=seeds, coverage=result, leave_one_seed_out=holdouts)


def union(report, spec_bytes, ligand, inventory):
    verify_report(report, spec_bytes, inventory)
    decoded = study.read(spec_bytes)
    spec = decoded["ligands"][ligand]
    m = bc.molecule(spec)
    groups = sorted((g for g in report["groups"] if g["ligand_id"] == ligand), key=lambda g: g["seed"])
    require(len(groups) >= 2 and len({g["seed"] for g in groups}) == len(groups), "seed census")
    rows = []
    for g in groups:
        entries = g["conformers"]
        require(entries and len({x["source_id"] for x in entries}) == len(entries)
                and sum(x["embeddings"] for x in entries) <= decoded["draws"], "retained census")
        for rank, x in enumerate(entries, 1):
            geo = x["geometry"]
            require(sha(geo) == x["geometry_sha256"] and geo["symbols"] ==
                    [a.GetSymbol() for a in m.GetAtoms()], "geometry drift")
            require(x["regenerated_rank"] == rank and type(x["embeddings"]) is int and
                    x["embeddings"] > 0 and 0 <= study.number(x["relative_kcal_mol"]) <= 3, "row drift")
            cid = len(rows)
            restore(m, [geo["xyz_angstrom"]])
            angle = study.number(rdMolTransforms.GetDihedralDeg(m.GetConformer(cid), *spec["dihedral"]))
            require(x["state"] == ("equatorial" if abs(angle) >= 140 else "axial") and
                    abs(angle-x["angle_deg"]) < 1e-7 and x["stereo"] == bc.stereo(m, cid, spec),
                    "stereo or state drift")
            rows.append(dict(seed=g["seed"], rank=rank, source_id=x["source_id"], state=x["state"],
                             embeddings=x["embeddings"], geometry_sha256=x["geometry_sha256"],
                             hydroxyls=rotamers(m, cid)))
    labels, heavy = partition(m), partition(Chem.RemoveHs(m))
    for row, key, scaffold in zip(rows, labels, heavy):
        row.update(basin=key, heavy_basin=scaffold)
    require(len(set(zip(labels, heavy))) == len(set(labels)), "ambiguous heavy attribution")
    require(len({(x["seed"], x["basin"]) for x in rows}) == len(rows), "within-seed collision")
    return seal("basin-union", dict(input_sha256=sha(report), environment=build(), ligand=ligand,
                                    input_status=report["status"], members=rows, coverage=occupancy(rows),
                                    all_atom=len(set(labels)), heavy_atom=len(set(heavy)),
                                    stability=[dict(seed=g["seed"], **sensitivity(
                                        [x for x in rows if x["seed"] == g["seed"]])) for g in groups]))


def circular_delta(a, b):
    return (b-a+180) % 360-180


def paired_geometry(m, heavy, i, j):
    rms, _, pairs = rdMolAlign.GetBestAlignmentTransform(m, m, i, j, numThreads=1)
    mapping = dict(pairs)
    torsions = {}
    for key, ref in rotamers(m, i).items():
        atoms = [mapping[k] for k in ref["indices"]]
        other = study.number(rdMolTransforms.GetDihedralDeg(m.GetConformer(j), *atoms))
        torsions[key] = dict(indices=ref["indices"], mapped=atoms, degrees=ref["degrees"],
                             other_degrees=other, delta=circular_delta(ref["degrees"], other))
    scaffold = rdMolAlign.GetBestAlignmentTransform(heavy, heavy, i, j, numThreads=1)[0]
    return dict(all_atom=rms, heavy=scaffold, hydroxyls=torsions,
                same_scaffold=scaffold < .25, same_all_atom=rms < .25)


def scan(a, b):
    """Exchange one independently optimized draw at a time. Recluster every hybrid."""
    from functools import lru_cache

    local = row(a, b)
    contract = local["payload"]["contract"]
    n = contract["draws"]
    m = bc.molecule(contract["case"])
    energies = []
    cells = local["payload"]["cells"]
    for cell in cells:
        stages = cell["stages"]
        restore(m, stages["minimized"]["xyz_angstrom"])
        energies.extend(stages["kcal_mol"])
    heavy = Chem.RemoveHs(m)

    @lru_cache(maxsize=None)
    def rms(i, j):
        return rdMolAlign.GetBestAlignmentTransform(m, m, i, j, numThreads=1)[0]

    def retained(offset, swap=None, cutoff=.25):
        ids = [i + (n-offset if i == swap else offset) for i in range(n)]
        ids.sort(key=energies.__getitem__)
        representatives = {}
        for i in ids:
            if energies[i]-energies[ids[0]] > 3:
                break
            hit = next((j for j in representatives if rms(i, j) < cutoff), i)
            representatives[hit] = representatives.get(hit, 0)+1
        return representatives

    directions = []
    for offset, cell in zip((0, n), cells):
        base = retained(offset)
        require([(i % n, count) for i, count in base.items()] ==
                [(x["id"], x["count"]) for x in cell["stages"]["retained"]], "clustering mismatch")
        counts = [len(retained(offset, i)) for i in range(n)]
        impact = [i for i, v in enumerate(counts) if v != len(base)]
        # Bound CPU cost. Confirm the first hit per direction by actual raw substitution.
        confirmed = []
        for i in impact[:1]:
            xyz = list(cells[offset//n]["stages"]["raw"]["xyz_angstrom"])
            xyz[i] = cells[1-offset//n]["stages"]["raw"]["xyz_angstrom"][i]
            hybrid = bc.molecule(contract["case"])
            restore(hybrid, xyz)
            result = minimize(dict(contract=contract, raw=frame(hybrid, range(n))))["stages"]["retained"]
            require([(x["id"], x["count"]) for x in result] ==
                    [(j % n, count) for j, count in retained(offset, i).items()], "raw swap mismatch")
            confirmed.append(dict(draw=i, retained=result))
        matches = []
        incoming = retained(n-offset)
        for i, count in incoming.items():
            candidates = [dict(target=j % n, **paired_geometry(m, heavy, i, j)) for j in base]
            matches.append(dict(source=i % n, count=count, nearest_all=min(candidates, key=lambda x: x["all_atom"]),
                                nearest_heavy=min(candidates, key=lambda x: x["heavy"])))
        directions.append(dict(base_count=len(base), swapped_counts=counts, count_changing_draws=impact,
                               thresholds=[dict(angstrom=t, count=len(retained(offset, cutoff=t)))
                                           for t in (.20, .225, .25, .275, .30)],
                               incoming=matches, raw_confirmations=confirmed))
    return seal("draw-scan", dict(inputs=[a["sha256"], b["sha256"]], row_sha256=local["sha256"],
                                  environment=local["payload"]["environment"], directions=directions))


def scale_ranges(controls, masses):
    return {weight: {site: {rule: mass*span for rule, span in values.items()}
                     for site, values in controls["ranges_kcal_mol"].items()}
            for weight, mass in masses.items()}


def risk(record, plan, data):
    """Conditional omission bounds under archived within-site ranges."""
    controls = jackknife(plan, data)["payload"]
    if record["schema"] == "espmap.draw-scan/1":
        scan_data = unpack(record, "draw-scan")
        effects = []
        for index, direction in enumerate(scan_data["directions"]):
            incoming = direction["incoming"]
            require(incoming and all(type(x["count"]) is int and x["count"] > 0 for x in incoming),
                    "incoming census")
            total = sum(x["count"] for x in incoming)
            for x in incoming:
                if len(incoming) > 1 and x["nearest_all"]["all_atom"] >= .25:
                    masses = dict(equal_basin=1/len(incoming), draw_weighted=x["count"]/total)
                    effects.append(dict(direction=index, source=x["source"], lost_mass=masses,
                                        conditional_bounds_kcal_mol=scale_ranges(controls, masses)))
        return seal("unmatched-scenario", dict(scan_sha256=record["sha256"], effects=effects,
                    manifest_sha256=controls["manifest_sha256"],
                    assumption="Delete one unmatched source basin, keep other source weights proportional"))
    payload = unpack(record, "basin-union")
    require(payload["input_status"] in ("summary_consistent", "quarantined"), "invalid status")
    rows = payload["members"]
    expected = [dict(seed=s, **sensitivity([x for x in rows if x["seed"] == s]))
                for s in sorted({x["seed"] for x in rows})]
    require(sha(expected) == sha(payload["stability"]), "omission drift")
    effects = []
    for g in payload["stability"]:
        for drop in g["omissions"]:
            masses = drop["lost_mass"]
            bounds = None if masses is None else scale_ranges(controls, masses)
            effects.append(dict(seed=g["seed"], basin=drop["basin"], lost_mass=masses,
                                conditional_bounds_kcal_mol=bounds))
    return seal("omission-scenario", dict(union_sha256=record["sha256"], input_status=payload["input_status"],
                                          manifest_sha256=controls["manifest_sha256"], effects=effects,
                                          assumption="Site contrasts bounded by archived control ranges only"))


def jackknife(plan, data):
    """Omit one archived conformer at a time, without rerunning any chemistry."""
    require(plan["kind"] == "partition", "expected archived controls")
    result = study.replay(plan, [data])["result"]
    rows = [study.read(line) for line in data.splitlines() if line.strip()]
    group = [r for r in rows if r["part"] == "c18"]
    sites = result["all_conformers"]["sites"]
    shifts, ranges = {}, {}
    for label in sites:
        shifts[label], ranges[label] = {}, {}
        for rule in study.RULES:
            vals = [r["sites"][rule][label]["V_area_mean"] for r in group]
            ranges[label][rule] = max(vals)-min(vals)
            full = fmean(vals)
            shifts[label][rule] = {str(r["conf_id"]): fmean(vals[:i]+vals[i+1:])-full
                                   for i, r in enumerate(group)}
    return seal("site-omission", dict(manifest_sha256=sha(plan), sources=build()["sources"],
                                      equal_weight_delta_kcal_mol=shifts, ranges_kcal_mol=ranges,
                                      excluded=result["all_conformers"]["excluded"]))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    sub = cli.add_subparsers(dest="command", required=True)
    for cmd, names in (("capture", "spec ligand seed"), ("row", "a b"),
                       ("square", "a b left right"), ("scan", "a b"), ("risk", "record plan data"), ("jackknife", "plan data"), ("union", "report pin spec ligand inventory inventory_pin")):
        parser = sub.add_parser(cmd)
        for field in names.split():
            parser.add_argument(field)
        parser.add_argument("out", type=Path)
    args = cli.parse_args()

    def load(name):
        return study.read(Path(name).read_bytes())

    if args.command == "capture":
        output = capture(load(args.spec), args.ligand, int(args.seed))
    elif args.command == "union":
        raw = Path(args.report).read_bytes()
        require(study.digest(raw) == args.pin, "untrusted report")
        original = Path(args.inventory).read_bytes()
        require(study.digest(original) == args.inventory_pin, "untrusted inventory")
        output = union(study.read(raw), Path(args.spec).read_bytes(), args.ligand, study.read(original))
    elif args.command == "jackknife":
        output = jackknife(load(args.plan), Path(args.data).read_bytes())
    elif args.command == "risk":
        output = risk(load(args.record), load(args.plan), Path(args.data).read_bytes())
    elif args.command == "scan":
        output = scan(load(args.a), load(args.b))
    elif args.command == "row":
        output = row(load(args.a), load(args.b))
    else:
        output = square(load(args.a), load(args.b), load(args.left), load(args.right))
    data = study.stable(output)
    with args.out.open("xb") as handle:
        handle.write(data)
    print(study.digest(data))


if __name__ == "__main__":
    main()
