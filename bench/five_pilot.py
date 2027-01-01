"""Prepare or audit five frozen diagnostic frames. Never launch electronic calculations."""
import argparse
import sys
from unittest.mock import patch
from pathlib import Path

import numpy as np

if __package__:
    from . import basin_audit as audit
else:
    import basin_audit as audit

study, require = audit.study, audit.require
ROLES = ("singleton", "neighbor", "donor", "recovery", "reference")
KEY = "a3da0bd7b50960df6a87d64d3e51eb09188538d7"
FLAGS = ("--geometry-origin mmff94s --require-stereo --charge 0 --spin 0 "
         "--xc b3lypg --basis def2-svp --density-fit --solvent vacuum "
         "--iso 0.002 --spacing 0.26 --margin 5").split()


def pinned(path, digest):
    raw = path.read_bytes()
    require(study.digest(raw) == digest, "input pin mismatch")
    return study.read(raw)


def select(report, ligand, seed, draw):
    require(report["schema"] == "espmap.basin-coordinates/2" and report["claims_allowed"] is False
            and report["status"] in ("summary_consistent", "quarantined"), "source report")
    groups = [g for g in report["groups"] if g["ligand_id"] == ligand and g["seed"] == seed]
    require(len(groups) == 1 and audit.index(draw, len(groups[0]["minima"])), "draw census")
    g = groups[0]
    require(sum(r["source_id"] == draw for r in g["conformers"]) == 1, "unretained draw")
    return g["minima"][draw]


def prepare(plan, spec, reports, out):
    ligand = plan["ligand"]
    case = spec["ligands"][ligand]
    require(set(plan["roles"]) == set(ROLES), "five roles required")
    mol = audit.bc.molecule(case)
    symbols = [a.GetSymbol() for a in mol.GetAtoms()]
    files, energies = {}, []
    for role in ROLES:
        host, seed, draw = plan["roles"][role]
        report = reports[host]
        require(report["spec_sha256"] == plan["spec"] and
                report["inventory_sha256"] == plan["inventory"], "incompatible report")
        row = select(report, ligand, seed, draw)
        coords = row["xyz_angstrom"]
        audit.restore(mol, [coords])
        energies.append(study.number(row["kcal_mol"]))
        lines = [s+" "+" ".join(f"{v:.6f}" for v in xyz) for s, xyz in zip(symbols, coords)]
        files[role] = (str(len(lines))+"\nfrozen MMFF94s\n"+"\n".join(lines)+"\n").encode()
    require(len(set(files.values())) == 5, "duplicate solver frame")
    audit.verify_minima(mol, case, energies)
    host, seed, draw = plan["roles"]["reference"]
    require((energies[-1], seed, draw) == min(
        (r["kcal_mol"], g["seed"], i) for g in reports[host]["groups"] if g["ligand_id"] == ligand
        for i, r in enumerate(g["minima"])), "reference is not the sampled minimum")
    heavy = audit.Chem.RemoveHs(mol)
    near = audit.paired_geometry(mol, heavy, 0, 1)
    repeat = audit.paired_geometry(mol, heavy, 0, 3)
    oxygen = plan["oxygen"]
    atom = mol.GetAtomWithIdx(oxygen)
    h = [a.GetIdx() for a in atom.GetNeighbors() if a.GetAtomicNum() == 1]
    require(atom.GetSymbol() == "O" and len(h) == 1 and near["same_scaffold"]
            and not near["same_all_atom"] and abs(near["hydroxyls"][str(oxygen)]["delta"]) >= 150
            and repeat["same_all_atom"], "rotamer identity")
    manifest = dict(plan=plan, symbols=symbols, site=[oxygen, h[0]], near=near, repeat=repeat,
                    claims_allowed=False, analysis_key=KEY, flags=FLAGS,
                    xyz={k: study.digest(v) for k, v in files.items()})
    out.mkdir()
    for name, raw in files.items():
        (out/(name+".xyz")).write_bytes(raw)
    raw = study.stable(manifest)
    (out/"manifest.json").write_bytes(raw)
    return study.digest(raw)


def read_value(record, manifest, xyz):
    from espmap.compare import validate_record
    from espmap.records import record_key
    validate_record(record, "pilot")
    require(record["analysis_key"] == KEY == record_key(record["key_fields"]["analysis"]),
            "analysis key")
    require(all(record["validity"][k] is True for k in ("input", "electronic", "surface", "sites"))
            and record["input"]["structure_verified"] is True and
            record["results"]["surface"]["strict"] is True and
            record["results"]["surface"]["closed"] is True and
            not record["results"]["surface"]["problems"] and
            not record["results"]["electronic"]["problems"], "invalid result")
    geom, opts = record["geometry"], record["settings"]
    require(geom["symbols"] == manifest["symbols"] and geom["charge"] == geom["spin"] == 0
            and geom["optimised_from_sha1"] is None and opts["gpu"] is False
            and opts["optimize"] is False and opts["grids_level"] == 3 and opts["conv_tol"] == 1e-9,
            "geometry or settings drift")
    coords = np.array([line.split()[1:] for line in xyz.decode().splitlines()[2:]], dtype=float)
    actual = np.array(geom["xyz_angstrom"], dtype=float)
    require(actual.shape == coords.shape and np.max(abs(actual-coords)) < 1e-7, "coordinate drift")
    site = manifest["site"]
    matches = [x for x in record["sites"]["reaction_sites"] if x["atoms"] == site]
    require(len(matches) == 1 and matches[0]["source"] == "default:index", "site mismatch")
    result = {}
    for rule in study.RULES:
        stats = matches[0][rule]
        require(stats and study.number(stats["area_A2"]) > 0, "missing surface")
        result[rule] = study.number(stats["V_area_mean_kcal_mol"])
    return result


def preflight(path, xyz, case):
    """Go through the real CLI gates but replace the solver with a hard stop."""
    import pyscf
    require(sys.version_info[:2] == (3, 12) and pyscf.__version__ == "2.15.1"
            and audit.rdBase.rdkitVersion == "2026.09.3", "pilot environment drift")
    from espmap import cli
    from espmap.records import analysis_fields, record_key
    expected = analysis_fields("b3lypg", "def2-svp", "vacuum", .002, .26, 5, True, "mmff94s")
    require(record_key(expected) == KEY, "method drift")
    lines = xyz.decode().splitlines()[2:]
    mol = audit.bc.molecule(case)
    require([x.split()[0] for x in lines] == [a.GetSymbol() for a in mol.GetAtoms()], "atom order")
    audit.restore(mol, [[[float(v) for v in x.split()[1:]] for x in lines]])
    audit.bc.stereo(mol, 0, case)

    class ReachedSolver(Exception):
        pass

    with patch.object(sys, "argv", ["esp_map.py", "--file", str(path), *FLAGS]), \
            patch.object(cli._mod_electronic, "run_scf", side_effect=ReachedSolver) as solver:
        try:
            cli.main()
        except ReachedSolver:
            pass
        solver.assert_called_once()
        spec = solver.call_args.args[0]
        require([x.split() for x in spec.split(";")] == [x.split() for x in lines],
                "solver frame drift")
        require(solver.call_args.kwargs == dict(basis="def2-svp", xc="b3lypg", charge=0,
                                                spin=0, density_fit=True, gpu=False, solvent=None),
                "solver settings drift")


def summarize(values):
    require(set(values) == set(ROLES), "incomplete panel")
    return {r: {k: values["singleton"][r]-values[k][r] for k in ROLES[1:]} for r in study.RULES}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    for cmd, names in (("prepare", "plan pin spec linux windows out"), ("preflight", "out pin spec"),
                       ("check", "out pin role"), ("audit", "out pin")):
        p = sub.add_parser(cmd)
        for name in names.split():
            p.add_argument(name, type=str if name in ("pin", "role") else Path)
    args = parser.parse_args()
    if args.cmd == "prepare":
        plan = pinned(args.plan, args.pin)
        spec = pinned(args.spec, plan["spec"])
        reports = {k: pinned(getattr(args, k), plan["reports"][k]) for k in ("linux", "windows")}
        print(prepare(plan, spec, reports, args.out))
        return
    m = pinned(args.out/"manifest.json", args.pin)
    values, hashes, areas, energies = {}, {}, {}, {}
    roles = ROLES
    if args.cmd == "check":
        require(args.role in ROLES, "unknown role")
        roles = (args.role,)
    for role in roles:
        xyz = (args.out/(role+".xyz")).read_bytes()
        require(study.digest(xyz) == m["xyz"][role], "frame pin")
        if args.cmd == "preflight":
            plan = m["plan"]
            case = pinned(args.spec, plan["spec"])["ligands"][plan["ligand"]]
            preflight(args.out/(role+".xyz"), xyz, case)
            continue
        raw = (args.out/(role+".json")).read_bytes()
        record = study.read(raw)
        values[role] = read_value(record, m, xyz)
        energies[role] = study.number(record["results"]["e_tot_Ha"])
        site = next(x for x in record["sites"]["reaction_sites"] if x["atoms"] == m["site"])
        areas[role] = {r: site[r]["area_A2"] for r in study.RULES}
        hashes[role] = study.digest(raw)
    if args.cmd != "audit":
        print(args.cmd, "OK", *roles)
        return
    delta = summarize(values)
    a, b = (delta[r]["neighbor"] for r in study.RULES)
    exceeds = a*b > 0 and all(abs(x["neighbor"]) > abs(x["recovery"]) for x in delta.values())
    print(study.stable(dict(claims_allowed=False, manifest=args.pin, records=hashes,
                            areas_A2=areas, energies_Ha=energies, means_kcal_mol=values,
                            singleton_minus_role_kcal_mol=delta, consistent_and_larger=exceeds,
                            primary_nearest_minus_scaled_kcal_mol=a-b)).decode())


if __name__ == "__main__":
    main()
