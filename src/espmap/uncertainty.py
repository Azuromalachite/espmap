"""Descriptive uncertainty components from saved, mapped records only."""
import argparse
from io import BytesIO
import json
from pathlib import Path
from zipfile import BadZipFile
import zlib

import numpy as np

from espmap.constants import BOHR, BONDI, __version__
from espmap.quadrature import estimate, integrate
from espmap.replay import RULES, digest, read, records, require, stable
from espmap.sites import partition_surface
from espmap.surface import mesh_topology

AXES = {"method": ("xc",), "basis": ("basis",), "grid": ("spacing_bohr",),
        "solvent": ("solvent", "solvent_esp"), "geometry_source": ("geometry_method",)}
SCHEMA = "espmap.uncertainty/1"


def _component(values=None, reason="no matched input"):
    if values is None:
        return dict(status="unmeasured", reason=reason)
    return dict(status="observed", values=values)


def _check(r):
    prov = r["provenance"]
    require(isinstance(prov["espmap_version"], str) and prov["espmap_version"].strip()
            and isinstance(prov["code"], str) and prov["code"].strip()
            and "measurement_contract" not in prov,
            "invalid build metadata")
    require(r["results"]["surface"]["problems"] == [] and r["results"]["electronic"]["problems"] == [],
            "invalid measurement")
    require(type(r["settings"]["optimize"]) is bool, "invalid optimization flag")
    for atom in r["sites"]["atoms"]:
        for rule in RULES:
            stats = atom[rule]
            if stats is None:
                raise ValueError(f"missing {rule} partition")
            require(isinstance(stats, dict), "invalid atomic support")
            area = stats["area_A2"]
            mean = stats.get("V_area_mean_kcal_mol")
            require(type(area) in (int, float) and area >= 0 and
                    (type(mean) in (int, float) if area else mean is None), "invalid atomic support")


def _sample(raw, site):
    r = read(raw)
    _check(r)
    evidence = records([raw], allow_default=True, allow_release=True)
    require(site in evidence["mapped_sites"], "unknown mapped site")
    row = next(x for x in r["sites"]["reaction_sites"] if x["label"] == site)
    values = {rule: (row[rule] or {}).get("V_area_mean_kcal_mol") for rule in RULES}
    return r, evidence, dict(sha256=digest(raw), analysis_key=r["analysis_key"],
                             geometry_sha1=r["geometry"]["sha1"], means=values,
                             source=row["source"])


def _variant(base, other, axis):
    require(axis in AXES, "unknown axis")
    (_, a, left), (_, b, right) = base, other
    require(a["mapped_sites"] == b["mapped_sites"] and left["source"] == right["source"],
            "site map drift")
    protocols, changed = [], []
    for record in (a, b):
        p = read(stable(record["protocol"]))
        changed.append({k: p["analysis"].pop(k) for k in AXES[axis]})
        p["settings"].pop("optimize")
        protocols.append(p)
    require(stable(protocols[0]) == stable(protocols[1]) and changed[0] != changed[1],
            "expected one changed protocol axis")
    same = a["coordinates"] == b["coordinates"]
    require(same == (axis != "geometry_source"), "coordinate mismatch for axis")
    delta = {k: None if None in (left["means"][k], right["means"][k])
             else right["means"][k]-left["means"][k] for k in RULES}
    return dict(input=right, settings=changed, delta=delta)


def _boundary(blob, base, site, depth):
    r, evidence, sample = base
    g = r["geometry"]
    ids = evidence["mapped_sites"][site]
    with np.load(BytesIO(blob), allow_pickle=False) as z:
        require(str(z["units"]) == "coords, verts: bohr; V, vlim: kcal/mol"
                and str(z["geometry_sha1"]) == g["sha1"] and str(z["analysis_key"]) == r["analysis_key"]
                and z["symbols"].tolist() == g["symbols"]
                and z["atom_maps"].tolist() == [i or 0 for i in evidence["protocol"]["atom_maps"]]
                and read(str(z["validity"])) == r["validity"] and read(str(z["surface_problems"])) == [],
                "mesh identity or validity")
        p, x, f, v = z["verts"]*BOHR, z["coords"]*BOHR, z["faces"], z["V"]
        require(p.shape == (r["results"]["n_verts"], 3) and v.shape == (len(p),)
                and x.shape == (len(g["symbols"]), 3) and np.allclose(x, g["xyz_angstrom"], atol=1e-8, rtol=0)
                and np.isfinite(p).all() and np.isfinite(v).all()
                and f.ndim == 2 and f.shape[1] == 3 and len(f) and f.dtype.kind in "iu"
                and f.min() >= 0 and f.max() < len(p) and mesh_topology(f)["closed"], "mesh geometry")
        require(v.min() == r["results"]["V_min_kcal_mol"] and v.max() == r["results"]["V_max_kcal_mol"],
                "mesh extrema")
        area = np.linalg.norm(np.cross(p[f[:, 1]]-p[f[:, 0]], p[f[:, 2]]-p[f[:, 0]]), axis=1)/2
        y = v[f].mean(axis=1)
        output = {}
        for rule in RULES:
            owner = partition_surface(p, f, x, g["symbols"], rule)
            require(owner is not None and np.array_equal(owner, z["tri_atom_"+rule]), "mesh ownership")
            areas = np.bincount(owner, area, minlength=len(x))
            moments = np.bincount(owner, area*y, minlength=len(x))
            for atom in r["sites"]["atoms"]:
                idx, stats = atom["index"], atom[rule]
                require(abs(areas[idx]-stats["area_A2"]) < 1e-8 and
                        abs(moments[idx]-areas[idx]*(stats["V_area_mean_kcal_mol"] or 0)) < 1e-7,
                        "mesh atom mismatch")
            inv = np.ones(len(x)) if rule == RULES[0] else np.array([BONDI[s]**-2 for s in g["symbols"]])
            acc, _ = integrate(p, f, v, x, inv, ids, depth)
            est = estimate(acc.sum(axis=0))
            old = sample["means"][rule]
            output[rule] = dict(est, shift=None if old is None or est["mean"] is None else est["mean"]-old)
    return dict(sha256=digest(blob), depth=depth, rules=output)


def report(blobs, site, variants=(), mesh=None, depth=1):
    """First record anchors all one-axis contrasts and optional NPZ integration."""
    require(isinstance(site, str) and site.strip(), "invalid site label")
    require(blobs and type(depth) is int and 0 <= depth <= 4, "missing inputs or invalid depth")
    panel = records(blobs, allow_default=True, allow_release=True)
    frames = [_sample(raw, site) for raw in blobs]
    base = frames[0]
    require(all(x[2]["source"] == base[2]["source"] for x in frames), "site source drift")
    values = [x[2]["means"] for x in frames]
    intact = all(None not in row.values() for row in values)
    components = {axis: _component() for axis in AXES}
    components["conformational"] = _component(reason="single geometry" if intact else "missing support")
    components["partition"] = _component(reason="missing support")
    if intact:
        if len(values) > 1:
            components["conformational"] = _component(panel["uncertainty"]["sites"][site]["conformer_range"])
        components["partition"] = _component([row[RULES[1]]-row[RULES[0]] for row in values])
    for axis, blob in variants:
        require(axis in AXES and "input" not in components[axis], "unknown or repeated axis")
        row = _variant(base, _sample(blob, site), axis)
        if None in row["delta"].values():
            entry = _component(reason="missing support")
        else:
            entry = _component(row["delta"])
        entry.update(input=row["input"], settings=row["settings"])
        components[axis] = entry
    components["boundary"] = _component(reason="no reference mesh")
    if mesh is not None:
        data = _boundary(mesh, base, site, depth)
        if any(x["shift"] is None or x["mean_error_bound"] is None for x in data["rules"].values()):
            components["boundary"] = dict(_component(reason="insufficient boundary support"), diagnostic=data)
        else:
            components["boundary"] = _component(data)
    return dict(schema=SCHEMA, kind="site", version=__version__, units="kcal/mol", claims_allowed=False,
                site=site, atoms=panel["mapped_sites"][site], protocol=panel["protocol"],
                inputs=[x[2] for x in frames], components=components,
                unmeasured=sorted(k for k, c in components.items() if c["status"] == "unmeasured"),
                decision="descriptive_only")


PINS = {
    "error_budget": "0e9f10f10033262885a13b3e4835ef348ff592ca5fcbcdc81324e2ee78aaae10",
    "anion_geometry": "245cd67b5c1eae336e3cc6a86dbcec8410d9fce5a169fdf2e0d482ad616ebc8d",
    "solvent_convention": "ee7f4d2b8d684a3509c358dbf8b3b78af2fb974779e4fce89538cbac37ca7419",
    "site_partition": "ceb44627109b5ed823b6febbd734eeba122cd5f1683338590dc4dc8e2c45a3f1",
}


def archive(directory):
    """Legacy controls. Never applied to a user's record."""
    data = {}
    for key, pin in PINS.items():
        raw = (directory/(key+".jsonl")).read_bytes()
        require(digest(raw) == pin, "archive digest mismatch: "+key)
        data[key] = [read(line) for line in raw.splitlines() if line.strip()]
    pairs = []

    def add(axis, molecule, observable, a, b, labels):
        pairs.append(dict(axis=axis, molecule=molecule, observable=observable,
                          settings=labels, values=[a, b], delta=b-a))

    table = {x["key"]: x for x in data["error_budget"]}
    reference = table["basis|def2-tzvp"]
    for key, row in table.items():
        if key == reference["key"] or row["axis"] == "stereo":
            continue
        axis = {"functional": "method", "geometry": "geometry_source"}.get(row["axis"], row["axis"])
        add(axis, "chlorobenzene", "sigma_hole", reference["sigma_hole"], row["sigma_hole"],
            [reference["key"], key])
    for row in data["solvent_convention"]:
        if row["solvent"]:
            gas = next(x for x in data["solvent_convention"] if x["basis"] == row["basis"] and not x["solvent"])
            add("solvent", row["molecule"], "sigma_hole", gas["solute_only"]["sigma_hole"],
                row["solute_only"]["sigma_hole"], [row["basis"]+" gas", row["basis"]+" "+row["solvent"]+" solute only"])
            add("solvent", row["molecule"], "sigma_hole", gas["solute_only"]["sigma_hole"],
                row["with_reaction_field"]["sigma_hole"],
                [row["basis"]+" gas", row["basis"]+" "+row["solvent"]+" with reaction field"])
    anions = {x["key"]: x for x in data["anion_geometry"]}
    for key, row in anions.items():
        if row.get("geometry") == "mmff":
            target = key.replace("|mmff|", "|dft|")
            other = anions[target]
            if row["homo_eV"] > 0 or other["homo_eV"] > 0:
                continue
            for label in ("V_min", "V_max"):
                add("geometry_source", row["species"], label, row[label], other[label], [key, target])
    grids = {x["key"]: x for x in data["site_partition"] if x["part"] == "grid"}
    for key, row in grids.items():
        if row["spacing_bohr"] == .26:
            continue
        start = "grid|"+row["molecule"]+"|0.26"
        for rule in RULES:
            for label, item in row["sites"][rule].items():
                a = grids[start]["sites"][rule][label].get("V_area_mean")
                b = item.get("V_area_mean")
                if None not in (a, b):
                    add("grid", row["molecule"], rule+"/"+label, a, b, [start, key])
    return dict(schema=SCHEMA, kind="archive", version=__version__, units="kcal/mol",
                claims_allowed=False, decision="legacy_only", sources=PINS, pairs=pairs)


def uncertainty_main(argv):
    parser = argparse.ArgumentParser(prog="espmap uncertainty", description=__doc__, allow_abbrev=False)
    parser.add_argument("records", nargs="*", type=Path, help="reference followed by matched conformers")
    parser.add_argument("--site", help="exact mapped reaction-site label")
    parser.add_argument("--variant", action="append", nargs=2, default=[], metavar=("AXIS", "JSON"),
                        help="one reference perturbation per axis: "+", ".join(AXES))
    parser.add_argument("--mesh", type=Path, help="reference NPZ")
    parser.add_argument("--depth", type=int, choices=range(5),
                        help="boundary mesh subdivision depth (0-4, default 1; requires --mesh)")
    parser.add_argument("--archive", type=Path, help="replay pinned repository bench directory only")
    parser.add_argument("--out", type=Path, help="new output file (default stdout)")
    args = parser.parse_args(argv)
    try:
        if args.archive:
            require(not (args.records or args.site is not None or args.variant or args.mesh or args.depth is not None),
                    "archive and site analyses are separate")
            result = archive(args.archive)
        else:
            require(args.records and args.site, "provide records and --site or use --archive")
            require(args.mesh or args.depth is None, "--depth needs --mesh")
            result = report([p.read_bytes() for p in args.records], args.site,
                            [(k, Path(p).read_bytes()) for k, p in args.variant],
                            args.mesh.read_bytes() if args.mesh else None, 1 if args.depth is None else args.depth)
        raw = json.dumps(result, sort_keys=True, allow_nan=False, indent=2)
        if args.out:
            with args.out.open("x", encoding="utf-8", newline="\n") as handle:
                handle.write(raw+"\n")
        else:
            print(raw)
    except (ValueError, KeyError, TypeError, IndexError, AttributeError, OSError, BadZipFile, EOFError,
            OverflowError, zlib.error) as exc:
        parser.error(str(exc))
    return 0
