"""Strict, standard-library-only validation of mapped same-ligand records."""
import hashlib
import json
import math
import re
from statistics import median

from espmap.constants import CONTRACT_BY_RELEASE, MEASUREMENT_CONTRACTS

RULES = ("nearest_nucleus", "radius_scaled")
# Pure-stdlib mirror of canonical PySCF spellings in espmap.records._XC_NAMES.
_XC_ALIASES = {
    "b3lypg": "b3lyp",
    "m06-2x": "m062x",
    "cam-b3lyp": "camb3lyp",
}


def require(test, message):
    if not test:
        raise ValueError(message)


def unique(pairs):
    result = {}
    for k, v in pairs:
        require(k not in result, f"duplicate key {k}")
        result[k] = v
    return result


def number(value):
    require(type(value) in (int, float) and math.isfinite(value), "invalid number")
    return value


def read(raw):
    return json.loads(raw, object_pairs_hook=unique, parse_constant=number, parse_float=lambda s: number(float(s)))


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def stable(obj):
    return json.dumps(obj, sort_keys=True, allow_nan=False).encode()


def budget(samples):
    """Rows are conformers. Site values are paired across both partitions."""
    labels = sorted(samples[0])
    require(labels and all(sorted(s) == labels for s in samples), "site census")
    result, exclusions = {}, []
    for label in labels:
        rows = [s[label] for s in samples]
        for row in rows:
            for rule in RULES:
                if row[rule] is not None:
                    number(row[rule])
        missing = [(i, rule) for i, row in enumerate(rows) for rule in RULES if row[rule] is None]
        if missing:
            exclusions.append(dict(site=label, missing=missing))
            continue
        values = {rule: [number(row[rule]) for row in rows] for rule in RULES}
        ranges = {rule: max(v)-min(v) for rule, v in values.items()}
        effect = max(abs(a-b) for a, b in zip(*values.values()))
        result[label] = dict(conformer_range=ranges, max_partition_shift=effect,
                             range_exceeds_shift_both=min(ranges.values()) > effect)
    return dict(sites=result, excluded=exclusions, n_conformers=len(samples),
                median_range={rule: median(s["conformer_range"][rule] for s in result.values())
                              if result else None for rule in RULES},
                median_max_partition_shift=median(s["max_partition_shift"] for s in result.values())
                if result else None)


def validate_protocol(r, analysis):
    """Compare the overlapping settings of native records. Refuse unknown aliases."""
    settings = r["settings"]
    require(all(r["validity"][k] is True for k in ("input", "surface", "electronic", "sites")),
            "incomplete validity")
    for k in ("spacing_bohr", "margin_bohr", "iso"):
        require(number(settings[k]) > 0, "nonpositive grid or isovalue")
    solv = settings["solvent"]
    solv = None if solv is None or solv.lower() == "vacuum" else solv.lower()
    rf = settings["include_reaction_field"]
    require(type(rf) is bool and type(settings["density_fit"]) is bool and (solv or not rf),
            "solvent or density fitting")
    convention = ("polarised solute + PCM reaction field" if rf else
                  "polarised solute only (reaction field excluded)") if solv else None
    require(settings["solvent_esp"] == convention, "solvent ESP mismatch")
    require(isinstance(settings["xc"], str) and isinstance(settings["basis"], str), "invalid method or basis")
    xc_raw = settings["xc"].lower()
    xc = _XC_ALIASES.get(xc_raw, xc_raw)
    basis = re.sub(r"[-_ ]", "", settings["basis"].lower()).replace("(d,p)", "**").replace("(d)", "*")
    expected = dict(xc=xc, basis=basis, solvent=solv, solvent_esp=convention,
                    spacing_bohr=float(settings["spacing_bohr"]), margin_bohr=float(settings["margin_bohr"]),
                    density_fit=settings["density_fit"], geometry_method=analysis["geometry_method"],
                    surface_definition=dict(property="electron_density", isovalue_e_bohr3=float(settings["iso"])))
    require(basis and expected["xc"]
            and isinstance(analysis["geometry_method"], str) and analysis["geometry_method"].strip()
            and stable(expected) == stable(analysis),
            "settings disagree with analysis")
    require(type(settings["gpu"]) is bool and type(settings["optimize"]) is bool
            and type(settings["grids_level"]) is int and
            settings["grids_level"] >= 0 and number(settings["conv_tol"]) > 0, "solver settings")
    return {k: settings[k] for k in ("gpu", "grids_level", "conv_tol", "optimize")}


def atom_table(r, symbols):
    sites = r["sites"]
    identity = sites["identity"]
    require(sites["schema"] == "espmap.sites/1" and identity["chemical_match"] is True
            and identity["mapped_match"] is True and identity["chemical_smiles"] == r["input"]["computed_smiles"]
            and identity["mapped_smiles"] == r["input"]["approved_smiles"], "mapped identity")
    rows = unique((a["index"], a) for a in sites["atoms"])
    require(all(type(i) is int for i in rows) and set(rows) == set(range(len(symbols))), "atom census")
    maps = []
    for i, element in enumerate(symbols):
        atom = rows[i]
        tag = atom["atom_map"]
        require(atom["element"] == element and (tag is None if element == "H" else
                type(tag) is int and tag > 0), "atom identity")
        maps.append(tag)
    tags = [k for k in maps if k is not None]
    declared = [int(k) for k in re.findall(r":([0-9]+)\]", identity["mapped_smiles"])]
    require(tags and len(tags) == len(set(tags)) and sorted(tags) == sorted(declared), "map census")
    return rows, maps


def recombine(rows, site, rule):
    """Replay area and mean independently before classifying a buried site."""
    areas, moments = [], []
    for i in site["atoms"]:
        stats = rows[i][rule]
        require(isinstance(stats, dict), f"missing {rule} partition")
        area = number(stats["area_A2"])
        require(area >= 0, "negative atomic area")
        if area:
            areas.append(area)
            moments.append(area * number(stats["V_area_mean_kcal_mol"]))
        else:
            require(stats.get("V_area_mean_kcal_mol") is None, "buried atom with mean")
    total = math.fsum(areas)
    supplied = site[rule]
    if supplied is None:
        require(total == 0, "missing exposed site")
        return None
    require(number(supplied["area_A2"]) >= 0 and (supplied["area_A2"] > 0) == (total > 0)
            and math.isclose(supplied["area_A2"], total, rel_tol=1e-10, abs_tol=1e-10),
            "site area disagrees with atoms")
    if total == 0:
        require(supplied.get("V_area_mean_kcal_mol") is None, "buried site with mean")
        return None
    value = number(supplied["V_area_mean_kcal_mol"])
    require(math.isclose(value, math.fsum(moments)/total, rel_tol=1e-10, abs_tol=1e-10),
            "site mean disagrees with atoms")
    return value


def records(blobs, *, allow_default=False, allow_release=False):
    """Same mapped ligand only. Never infer homology between molecules by index."""
    frames, coordinates, seen = [], [], set()
    for raw in blobs:
        r = read(raw)
        require(r["schema"] == "espmap.record/1" and r["validity"]["sites"] is True,
                "invalid site record")
        g, inp = r["geometry"], r["input"]
        require(inp["structure_verified"] is True
                and isinstance(inp["approved_smiles"], str) and inp["approved_smiles"].strip()
                and isinstance(inp["computed_smiles"], str) and inp["computed_smiles"].strip(),
                "unverified structure")
        symbols, xyz = g["symbols"], g["xyz_angstrom"]
        require(len(symbols) == len(xyz) > 0 and all(len(pt) == 3 for pt in xyz), "coordinates")
        require(isinstance(g["bonds"], list), "invalid bond table")
        text = "\n".join(sym + " " + " ".join(f"{number(v):.8f}" for v in pt)
                         for sym, pt in zip(symbols, xyz))
        require(hashlib.sha1(text.encode()).hexdigest() == g["sha1"], "geometry digest")
        require(g["sha1"] not in seen, "duplicate geometry")
        seen.add(g["sha1"])
        coordinates.append(dict(sha256=digest(stable([symbols, xyz])), geometry_sha1=g["sha1"]))
        analysis = r["key_fields"]["analysis"]
        require(hashlib.sha1(stable(analysis)).hexdigest() == r["analysis_key"], "analysis digest")
        settings = validate_protocol(r, analysis)
        atom_rows, atom_maps = atom_table(r, symbols)
        for k in ("charge", "spin"):
            require(type(g[k]) is int and type(inp[k]) is int and g[k] == inp[k], "electronic state")
        protocol = dict(analysis=analysis, settings=settings, atom_maps=atom_maps, charge=g["charge"], spin=g["spin"],
                        approved=inp["approved_smiles"], computed=inp["computed_smiles"],
                        graph_sha256=digest(stable([symbols, g["bonds"]])),
                        build=r["provenance"]["code"], version=r["provenance"]["espmap_version"])
        build, version = protocol["build"], protocol["version"]
        require(isinstance(version, str) and version.strip() and version == version.strip(),
                "invalid version")
        # A non-editable wheel has no git commit. Keep its unknown code visible
        # and require exact version equality across records, even across variants.
        if build == "unknown" and allow_release:
            require(CONTRACT_BY_RELEASE.get(version) in MEASUREMENT_CONTRACTS
                    and r["provenance"].get("installed_distribution_version") == version
                    and "measurement_contract" not in r["provenance"], "unidentified build")
        else:
            require(isinstance(build, str) and build and build == build.strip()
                    and "dirty" not in build.lower() and build.lower() != "unknown", "unidentified build")
        frame, mapping = {}, {}
        for site in r["sites"]["reaction_sites"]:
            name, atoms = site["label"], site["atoms"]
            require((site["source"] == "caller:map" or (allow_default and site["source"] == "default:map")) and name.strip() and name not in mapping,
                    "expected unique mapped sites")
            require(atoms and len(set(atoms)) == len(atoms) and
                    all(type(i) is int and 0 <= i < len(symbols) for i in atoms), "atom membership")
            mapping[name] = sorted(atoms)
            frame[name] = {rule: recombine(atom_rows, site, rule) for rule in RULES}
        require(len(set(map(tuple, mapping.values()))) == len(mapping), "site alias")
        if frames:
            require(stable(protocol) == stable(reference), "ligand or protocol drift")
            require(mapping == roster, "site map drift")
        else:
            reference, roster = protocol, mapping
        frames.append(frame)
    require(frames, "no records")
    return dict(level="descriptive", protocol=reference, coordinates=coordinates,
                mapped_sites=roster, uncertainty=budget(frames))
