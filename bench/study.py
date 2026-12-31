"""Offline ESPMap study replay. Reads existing data only, using the standard library."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import math
import re
from pathlib import Path
from statistics import fmean, median

RULES = ("nearest_nucleus", "radius_scaled")
KINDS = ("records", "partition", "basins")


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


def plan(kind, blobs):
    require(kind in KINDS, "unknown study")
    require(len(blobs) >= 2 if kind == "records" else len(blobs) == (2 if kind == "basins" else 1),
            "wrong input count")
    hashes = [digest(b) for b in blobs]
    require(len(set(hashes)) == len(hashes), "repeated input")
    return dict(schema="espmap.study/1", kind=kind, sha256=hashes)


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


def records(blobs):
    """Same mapped ligand only. Never infer homology between molecules by index."""
    frames, coordinates, seen = [], [], set()
    for raw in blobs:
        r = read(raw)
        require(r["schema"] == "espmap.record/1" and r["validity"]["sites"] is True,
                "invalid site record")
        g, inp = r["geometry"], r["input"]
        require(inp["structure_verified"] is True and inp["approved_smiles"], "unverified structure")
        symbols, xyz = g["symbols"], g["xyz_angstrom"]
        require(len(symbols) == len(xyz) > 0 and all(len(pt) == 3 for pt in xyz), "coordinates")
        text = "\n".join(sym + " " + " ".join(f"{number(v):.8f}" for v in pt)
                         for sym, pt in zip(symbols, xyz))
        require(hashlib.sha1(text.encode()).hexdigest() == g["sha1"], "geometry digest")
        require(g["sha1"] not in seen, "duplicate geometry")
        seen.add(g["sha1"])
        coordinates.append(dict(sha256=digest(stable([symbols, xyz])), geometry_sha1=g["sha1"]))
        analysis = r["key_fields"]["analysis"]
        require(hashlib.sha1(stable(analysis)).hexdigest() == r["analysis_key"], "analysis digest")
        require(all(k in analysis for k in ("xc", "basis", "solvent", "spacing_bohr", "margin_bohr",
                                             "geometry_method", "surface_definition", "density_fit")),
                "incomplete protocol")
        for k in ("charge", "spin"):
            require(type(g[k]) is int and type(inp[k]) is int and g[k] == inp[k], "electronic state")
        protocol = dict(analysis=analysis, charge=g["charge"], spin=g["spin"],
                        approved=inp["approved_smiles"], computed=inp["computed_smiles"],
                        graph_sha256=digest(stable([symbols, g["bonds"]])),
                        build=r["provenance"]["code"], version=r["provenance"]["espmap_version"])
        require(protocol["build"] and "dirty" not in protocol["build"].lower()
                and protocol["build"].lower() != "unknown", "unidentified build")
        frame, mapping = {}, {}
        for site in r["sites"]["reaction_sites"]:
            name, atoms = site["label"], site["atoms"]
            require(site["source"] == "caller:map" and name.strip() and name not in mapping,
                    "expected unique mapped sites")
            require(atoms and len(set(atoms)) == len(atoms) and
                    all(type(i) is int and 0 <= i < len(symbols) for i in atoms), "atom membership")
            mapping[name] = sorted(atoms)
            frame[name] = {}
            for rule in RULES:
                stats = site[rule]
                if stats is None:
                    frame[name][rule] = None
                    continue
                area = number(stats["area_A2"])
                require(area >= 0, "negative site area")
                frame[name][rule] = number(stats["V_area_mean_kcal_mol"]) if area else None
        require(len(set(map(tuple, mapping.values()))) == len(mapping), "site alias")
        if frames:
            require(stable(protocol) == stable(reference), "ligand or protocol drift")
            require(mapping == roster, "site map drift")
        else:
            reference, roster = protocol, mapping
        frames.append(frame)
    return dict(level="descriptive", protocol=reference, coordinates=coordinates,
                mapped_sites=roster, uncertainty=budget(frames))


def sign_flip(values):
    """Exact paired randomization diagnostic under independent sign exchangeability."""
    require(1 <= len(values) <= 16, "unsupported block count")
    values = [number(x) for x in values]
    observed = abs(math.fsum(values))
    hits = sum(abs(math.fsum(s*x for s, x in zip(signs, values))) >= observed
               for signs in itertools.product((-1, 1), repeat=len(values)))
    return dict(blocks=len(values), assignments=2**len(values), tail_fraction=hits/2**len(values))


def partition(raw):
    rows = [read(line) for line in raw.splitlines() if line.strip()]
    unique((r["key"], r) for r in rows)
    c18, grid, unused = {}, {}, []
    for row in rows:
        if row["part"] == "c18":
            require(row["conf_id"] not in c18, "duplicate conformer")
            c18[row["conf_id"]] = row
        elif row["part"] == "grid":
            group = grid.setdefault(row["molecule"], {})
            require(row["spacing_bohr"] not in group, "duplicate grid")
            group[row["spacing_bohr"]] = row
        else:
            unused.append(row["key"])

    def frame(r):
        a, b = (r["sites"][rule] for rule in RULES)
        require(a and a.keys() == b.keys(), "partition coverage")
        return {s: {k: r["sites"][k][s].get("V_area_mean") for k in RULES} for s in a}

    def protocol(r):
        return {k: r[k] for k in ("molecule", "smiles", "charge", "basis", "xc", "solvent")} | {
            "density_fit": r.get("density_fit")}

    require(set(c18) == {4, 40, 57, 28, 34, 54, 53, 67, 82, 72}
            and set(grid) == {"enolate", "thiocyanate", "nitrite", "chlorobenzene"}, "benchmark census")
    group = list(c18.values())
    require(len({r["atoms"] for r in group}) == len(group), "repeated coordinates")
    require(all(protocol(r) == protocol(group[0]) and r["spacing_bohr"] == 0.26 for r in group),
            "conformer protocol")
    extended = [r for r in group if r["genus"] == 0]
    require(len(extended) == 8, "topology census")
    controls, shifts = {}, []
    for name, series in sorted(grid.items()):
        require(set(series) == {0.16, 0.2, 0.26}, "grid census")
        coarse = series[0.26]
        require(all(protocol(r) == protocol(coarse) and r["atoms"] == coarse["atoms"]
                    for r in series.values()), "unmatched control")
        base = frame(coarse)
        changes = {}
        for h in (0.2, 0.16):
            fine = frame(series[h])
            require(base.keys() == fine.keys(), "control sites")
            changes[str(h)] = {k: {s: number(fine[s][k])-number(base[s][k]) for s in sorted(base)}
                               for k in RULES}
        controls[name] = dict(protocol=protocol(coarse), fine_minus_coarse=changes)
        shifts.append(fmean(changes["0.16"][RULES[0]].values()))
    return dict(level="legacy_descriptive", omitted_rows=unused, conformer_ids=list(c18),
                geometry_sha256=[digest(r["atoms"].encode()) for r in group],
                unavailable=["verified build", "explicit spin", "native site mapping"],
                extended_ids=[r["conf_id"] for r in extended], protocol=protocol(group[0]),
                all_conformers=budget(list(map(frame, group))), extended=budget(list(map(frame, extended))),
                grid=controls, molecule_sign_flip=sign_flip(shifts),
                max_grid_shift=max(abs(x) for v in controls.values()
                                   for x in v["fine_minus_coarse"]["0.16"][RULES[0]].values()))


def table(raw):
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", strict=True)
    keys = reader.fieldnames
    require(keys and len(keys) == len(set(keys)) and all(keys), "TSV header")
    for row in reader:
        require(None not in row and None not in row.values(), "ragged TSV")
        yield row


def basins(summary, detail):
    """Join existing geometry summaries. A rank only identifies a basin within one seed."""
    def key(row):
        require(row["ligand_id"].strip() and row["seed"].isdecimal(), "invalid group")
        return row["ligand_id"], int(row["seed"])

    groups = unique((key(r), r) for r in table(summary))
    require(groups, "empty inventory")
    identities, result = {}, []
    buckets = {k: {} for k in groups}
    for r in table(detail):
        k, rank = key(r), int(r["basin_rank"])
        require(k in groups and rank not in buckets[k], "orphan or duplicate basin")
        energy = number(float(r["rel_energy_kcal_mol"]))
        count = int(r["embedding_count"])
        require(0 <= energy <= 3 and count > 0, "basin values")
        buckets[k][rank] = dict(rank=rank, relative_kcal_mol=energy, embeddings=count,
                                state=r["B_ring_state"], source_tier=r["evidence_tier"])
    for (ligand, seed), row in sorted(groups.items()):
        identity = dict(inchi_key=row["inchi_key"], microstate=row["microstate"],
                        formal_charge=int(row["formal_charge"]))
        require(re.fullmatch("[A-Z]{14}-[A-Z]{10}-[A-Z]", identity["inchi_key"])
                and identity["microstate"].strip(), "ligand identity")
        require(identities.setdefault(ligand, identity) == identity, "microstate drift")
        by_rank = buckets[ligand, seed]
        n = int(row["n_unique_within_3kcal"])
        require(n == len(by_rank) > 0 and set(by_rank) == set(range(1, n+1)), "basin census")
        rows = [by_rank[i] for i in sorted(by_rank)]
        require(rows[0]["relative_kcal_mol"] == 0 and
                all(x["relative_kcal_mol"] <= y["relative_kcal_mol"] for x, y in zip(rows, rows[1:])),
                "basin energy order")
        for state, field in (("equatorial", "n_eq_basins_3kcal"), ("axial", "n_ax_basins_3kcal")):
            require(sum(x["state"] == state for x in rows) == int(row[field]), "state counts")
        require(all(x["state"] in ("equatorial", "axial") for x in rows), "unknown state")
        total = int(row["n_embedded"])
        missing = total-sum(x["embeddings"] for x in rows)
        require(missing >= 0, "embedding count")
        result.append(dict(ligand_id=ligand, seed=seed, generator_version=row["rdkit_version"],
                           embedded=total, unrepresented=missing, basins=rows))
    return dict(level="inventory_only", ligands=identities, groups=result,
                n_basins=sum(map(len, buckets.values())), missing=["coordinates", "ESP measurements"])


def replay(manifest, blobs):
    kind = manifest["kind"]
    require(stable(plan(kind, blobs)) == stable(manifest), "manifest drift")
    if kind == "records":
        result = records(blobs)
    elif kind == "partition":
        result = partition(*blobs)
    else:
        result = basins(*blobs)
    return dict(schema="espmap.study-report/1", manifest=manifest,
                implementation_sha256=digest(Path(__file__).read_bytes()),
                manifest_sha256=digest(stable(manifest)), result=result,
                site_units=None if kind == "basins" else "kcal/mol",
                claims_allowed=False, limits=["no cross-ligand attribution", "no reactivity inference"])


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(dest="action", required=True)
    freeze = commands.add_parser("freeze")
    freeze.add_argument("kind", choices=KINDS)
    run = commands.add_parser("replay")
    run.add_argument("manifest", type=Path)
    for cmd in (freeze, run):
        cmd.add_argument("files", type=Path, nargs="+")
    args = cli.parse_args()
    blobs = [p.read_bytes() for p in args.files]
    try:
        output = (plan(args.kind, blobs) if args.action == "freeze" else
                  replay(read(args.manifest.read_bytes()), blobs))
        print(json.dumps(output, indent=2, sort_keys=True, allow_nan=False))
    except (ValueError, KeyError, TypeError, AttributeError, OverflowError, csv.Error) as exc:
        cli.error(f"refused study: {exc}")


if __name__ == "__main__":
    main()
