"""Offline ESPMap study replay. Reads existing data only, using the standard library."""
import argparse
import csv
import io
import itertools
import json
import math
import re
from pathlib import Path
from statistics import fmean

# The isolated -IBS entry point also runs without an editable install.
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"src"))
try:
    from espmap import replay as native
    from espmap.replay import RULES, budget, digest, number, read, records, require, stable, unique
finally:
    sys.path.pop(0)

KINDS = ("records", "partition", "basins")


def plan(kind, blobs):
    require(kind in KINDS, "unknown study")
    require(len(blobs) >= 2 if kind == "records" else len(blobs) == (2 if kind == "basins" else 1),
            "wrong input count")
    hashes = [digest(b) for b in blobs]
    require(len(set(hashes)) == len(hashes), "repeated input")
    return dict(schema="espmap.study/1", kind=kind, sha256=hashes)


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


def attrition(row, rows, missing):
    fields = {"n_mmff_failed", "n_cip_failed", "n_unique_allatom_0.25A"}
    if not fields.intersection(row):
        return dict(status="unresolved")
    require(fields <= row.keys(), "partial attrition")
    mmff, cip, unique_count = (int(row[k]) for k in ("n_mmff_failed", "n_cip_failed", "n_unique_allatom_0.25A"))
    excluded = unique_count-len(rows)
    outside = missing-mmff-cip
    require(min(mmff, cip, excluded, outside) >= 0 and outside >= excluded and
            (outside == 0) == (excluded == 0), "attrition mismatch")
    return dict(status="reconciled", mmff_failed=mmff, cip_failed=cip,
                outside_embeddings=outside, outside_basins=excluded)


def sensitivity(rows):
    # Conditional on the supplied, rounded energies. Never treat draw counts as populations.
    result = {}
    for cap in (1, 2, 3):
        selected = [r for r in rows if r["relative_kcal_mol"] <= cap]
        eq = [r for r in selected if r["state"] == "equatorial"]
        count = sum(r["embeddings"] for r in selected)
        result[str(cap)] = dict(basins=len(selected), embeddings=count,
                                equal_basin_fraction=len(eq)/len(selected),
                                embedding_fraction=sum(r["embeddings"] for r in eq)/count)
    return result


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
        angles = [number(float(r[k])) for k in ("state_angle_deg", "C4_C3_C2_C1p_deg") if k in r]
        if angles:
            require(len(set(angles)) == 1, "conflicting dihedrals")
            angle = angles[0]
            require(abs(angle) <= 180, "dihedral")
            if abs(angle) != 140:  # Rounded values at the threshold cannot decide the state.
                require(r["B_ring_state"] == ("axial" if abs(angle) < 140 else "equatorial"),
                        "ring state disagrees with angle")
            buckets[k][rank]["angle_deg"] = angle
    versions = {row["rdkit_version"] for row in groups.values()}
    require(len(versions) == 1 and re.fullmatch(r"[0-9]+(?:\.[0-9]+){2}", next(iter(versions))),
            "generator version drift")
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
        cuts = sensitivity(rows)
        if "eq_embedding_frac_within_3kcal" in row:
            require(round(cuts["3"]["embedding_fraction"], 3) == number(float(row["eq_embedding_frac_within_3kcal"])),
                    "embedding fraction mismatch")
        result.append(dict(ligand_id=ligand, seed=seed, generator_version=row["rdkit_version"],
                           attrition=attrition(row, rows, missing), cutoffs_kcal_mol=cuts,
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
                validator_sha256=digest(Path(native.__file__).read_bytes()),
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
