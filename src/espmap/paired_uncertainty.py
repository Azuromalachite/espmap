"""Offline sensitivity of mapped sites on two saved geometries."""
import argparse
from collections import Counter
import json
from pathlib import Path
from zipfile import BadZipFile
import zlib

from espmap.compare import COMPARE_RULE, COMPARE_SCHEMA, _pair_entry, site_value
from espmap.replay import RULES, digest, read, records, require, stable
from espmap.uncertainty import AXES, archive, report

SCHEMA = "espmap.paired-uncertainty/1"
NN, RS = RULES
# Only these exact record -> mesh pairs qualify as measured controls.
CONTROLS = {
    "bf7c0f38b7f37e87c64b102a7cd218cc6699f50812ed3eb2f44d28788d4a74be":
        "b54c37582ce81c9b3c65a09bfae859ebd4572fc79b028bf4bbe0bd50317c7fa8",
    "8181d1e2b9fd98ec7f995107ae0aeae1d3550ca92170f8b635bb4a4da4f32db8":
        "25912d0f2ba15bbb655c05166686cbd956d1657621b70623c5bc56ff4264f1fc",
}


def _change(a, b, new_a, new_b, bound=0.0):
    before, after = b-a, new_b-new_a
    left, right = new_a-a, new_b-b
    if abs(after) <= bound and bound > 0:
        state = "indeterminate"
    elif before == 0 or after == 0:
        state = "tie"
    else:
        state = "reversed" if (before > 0) != (after > 0) else "retained"
    return dict(before=before, after=after, shift_A=left, shift_B=right,
                differential=after-before, direction=state, integration_bound=bound,
                cancelled=max(0., abs(left)+abs(right)-abs(right-left)))


def _support(record, ids):
    atoms = {a["index"]: a for a in record["sites"]["atoms"]}
    return {rule: [i for i in ids if atoms[i][rule]["area_A2"] > 0] for rule in RULES}


def _link(raw, site, ids, hashes, key_hash, gap, expected):
    """Validate only the selected projection of a compare/1 artifact."""
    cmp = read(raw)
    require(cmp["analysis_key"] == key_hash and cmp["schema"] == COMPARE_SCHEMA and cmp["rule"] == COMPARE_RULE and
            cmp["correspondence"]["by"] == "map", "comparison contract")
    for side, sha in zip("AB", hashes):
        item = cmp["inputs"][side]
        require(item["analysis_key"] == key_hash and item["kind"] == "single" and item["sha256"] == sha and
                type(item["n_members"]) is int and item["n_members"] == 1,
                "comparison input mismatch")
    pairs = [p for p in cmp["correspondence"]["pairs"] if p["name"] == site]
    rows = [p for p in cmp["sites"] if p["name"] == site]
    require(len(pairs) == len(rows) == 1 and all(
        isinstance(pairs[0]["atoms_"+s], list) and
        all(type(i) is int for i in pairs[0]["atoms_"+s]) and
        sorted(pairs[0]["atoms_"+s]) == sorted(ids) for s in "AB"), "comparison site mismatch")
    require(stable(rows[0]["partition"]) == stable(gap), "comparison partition mismatch")
    for rule in RULES:
        supplied = rows[0]["by_rule"][rule]
        for key in ("mean_A", "mean_B", "delta_mean", "U", "resolved", "sign_consistency"):
            require(stable(supplied[key]) == stable(expected[rule][key]), "comparison value mismatch")
    return digest(raw)


def paired(a, b, site, *, variants=(), meshes=(None, None), depth=1,
           synthetic=False, comparison=None, archive_dir=None):
    """A and B are raw record bytes. Variants are (axis, bytes_A, bytes_B)."""
    require(type(synthetic) is bool and len(meshes) == 2, "invalid pair options")
    blobs = (a, b)
    records(blobs, allow_default=True, allow_release=True)
    variants = list(variants)
    for axis, va, vb in variants:
        require(axis in AXES, "unknown axis")
        records([va, vb], allow_default=True, allow_release=True)
    sides = [report([raw], site, [(v[0], v[i+1]) for v in variants], meshes[i], depth)
             for i, raw in enumerate(blobs)]
    inputs = [s["inputs"][0] for s in sides]
    require(inputs[0]["source"] == inputs[1]["source"], "site source drift")
    hashes = [i["sha256"] for i in inputs]
    ids = sides[0]["atoms"]
    recs = [read(x) for x in blobs]
    support = [_support(r, ids) for r in recs]
    means = [{k: site_value(r, ids, k) for k in RULES} for r in recs]
    x, y = means
    complete = all(None not in m.values() for m in means)
    gap = abs((y[NN]-x[NN])-(y[RS]-x[RS])) if complete else None
    baseline = {k: _pair_entry([x], [y], k, COMPARE_RULE, gap, True) for k in RULES}
    link = _link(comparison, site, ids, hashes, inputs[0]["analysis_key"], gap, baseline) if comparison is not None else None
    evidence = "synthetic" if synthetic else (
        "measured" if all(h in CONTROLS for h in hashes) else "unverified")
    coverage = {"conformational": dict(status="unavailable", reason="one geometry per side")}
    changes = {}
    if complete:
        changes["partition"] = {NN: _change(x[NN], y[NN], x[RS], y[RS])}
        coverage["partition"] = dict(status=evidence)
    else:
        coverage["partition"] = dict(status="unavailable", reason="missing support")
    for axis in (*AXES, "boundary"):
        ca, cb = [s["components"][axis] for s in sides]
        if axis in AXES and "input" in ca:
            require(ca["settings"] == cb["settings"], "unequal perturbations")
        if not complete or any(c["status"] != "observed" for c in (ca, cb)):
            coverage[axis] = dict(status="unavailable", reason="missing baseline support" if not complete
                                  else ", ".join(dict.fromkeys(c["reason"] for c in (ca, cb) if "reason" in c)))
            continue
        status = "synthetic" if synthetic else "unverified"
        if axis == "boundary":
            if not synthetic and all(CONTROLS.get(h) == c["values"]["sha256"]
                                     for h, c in zip(hashes, (ca, cb))):
                status = "measured"
            ra, rb = [c["values"]["rules"] for c in (ca, cb)]
            changes[axis] = {k: _change(x[k], y[k], ra[k]["mean"], rb[k]["mean"],
                                        ra[k]["mean_error_bound"]+rb[k]["mean_error_bound"])
                             for k in RULES}
        else:
            changes[axis] = {k: _change(x[k], y[k], ca["input"]["means"][k],
                                        cb["input"]["means"][k]) for k in RULES}
        coverage[axis] = dict(status=status)
    interactions = {axis: rows[RS]["differential"]-rows[NN]["differential"]
                    for axis, rows in changes.items() if RS in rows}
    interaction_bounds = {axis: sum(row["integration_bound"] for row in changes[axis].values())
                          for axis in interactions}
    legacy = None
    if archive_dir is not None:
        audit = archive(archive_dir)
        legacy = dict(sources=audit["sources"], counts=dict(Counter(p["axis"] for p in audit["pairs"])),
                      transferable=False)
    result = dict(schema=SCHEMA, site=site, units="kcal/mol", contrast="B-A", claims_allowed=False,
                  decision="descriptive_only", rule_id=COMPARE_RULE["id"], comparison_sha256=link,
                  sides=sides, baseline=baseline, coverage=coverage, changes=changes,
                  partition_interactions=interactions, integration_bounds=interaction_bounds,
                  joint_budget=None, legacy=legacy,
                  attribution=dict(exposed_atoms=support, site_evaluable=complete,
                                   common_support=sorted(set(ids).intersection(
                                       *(s[k] for s in support for k in RULES))),
                                   atom_identified=False))
    stable(result)  # refuse non-finite derived fields
    return result


def table(data):
    lines = [f"{data['site']} | B-A (kcal/mol) | descriptive only, single geometry per side",
             "axis | evidence | rule | before | after | direction"]
    for axis, item in data["coverage"].items():
        if axis not in data["changes"]:
            lines.append(f"{axis} | unavailable | - | - | - | {item['reason']}")
        else:
            for rule, row in data["changes"][axis].items():
                label = "nearest -> scaled" if axis == "partition" else rule
                lines.append(f"{axis} | {item['status']} | {label} | {row['before']:+.6f} | "
                             f"{row['after']:+.6f} | {row['direction']}")
    for axis, effect in data["partition_interactions"].items():
        bound = data["integration_bounds"][axis]
        lines.append(f"partition x {axis} {effect:+.6f} (integration bound {bound:.6f})")
    return "\n".join(lines)


def partition_scan(a, b, *, synthetic=False):
    """Screen every mapped site. Reuse the single-site checks and retain missing rows."""
    roster = records([a, b], allow_default=True, allow_release=True)["mapped_sites"]
    require(roster, "no mapped sites")
    rows = []
    for site in roster:
        data = paired(a, b, site, synthetic=synthetic)
        change = data["changes"].get("partition", {}).get(NN)
        nearest = data["baseline"][NN]["delta_mean"]
        scaled = data["baseline"][RS]["delta_mean"]
        rows.append(dict(site=site, nearest=nearest, scaled=scaled,
                         evidence=data["coverage"]["partition"]["status"],
                         direction=change["direction"] if change else "unavailable",
                         min_abs_delta=min(abs(nearest), abs(scaled)) if change else None))
    rows.sort(key=lambda r: (r["min_abs_delta"] is None, r["min_abs_delta"], r["site"]))
    return dict(schema="espmap.partition-scan/1", inputs=[digest(a), digest(b)],
                units="kcal/mol", contrast="B-A", decision="descriptive_only", claims_allowed=False,
                counts=dict(Counter(r["direction"] for r in rows)), rows=rows)


def scan_table(scan):
    def fmt(value):
        return "-" if value is None else f"{value:+.6f}"

    lines = ["B-A (kcal/mol) | descriptive only, single geometry per side",
             "site | nearest | scaled | min absolute contrast | direction | evidence"]
    for row in scan["rows"]:
        lines.append(f"{row['site']} | {fmt(row['nearest'])} | {fmt(row['scaled'])} | "
                     f"{fmt(row['min_abs_delta'])} | {row['direction']} | {row['evidence']}")
    return "\n".join(lines)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("records", nargs=2, type=Path)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--site")
    mode.add_argument("--scan", action="store_true", help="screen partition sensitivity at all mapped sites")
    parser.add_argument("--variant", nargs=3, action="append", default=[], metavar=("AXIS", "A", "B"))
    parser.add_argument("--meshes", nargs=2, type=Path)
    parser.add_argument("--depth", type=int)
    parser.add_argument("--comparison", type=Path)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--synthetic", action="store_true")
    parser.add_argument("--json", action="store_true")
    args = parser.parse_args(argv)
    try:
        require(args.meshes or args.depth is None, "depth needs meshes")
        if args.scan:
            require(not (args.meshes or args.variant or args.archive or args.comparison),
                    "scan uses baseline records only")
            scan = partition_scan(*(p.read_bytes() for p in args.records), synthetic=args.synthetic)
            print(json.dumps(scan, allow_nan=False, sort_keys=True) if args.json else scan_table(scan))
            return
        result = paired(*(p.read_bytes() for p in args.records), args.site,
                        variants=[(k, Path(a).read_bytes(), Path(b).read_bytes())
                                  for k, a, b in args.variant],
                        meshes=[p.read_bytes() for p in args.meshes] if args.meshes else (None, None),
                        depth=1 if args.depth is None else args.depth, synthetic=args.synthetic, archive_dir=args.archive,
                        comparison=args.comparison.read_bytes() if args.comparison else None)
    except (ValueError, KeyError, TypeError, IndexError, OSError, OverflowError,
            BadZipFile, EOFError, zlib.error, AttributeError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, allow_nan=False, sort_keys=True) if args.json else table(result))


if __name__ == "__main__":
    main()
