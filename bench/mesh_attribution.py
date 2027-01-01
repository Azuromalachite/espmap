"""Post hoc local attribution on existing JSON/NPZ pairs. No electronic calculations."""
import argparse
from io import BytesIO
from itertools import product
from pathlib import Path

import numpy as np
from espmap.constants import BOHR, BONDI

if __package__:
    from . import mesh_margin as margin
else:
    import mesh_margin as margin

mesh = margin.mesh
study, require = mesh.study, mesh.require
RULES = study.RULES
NAMES = ("oxygen", "hydrogen", "area_mix")
CONTRASTS = dict(primary=[1., -1., 0.], recovery=[1., 0., -1.],
                 between=[.5, -1., .5], within=[-1., 0., 1.])


def repartition(centers, area, potential, coords, symbols, ids, mask):
    """Only reassign faces already inside the supplied fixed outer patch."""
    require(len(ids) >= 2 and len(set(ids)) == len(ids) and symbols[ids[0]] != "H"
            and all(symbols[i] == "H" for i in ids[1:]), "heavy atom followed by hydrogen(s)")
    # Resolve exact ties in the same global index order as the native rule.
    order = np.array(sorted(ids))
    d = np.linalg.norm(centers[mask, None]-coords[order], axis=2)
    radii = np.array([BONDI[symbols[i]] for i in order])
    a, v = area[mask], potential[mask]
    whole = mesh.summary(area, potential, mask)
    require(whole["area"] > 0, "empty patch")
    rows = {}
    for rule, distances in zip(RULES, (d, d/radii)):
        heavy = order[distances.argmin(axis=1)] == ids[0]
        atoms = [mesh.summary(a, v, use) for use in (heavy, ~heavy)]
        for k in ("area", "integral"):
            require(abs(sum(x[k] for x in atoms)-whole[k]) < 1e-8, "internal ownership drift")
        rows[rule] = dict(refined=whole, atoms=atoms)
    return rows


def frames(record, arrays, primary, control):
    review = mesh.inspect_mesh(record, arrays)
    symbols, bonds = review["symbols"], review["bonds"]
    oh = {x["frame"][0]: x for x in review["hydroxyls"]}
    require(type(primary) is int and primary != control and primary in oh
            and (control is None or (type(control) is int and control in oh)), "site selection")
    xyz = arrays["coords"]*BOHR
    centers, area, field, owners = mesh.triangle_data(
        arrays["verts"]*BOHR, arrays["faces"], arrays["V"], xyz, symbols)
    sites = {}
    for role, idx in (("primary", primary), ("control", control)):
        if idx is None:
            continue
        o, h, c = oh[idx]["frame"]
        # A local heavy-atom axis fixed by the input atom order, independent of H.
        neighbors = sorted(i+j-c for i, j, _ in bonds if c in (i, j)
                           and o not in (i, j) and symbols[i+j-c] != "H")
        require(neighbors, "missing scaffold anchor")
        axes = dict(bond=[o, h, c], scaffold=[o, c, neighbors[0]])
        site = dict(axes=axes, rules={})
        for rule in RULES:
            mask = np.isin(owners[rule], [o, h])
            rows = repartition(centers, area, field, xyz, symbols, [o, h], mask)
            for a, key in zip(rows[rule]["atoms"], ("oxygen", "hydrogen")):
                for k in ("area", "integral"):
                    require(abs(a[k]-oh[idx][key][rule][k]) < 1e-8, "native split drift")
            sectors = {k: mesh.direction(centers, area, field, mask, xyz, axis)
                       for k, axis in axes.items()}
            site["rules"][rule] = dict(internal=rows, sectors=sectors)
        sites[role] = site
    return dict(sites=sites, symbols=symbols, bonds=bonds, analysis_key=review["analysis_key"],
                geometry=record["geometry"]["sha1"])


def span(values):
    if not values or any(v is None for v in values):
        return dict(status="unavailable")
    lo, hi = min(values), max(values)
    status = "positive" if lo > 1e-10 else "negative" if hi < -1e-10 else "unresolved"
    return dict(low=lo, high=hi, status=status)


def terms(rows, weights):
    # A buried atom in a zero-weight comparator cannot invalidate this contrast.
    active = [row if w else rows[0] for row, w in zip(rows, weights)]
    result = margin.atom_terms(active, np.asarray(weights))
    if result is None:
        return None
    grouped = result["means_then_area_mix"]
    expected = sum(w*x["refined"]["mean"] for w, x in zip(weights, rows))
    require(abs(sum(grouped)-expected) < 1e-8, "attribution drift")
    return dict(components=dict(zip(NAMES, grouped)), cancellation=result["cancellation"])


def bounds(cases):
    return {key: span([None if x is None else x["components"][key] for x in cases]) for key in NAMES}


def angular(bins, means, weights):
    # Subtract one common site reference before apportioning the contrast.
    # This allows empty sectors without imputing an unobserved potential.
    ref = sum(means)/len(means)
    result = np.zeros(16)
    for sectors, w, mean in zip(bins, weights, means):
        area = sum(t["area"] for t in sectors)
        require(len(sectors) == 16 and area > 0 and
                abs(sum(t["integral"] for t in sectors)/area-mean) < 1e-8, "sector drift")
        result += w*np.array([t["integral"]-ref*t["area"] for t in sectors])/area
    require(abs(result.sum()-np.dot(weights, means)) < 1e-8, "angular contrast drift")
    return dict(contributions=result.tolist(), cancellation=margin.cancellation(result.tolist()),
                largest_absolute_bin=int(abs(result).argmax()))


def evaluate(site_rows):
    axes = site_rows[0]["axes"]
    require(all(x["axes"] == axes for x in site_rows), "axis drift")
    result = {}
    for rule in RULES:
        rows = [x["rules"][rule] for x in site_rows]
        means = [x["internal"][rule]["refined"]["mean"] for x in rows]
        sign = 1 if means[0] >= means[1] else -1
        gradients = sign*margin.BRANCHES
        weights = dict(CONTRASTS, margin=gradients[np.argmin(gradients @ means)].tolist())
        reports = {}
        for name, w in weights.items():
            cases = {}
            for keys in product(RULES, repeat=3):
                selected = [row["internal"][k] for row, k in zip(rows, keys)]
                cases[keys] = terms(selected, w)
            reports[name] = dict(
                value=float(np.dot(w, means)), weights=w, native=cases[(rule,)*3],
                common_internal={k: cases[(k,)*3] for k in RULES},
                common_range=bounds([cases[(k,)*3] for k in RULES]),
                independent_range=bounds(list(cases.values())),
                angular={k: angular([row["sectors"][k] for row in rows], means, w) for k in axes})
        result[rule] = dict(means=means, contrasts=reports,
                            patch_splits=[x["internal"] for x in rows])
    identified = {}
    for name in (*CONTRASTS, "margin"):
        comparisons = [result[r]["contrasts"][name] for r in RULES]
        identified[name] = dict(combined=span([x["value"] for x in comparisons]),
                                native=bounds([x["native"] for x in comparisons]),
                                all_assignments={})
        for label in NAMES:
            ranges = [x["independent_range"][label] for x in comparisons]
            identified[name]["all_assignments"][label] = span(
                [x.get(edge) for x in ranges for edge in ("low", "high")])
    return dict(axes=axes, rules=result, sign_checks=identified,
                common_primary_direction=identified["primary"]["combined"]["status"] in
                ("positive", "negative"))


def panel(records):
    require(len(records) == 3 and len({r["geometry"] for r in records}) == 3, "distinct geometries")
    first = records[0]
    require(all(r[k] == first[k] for r in records for k in ("analysis_key", "symbols", "bonds"))
            and all(r["sites"].keys() == first["sites"].keys() for r in records), "panel mismatch")
    sites = {k: evaluate([r["sites"][k] for r in records]) for k in first["sites"]}
    differences = {}
    if "control" in sites:
        for rule in RULES:
            a, b = [sites[k]["rules"][rule]["contrasts"] for k in ("primary", "control")]
            differences[rule] = {k: a[k]["value"]-b[k]["value"] for k in CONTRASTS}
    return dict(schema="espmap.mesh-attribution/1", claims_allowed=False,
                analysis_key=first["analysis_key"], sites=sites, primary_minus_control=differences)


def run(directory, pins, primary, control):
    require(set(pins) == set(margin.ROLES), "role census")
    records = []
    for role in margin.ROLES:
        raw, blob = [(directory/(role+"."+ext)).read_bytes() for ext in ("json", "npz")]
        require([study.digest(raw), study.digest(blob)] == pins[role], "source pin mismatch")
        with np.load(BytesIO(blob), allow_pickle=False) as arrays:
            records.append(frames(study.read(raw), arrays, primary, control))
    return dict(panel(records), inputs=pins)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("pins", type=Path)
    cli.add_argument("pin")
    cli.add_argument("out", type=Path)
    cli.add_argument("--primary", type=int, required=True)
    cli.add_argument("--control", type=int)
    args = cli.parse_args()
    data = args.pins.read_bytes()
    require(study.digest(data) == args.pin, "manifest pin mismatch")
    result = run(args.directory, study.read(data), args.primary, args.control)
    raw = study.stable(result)
    with args.out.open("xb") as handle:
        handle.write(raw)
    print(study.digest(raw))
