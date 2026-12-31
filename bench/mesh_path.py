"""Offline common ownership paths on frozen triangle patches."""
import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
from espmap.constants import BOHR, BONDI

if __package__:
    from . import mesh_attribution as attr, mesh_boundary as boundary
else:
    import mesh_attribution as attr
    import mesh_boundary as boundary

study, require = attr.study, attr.require
A, B = study.RULES
EPS = 1e-10


def support(a, v):
    area = float(a.sum())
    return dict(count=len(a), area=area, integral=float(a @ v),
                effective_faces=float(area**2/(a @ a)) if area else 0.,
                mean=float(a @ v/area) if area else None)


def limits(core, a, v):
    """Extreme means over all subsets of the optional faces, including empty."""
    if not core["area"]:
        return None
    order = v.argsort()
    ends = []
    for indices, extreme in ((order, min), (order[::-1], max)):
        x = a[indices]
        means = (core["integral"]+np.r_[0., (x*v[indices]).cumsum()]) / (
            core["area"]+np.r_[0., x.cumsum()])
        ends.append(float(extreme(means)))
    return ends


def patch(t, tie, a, v, ids):
    require(len(a) and np.all(a > 0) and np.isfinite([t, a, v]).all(), "invalid patch")
    order = np.lexsort((~tie, t))
    t, tie, a, v, ids = [x[order] for x in (t, tie, a, v, ids)]
    core = (t < 0) | ((t == 0) & tie)
    fixed_h = (t > 1) | ((t == 1) & ~tie)
    band = ~(core | fixed_h)
    info = {name: support(a[m], v[m]) for name, m in
            (("core", core), ("band", band), ("fixed_h", fixed_h),
             ("whole", np.ones_like(core)))}
    info["mean_limits"] = limits(info["core"], a[band], v[band])
    return dict(t=t, tie=tie, ids=ids, a=a, v=v, info=info)


def extract(data, symbols, ids, depth):
    """Subdivide within each original outer patch, retaining archive face IDs."""
    require(type(depth) is int and depth in (0, 1, 2), "invalid depth")
    h, *rest = ids
    require(rest and len(set(ids)) == len(ids) and symbols[h] in ("C", "O")
            and all(symbols[j] == "H" for j in rest), "expected C/H or O/H")
    xyz, points = data["coords"]*BOHR, data["verts"]*BOHR
    faces, values = data["faces"], data["V"]
    _, area, field, owners = attr.mesh.triangle_data(points, faces, values, xyz, symbols)
    r, rh = BONDI[symbols[h]], BONDI["H"]
    result = {}
    for rule in (A, B):
        mask = np.isin(owners[rule], ids) & (area > 0)
        tri = np.column_stack((points, values))[faces[mask]]
        for level in range(depth+1):
            if level:
                tri = boundary.children(tri)
            c = tri.mean(axis=1)
            d = np.linalg.norm(c[:, None, :3]-xyz[sorted(rest)], axis=2)
            j = d.argmin(axis=1)
            dh = d[np.arange(len(d)), j]
            dx = np.linalg.norm(c[:, :3]-xyz[h], axis=1)
            tie = h < np.asarray(sorted(rest))[j]
            require(np.all(dx+dh > 0), "coincident sites")
            # Sentinels also cover zero distances. Use direct endpoint comparisons.
            low = (dx < dh) | ((dx == dh) & tie)
            high = (dx/r < dh/rh) | ((dx/r == dh/rh) & tie)
            t = np.where(low, -1., 2.)
            band = high & ~low
            t[band] = np.clip(np.log(dx[band]/dh[band])/np.log(r/rh), 0., 1.)
            require(np.array_equal(low, (t < 0) | ((t == 0) & tie)) and
                    np.array_equal(high, (t < 1) | ((t == 1) & tie)), "ambiguous endpoint")
            n = 4**level
            labels = np.column_stack((np.tile(np.flatnonzero(mask), n),
                                      np.repeat(np.arange(n), mask.sum())))
            p = patch(t, tie, np.tile(area[mask]/n, n), c[:, 3], labels)
            whole = p["info"]["whole"]
            require(abs(whole["area"]-area[mask].sum()) < 1e-8 and
                    abs(whole["integral"]-area[mask] @ field[mask]) < 1e-8, "patch drift")
            result[rule, level] = p
    return result


def trace(p, grid):
    t, a, v = p["t"], p["a"], p["v"]
    # All ties won by the heavy atom sort first at a shared event.
    left, right = (t.searchsorted(grid, side=s) for s in ("left", "right"))
    wins = np.r_[0, p["tie"].cumsum()]
    k = left+wins[right]-wins[left]
    area = np.r_[0., a.cumsum()]
    integral = np.r_[0., (a*v).cumsum()]
    return k, area[k]/area[-1], integral[k]/np.where(k, area[k], 1.)


def enclosure(rows, weights):
    """Conservative interval for paired midpoint terms with arbitrary band labels."""
    lo = hi = 0.
    base, *others = [p["info"] for p in rows]
    for w, other in zip(weights[1:], others):
        if not w:
            continue
        if any(not p["fixed_h"]["area"] or not p["mean_limits"] for p in (base, other)):
            return dict(status="unavailable")
        a, b = [p["mean_limits"] for p in (base, other)]
        fractions = [sum(p[k]["area"]/p["whole"]["area"] for p in (base, other))/2
                     for k in ("core", "fixed_h")]
        corners = [-w*f*d for f in (fractions[0], 1-fractions[1])
                   for d in (a[0]-b[1], a[1]-b[0])]
        lo += min(corners)
        hi += max(corners)
    return attr.span([float(lo), float(hi)])


def scan(rows, rule):
    require(len(rows) in (2, 3) and rule in (A, B), "invalid panel")
    events = np.unique(np.clip(np.concatenate([[0., 1.]]+[p["t"] for p in rows]), 0, 1))
    mid = (events[:-1]+events[1:])/2
    require(np.all((events[:-1] < mid) & (mid < events[1:])), "unresolved event spacing")
    grid = np.sort(np.r_[events, mid])
    cuts, fractions, means = map(np.array, zip(*(trace(p, grid) for p in rows)))
    whole = np.array([p["info"]["whole"]["mean"] for p in rows])
    weights = dict(primary=[1., -1.])
    if len(rows) == 3:
        branches = (1 if whole[0] >= whole[1] else -1)*attr.margin.BRANCHES
        weights = dict(attr.CONTRASTS, margin=branches[np.argmin(branches @ whole)].tolist())
    native = 0 if rule == A else -1
    reports = {}
    for name, w in weights.items():
        active = [0]+[j for j in range(1, len(w)) if w[j]]
        result = dict(combined=float(whole @ w), weights=w, arbitrary_band=enclosure(rows, w))
        reports[name] = result
        if any(cuts[j, 0] == 0 or cuts[j, -1] == len(rows[j]["a"]) for j in active):
            result["path"] = dict(status="unavailable")
            continue
        term = sum(-w[j]*(fractions[0]+fractions[j])*(means[0]-means[j])/2
                   for j in active[1:])
        result["core_mean_contrast"] = float(means[:, 0] @ w)
        result["path"] = attr.span([float(term.min()), float(term.max())])
        result["endpoints"] = term[[0, -1]].tolist()
        result["extrema_lambda"] = grid[[term.argmin(), term.argmax()]].tolist()
        flips = np.flatnonzero((np.sign(term[native])*term < -EPS) & (abs(term[native]) > EPS))
        result["witness"] = None
        if len(flips):
            cost = abs(cuts[active]-cuts[active, native, None]).sum(axis=0)
            i = min(flips, key=lambda idx: (cost[idx], idx % 2 == 0))
            changes = {}
            for j in active:
                start, stop = sorted([cuts[j, native], cuts[j, i]])
                changes[str(j)] = rows[j]["ids"][start:stop].tolist()
            result["witness"] = dict(parameter=float(grid[i]), value=float(term[i]),
                                     count=int(cost[i]), changed_faces=changes)
    return dict(events=len(events), samples=len(grid), support=[p["info"] for p in rows],
                contrasts=reports)


def compare(panels, depth):
    levels = {}
    for rule in (A, B):
        levels[rule] = [scan([p[rule, i] for p in panels], rule) for i in range(depth+1)]
    signs = {}
    for key in levels[A][0]["contrasts"]:
        cases = [x["contrasts"][key] for r in levels.values() for x in r]
        signs[key] = {k: attr.span([c[k].get(edge) for c in cases for edge in ("low", "high")])
                      for k in ("path", "arbitrary_band")}
    return dict(levels=levels, across_rules_and_depths=signs)


def run(directory, pins, primary, control, depth=1):
    roles = attr.margin.ROLES
    require(set(pins) == set(roles), "role census")
    records, panels = [], {}
    for role in roles:
        raw, blob = [(directory/(role+"."+ext)).read_bytes() for ext in ("json", "npz")]
        require([study.digest(raw), study.digest(blob)] == pins[role], "source pin mismatch")
        with np.load(BytesIO(blob), allow_pickle=False) as arrays:
            record = attr.frames(study.read(raw), arrays, primary, control)
            records.append(record)
            for name, site in record["sites"].items():
                ids = site["axes"]["bond"][:2]
                panels.setdefault(name, []).append(extract(arrays, record["symbols"], ids, depth))
    baseline = attr.panel(records)
    sites = {}
    for name, frames in panels.items():
        ref = baseline["sites"][name]
        result = compare(frames, depth)
        for rule in (A, B):
            for level in result["levels"][rule]:
                require(level["contrasts"]["margin"]["weights"] ==
                        ref["rules"][rule]["contrasts"]["margin"]["weights"], "margin branch drift")
            for key, item in result["levels"][rule][0]["contrasts"].items():
                old = ref["rules"][rule]["contrasts"][key]
                require(abs(old["value"]-item["combined"]) < 1e-8, "contrast drift")
                for j, inner in enumerate((A, B)):
                    endpoint = old["common_internal"][inner]
                    if "endpoints" in item:
                        require(endpoint and abs(endpoint["components"]["oxygen"]-
                                                 item["endpoints"][j]) < 1e-8, "endpoint drift")
        sites[name] = dict(result, frame=ref["axes"]["bond"])
    return dict(schema="espmap.mesh-path/1", claims_allowed=False, roles=roles,
                inputs=pins, analysis_key=baseline["analysis_key"], sites=sites)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("directory", type=Path)
    cli.add_argument("pins", type=Path)
    cli.add_argument("pin")
    cli.add_argument("out", type=Path)
    cli.add_argument("--primary", type=int, required=True)
    cli.add_argument("--control", type=int, required=True)
    cli.add_argument("--depth", type=int, choices=(0, 1, 2), default=1)
    args = cli.parse_args()
    require(not args.out.resolve().is_relative_to(args.directory.resolve()), "output inside archive")
    data = args.pins.read_bytes()
    require(study.digest(data) == args.pin, "manifest pin mismatch")
    raw = study.stable(run(args.directory, study.read(data), args.primary, args.control, args.depth))
    with args.out.open("xb") as handle:
        handle.write(raw)
    print(study.digest(raw))
