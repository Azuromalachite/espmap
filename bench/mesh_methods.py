"""Post hoc diagnostics for existing triangle archives. No solver or new sampling."""
import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
from rdkit.Chem import GetPeriodicTable
from scipy.stats import spearmanr
from espmap.constants import BOHR, BONDI, HA2KCAL

if __package__:
    from . import mesh_path as path
else:
    import mesh_path as path

attr, boundary, study, require = path.attr, path.boundary, path.study, path.require
A, B = study.RULES
FIXTURES = ("benzene", "enolate", "nitrite", "thiocyanate",
            "Z3Z13-18OAc_extended", "Z3Z13-18OAc_folded")


def geometry(z):
    x, xyz, f, v = z["verts"]*BOHR, z["coords"]*BOHR, z["faces"], z["V"]
    symbols = z["symbols"].tolist()
    c, a, y, owners = attr.mesh.triangle_data(x, f, v, xyz, symbols)
    radii = np.array([BONDI[s] for s in symbols])
    # Independent replay of the manual's maximum-weight rule on face centers.
    for start in range(0, len(c), 2048):
        sl = slice(start, start+2048)
        scores = 1-np.linalg.norm(c[sl, None]-xyz, axis=2)/radii
        require(np.array_equal(scores.argmax(1), owners[B][sl]), "historical split mismatch")
    return x, xyz, f, v, c, a, y, owners, radii


def condition(a, y):
    out = path.support(a, y)
    if not out["area"]:
        return dict(out, inverse_area=None, max_delete=None, max_weight=None)
    w = a/out["area"]
    # Exact maximum effect of deleting one positive-area face.
    delete = None if w.max() >= 1 else float(np.max(w*abs(y-out["mean"])/(1-w)))
    return dict(out, inverse_area=1/out["area"], max_weight=float(w.max()), max_delete=delete)


def transfer(g):
    _, xyz, _, _, _, a, y, owners, _ = g
    rows = []
    for i in range(len(xyz)):
        row = dict(index=i)
        for r in (A, B):
            m = (owners[r] == i) & (a > 0)
            row[r] = condition(a[m], y[m])
        row["support"] = min(row[r]["effective_faces"] for r in (A, B))
        row["shift"] = abs(row[A]["mean"]-row[B]["mean"]) if row["support"] else None
        rows.append(row)
    return rows


def association(rows):
    pairs = [(x["support"], x["shift"]) for x in rows if x["shift"] is not None]
    rho = None
    if len(pairs) >= 3 and all(np.ptp(x) > 0 for x in zip(*pairs)):
        rho = float(spearmanr(*zip(*pairs)).statistic)
    return dict(total=len(rows), paired=len(pairs), spearman=rho)


def archive(directory):
    records = {}
    for name in FIXTURES:
        raw, blob = [(directory/(name+"."+ext)).read_bytes() for ext in ("json", "npz")]
        with np.load(BytesIO(blob), allow_pickle=False) as z:
            review = attr.mesh.inspect_mesh(study.read(raw), z)
            rows = transfer(geometry(z))
            records[name] = dict(inputs=[study.digest(raw), study.digest(blob)],
                                 analysis_key=review["analysis_key"], symbols=review["symbols"],
                                 atoms=rows, summary=association(rows))
    by_element = {}
    for record in records.values():
        for symbol, row in zip(record["symbols"], record["atoms"]):
            by_element.setdefault(symbol, []).append(row)
    return dict(records=records, pooled=association([x for r in records.values() for x in r["atoms"]]),
                by_element={s: association(rows) for s, rows in by_element.items()},
                leave_one_out={name: association([x for k, r in records.items() if k != name
                                                  for x in r["atoms"]]) for name in records})


def nuclear(z, ids):
    """Vertex samples in bohr. Keep all non-nuclear contributions in one residual."""
    xyz, points = z["coords"], z["verts"]
    charges = np.array([GetPeriodicTable().GetAtomicNumber(s) for s in z["symbols"].tolist()])
    require(np.all(charges > 0), "unknown element")
    cols = []
    remote = np.ones(len(xyz), bool)
    remote[ids] = False
    for start in range(0, len(points), 2048):
        d = np.linalg.norm(points[start:start+2048, None]-xyz, axis=2)
        require(np.all(d > 0), "vertex at nucleus")
        terms = HA2KCAL*charges/d
        cols.append(np.column_stack((terms[:, ids], terms[:, remote].sum(axis=1))))
    values = np.concatenate(cols)
    return np.column_stack((values, z["V"]-values.sum(axis=1)))


def connected(f, a, y, sign):
    """Extreme-connected faces above/below the whole-patch mean, by shared edge."""
    require(sign in (-1, 1), "invalid direction")
    cut = float(np.average(y, weights=a))
    start = int((sign*y).argmax())
    edges = {}
    for i in np.flatnonzero(sign*(y-cut) >= 0):
        u, v, w = f[i]
        for pair in ((u, v), (v, w), (w, u)):
            edges.setdefault(tuple(sorted(pair)), []).append(int(i))
    seen, todo = {start}, [start]
    while todo:
        u, v, w = f[todo.pop()]
        for pair in ((u, v), (v, w), (w, u)):
            for j in edges.pop(tuple(sorted(pair)), []):
                if j not in seen:
                    seen.add(j)
                    todo.append(j)
    use = sorted(seen)
    return dict(condition(a[use], y[use]), threshold=cut, peak=float(y[start]), seed=start)


def soft(d, distance):
    require(distance > 0, "coincident nuclei")
    mu = np.clip((d[:, 0]-d[:, 1])/distance, -1., 1.)
    for _ in range(3):
        mu = (3*mu-mu**3)/2
    return np.clip((1-mu)/2, 0., 1.)


def split(a, y, w):
    require(np.all((0 <= w) & (w <= 1)), "invalid weights")
    atoms = []
    for weights in (w*a, (1-w)*a):
        m = weights > 0
        atoms.append(condition(weights[m], y[m]))
    return dict(atoms=atoms, refined=condition(a, y))


def kitagawa(s, n):
    if any(not x["area"] for row in (s, n) for x in row["atoms"]):
        return None
    means, mix = [], 0.
    for x, y in zip(s["atoms"], n["atoms"]):
        p, q = x["area"]/s["refined"]["area"], y["area"]/n["refined"]["area"]
        means.append((p+q)*(x["mean"]-y["mean"])/2)
        mix += (p-q)*(x["mean"]+y["mean"])/2
    require(abs(sum(means)+mix-s["refined"]["mean"]+n["refined"]["mean"]) < 1e-8,
            "decomposition drift")
    return np.array([*means, mix])


def describe(z, g, ids, depth):
    x, xyz, f, v, c, a, y, owners, radii = g
    fields = nuclear(z, ids)[f].mean(axis=1)
    report = {}
    for rule in (A, B):
        m = np.isin(owners[rule], ids) & (a > 0)
        require(m.any(), "empty outer patch")
        d = np.linalg.norm(c[m, None]-xyz[ids], axis=2)
        w = soft(d, np.linalg.norm(xyz[ids[0]]-xyz[ids[1]]))
        hard = split(a[m], y[m], (owners[rule][m] == ids[0]).astype(float))
        fuzzy = split(a[m], y[m], w)
        sources = np.average(fields[m], axis=0, weights=a[m])
        require(abs(sources.sum()-hard["refined"]["mean"]) < 1e-8, "source drift")
        inverse = np.ones(len(xyz)) if rule == A else radii**-2
        acc, levels = boundary.integrate(x, f, v, xyz, inverse, ids, depth)
        adaptive = dict(atoms=[boundary.estimate(t) for t in acc],
                        refined=boundary.estimate(acc.sum(axis=0)), levels=levels)
        require(adaptive["refined"]["area"] > 0, "unresolved patch")
        report[rule] = dict(hard=hard, fuzzy=fuzzy, adaptive=adaptive,
                            sources=dict(zip(("O_nucleus", "H_nucleus", "other_nuclei",
                                              "residual"), sources.tolist())),
                            topology={k: connected(f[m], a[m], y[m], sign)
                                      for k, sign in (("high", 1), ("low", -1))})
    return report


def contrasts(rows):
    out = {}
    for mode in ("hard", "fuzzy", "adaptive"):
        frames = [row[mode] for row in rows]
        means = np.array([r["refined"]["mean"] for r in frames])
        orientation = 1 if means[0] >= means[1] else -1
        branches = orientation*attr.margin.BRANCHES
        weights = dict(attr.CONTRASTS, margin=branches[np.argmin(branches @ means)].tolist())
        pairs = [kitagawa(frames[0], r) for r in frames[1:]]
        reports = {}
        for key, w in weights.items():
            result = dict(combined=float(means @ w), weights=w, components=None)
            active = [(p, b) for p, b in zip(pairs, w[1:]) if b]
            if all(p is not None for p, _ in active):
                t = sum(-b*p for p, b in active)
                ref = attr.terms(frames, w)["components"]
                require(np.allclose(t, list(ref.values()), atol=1e-8, rtol=0), "Kitagawa mismatch")
                result.update(components=ref, cancellation=attr.margin.cancellation(t.tolist()))
            if mode == "hard":
                result["sources"] = {k: float(np.dot(w, [r["sources"][k] for r in rows]))
                                     for k in rows[0]["sources"]}
                result["topology"] = {k: float(np.dot(w, [r["topology"][k]["mean"] for r in rows]))
                                      for k in ("high", "low")}
            reports[key] = result
        out[mode] = reports
    # Adaptive is evaluated last above. Recompute the bound from its own means.
    means = [r["adaptive"]["refined"]["mean"] for r in rows]
    orientation = 1 if means[0] >= means[1] else -1
    errors = [r["adaptive"]["refined"]["mean_error_bound"] for r in rows]
    out["adaptive_bound"] = None if None in errors else attr.margin.certificate(means, errors, orientation)
    return out


def run(directory, pins, primary, control, depth):
    require(set(pins) == set(attr.margin.ROLES), "role census")
    records, panels, conventions = [], {}, []
    for role in attr.margin.ROLES:
        raw, blob = [(directory/(role+"."+ext)).read_bytes() for ext in ("json", "npz")]
        require([study.digest(raw), study.digest(blob)] == pins[role], "source pin mismatch")
        with np.load(BytesIO(blob), allow_pickle=False) as z:
            rec = study.read(raw)
            frame = attr.frames(rec, z, primary, control)
            records.append(frame)
            conventions.append(rec["key_fields"]["analysis"].get("solvent_esp"))
            g = geometry(z)
            for name, site in frame["sites"].items():
                ids = site["axes"]["bond"][:2]
                panels.setdefault(name, []).append(describe(z, g, ids, depth))
    baseline = attr.panel(records)
    sites = {}
    for name, rows in panels.items():
        ref = baseline["sites"][name]
        results = {r: contrasts([row[r] for row in rows]) for r in (A, B)}
        for rule in (A, B):
            for k, item in results[rule]["hard"].items():
                original = ref["rules"][rule]["contrasts"][k]
                require(abs(item["combined"]-original["value"]) < 1e-8, "baseline drift")
        sites[name] = dict(frame=ref["axes"]["bond"], rows=rows, results=results)
    return dict(roles=attr.margin.ROLES, sites=sites, inputs=pins, depth=depth,
                analysis_key=baseline["analysis_key"], solvent_esp=conventions)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("out", type=Path)
    cli.add_argument("--panel", type=Path)
    cli.add_argument("--pins", type=Path)
    cli.add_argument("--pin")
    cli.add_argument("--primary", type=int)
    cli.add_argument("--control", type=int)
    cli.add_argument("--depth", type=int, choices=range(5), default=2)
    args = cli.parse_args()
    other = (args.pins, args.pin, args.primary, args.control)
    root = args.panel or Path(__file__).resolve().parents[1]/"fixtures"/"records"
    require(not args.out.resolve().is_relative_to(root.resolve()), "output inside archive")
    if args.panel:
        require(all(v is not None for v in other), "incomplete panel")
        data = args.pins.read_bytes()
        require(study.digest(data) == args.pin, "manifest pin mismatch")
        result = run(root, study.read(data), args.primary, args.control, args.depth)
    else:
        require(all(v is None for v in other), "missing panel")
        result = archive(root)
    raw = study.stable(dict(result, schema="espmap.mesh-methods/1", claims_allowed=False))
    with args.out.open("xb") as handle:
        handle.write(raw)
    print(study.digest(raw))
