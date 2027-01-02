"""CPU-only diagnostics for radius-scaled ownership on pinned meshes."""
from collections import defaultdict

import numpy as np

from bench.real_mesh import EXT, FOLD, PIN, RULES, digest, load_mesh, read, require, stable
from espmap.fractional import _clip, fractional
from espmap.quadrature import children, integrate

BUDGETS = (0.15, 0.5, 1.)
METHODS = ("curve", "shell", "area")


def candidates(t, x, w):
    """Conservative contenders for both the interpolated and direct scores."""
    p = t[:, :, :3]
    s = ((p[:, :, None]-x)**2).sum(3)*w
    owner = (((p.mean(1)[:, None]-x)**2).sum(2)*w).argmin(1)
    edge2 = ((p-np.roll(p, 1, axis=1))**2).sum(2)
    # At barycentric coordinates b the score overestimate is
    # w_i * sum_{j<k} b_j b_k |p_j-p_k|^2. E[b_j b_k] = 1/12.
    upper = (s[np.arange(len(t)), :, owner, None]-s).max(1)
    upper += edge2.max(1)[:, None]/3*np.maximum(w-w[owner, None], 0.)
    return s, owner, upper >= -1e-12, edge2.sum(1)/12


def contenders(t, x, w):
    return np.vstack([candidates(t[i:i+1024], x, w)[2] for i in range(0, len(t), 1024)])


def boundary(keep, ids):
    inside = np.isin(np.arange(keep.shape[1]), ids)
    possible = keep[:, inside].any(1)
    outside = keep[:, ~inside].any(1)
    return possible & ~outside, np.flatnonzero(possible & outside)


def predict(mesh, ids, keep):
    """Select before reading any reference values. Replay nested budgets offline."""
    _, p, f, x, v, r, t, area = mesh
    w = r**-2
    fixed, rows = boundary(keep, ids)
    base = np.array([area[fixed].sum(), area[fixed]@t[fixed, :, 3].mean(1)])
    if not len(rows):
        require(base[0] > 0, "empty site")
        return base[1]/base[0], [], 0
    faces = f[rows]
    raw = integrate(p, faces, v, x, w, ids, 0)[0].sum(0)
    base += raw[:, :2].sum(0)
    require(base[0] > 0, "empty preview")
    mean = base[1]/base[0]
    values = v[faces]-mean
    s, _, _, bias = candidates(t[rows], x, w)
    shifted = s-bias[:, None, None]*w
    # Approximate the signed change in the centered moment, combining
    # atoms before taking absolute values to suppress internal transfers.
    change = sum(_clip(shifted, values, i)[1] for i in ids)*area[rows]
    change -= raw[:, 1]-mean*raw[:, 0]
    scores = dict(curve=abs(change), shell=raw[:, 2]*abs(values).max(1), area=area[rows])
    eligible = np.flatnonzero(raw[:, 2] > 0)
    n = len(eligible)
    orders = {k: eligible[np.argsort(-score[eligible], kind="stable")] for k, score in scores.items()}
    results = []
    if n:
        # Shared cache for scoring only, never used by the ranking function.
        deep = integrate(p, faces[eligible], v, x, w, ids, 2)[0].sum(0)
        delta = np.zeros_like(raw)
        delta[eligible] = deep-raw[eligible]
        for fraction in BUDGETS:
            k = int(np.ceil(n*fraction))
            for method, order in orders.items():
                pick = order[:k]
                a, m, shell = (np.r_[base, raw[:, 2].sum()] + delta[pick, :3].sum(0))
                require(a > 0, "empty refined site")
                y = m/a
                remaining = raw[:, 2].copy()
                remaining[pick] += delta[pick, 2]
                bound = None if shell >= a else float(remaining@abs(v[faces]-y).max(1)/(a-shell))
                results.append(dict(method=method, fraction=fraction, faces=k, mean=y,
                                    bound=bound, selection=digest(rows[pick].astype("<i8").tobytes())))
    return mean, results, n


def panel(data):
    rows = []
    for name, pins in data["pins"].items():
        mesh = load_mesh(name, pins)
        keep = contenders(mesh[6], mesh[3], mesh[5]**-2)
        parts = fractional(mesh[1], mesh[2], mesh[3], mesh[4], mesh[5]**-2, list(range(len(mesh[3]))))
        for site in mesh[0]:
            y, predictions, n = predict(mesh, site["atoms"], keep)
            a, m = parts[site["atoms"]].sum(0)
            require(a > 0 and abs(y-m/a) < 1e-8, "preview mismatch")
            label = site["label"]
            refs = data["means"][name][RULES[1]][label]
            rows.append(dict(mesh=name, identity="C18" if name in (EXT, FOLD) else name,
                             site=label, preview=y, reference=refs[-1], drift=abs(refs[-1]-refs[-2]),
                             eligible=n, results=predictions))
    return rows


def circular_pair(face, x, w):
    """Integral of [1,V] owned by atom 0 for a two-contender circular cut."""
    p, values = face[:, :3], face[:, 3]
    u, v = p[1:]-p[0]
    normal = np.cross(u, v)
    area = np.linalg.norm(normal)/2
    require(area > 0 and len(w) == 2 and abs(w[0]-w[1]) > 1e-10, "need a circular pair")
    u = u/np.linalg.norm(u)
    axes = np.stack([u, np.cross(normal/(2*area), u)])
    # Complete the square, then intersect the sphere with the face plane.
    center = (w[0]*(x[0]-p[0])-w[1]*(x[1]-p[0]))/(w[0]-w[1])
    radius2 = np.prod(w)*np.sum((x[0]-x[1])**2)/(w[0]-w[1])**2
    radius2 -= (center@normal/(2*area))**2
    total = area*np.array([1., values.mean()])
    disk = np.zeros(3)
    if radius2 > 0:
        q = (p-p[0]-center)@axes.T
        coeff = np.linalg.solve(np.column_stack([np.ones(3), q]), values)
        for a, b in zip(q, np.roll(q, -1, axis=0)):
            d = b-a
            h = -(a@d)/(d@d)
            gap = (radius2-np.sum((a+h*d)**2))/(d@d)
            cuts = [0., 1.]
            if gap >= 0:
                cuts += [s for s in (h-np.sqrt(gap), h+np.sqrt(gap)) if 0 < s < 1]
            cuts.sort()
            for lo, hi in zip(cuts, cuts[1:]):
                if hi <= lo:
                    continue
                l, r = a+lo*d, a+hi*d
                cross = l[0]*r[1]-l[1]*r[0]
                if np.sum(((l+r)/2)**2) <= radius2:
                    disk += cross/2*np.r_[1., (l+r)/3]
                else:
                    # Signed sector area and first moments from polar integration.
                    angle = np.arctan2(cross, l@r)
                    dx, dy = r/np.linalg.norm(r)-l/np.linalg.norm(l)
                    disk += np.r_[radius2*angle/2, radius2**1.5/3*np.array([dy, -dx])]
        disk = np.array([disk[0], disk@coeff])
    else:
        disk = np.zeros(2)
    require(-1e-9 <= disk[0] <= area+1e-9, "disk area outside triangle")
    return disk if w[0] > w[1] else total-disk


def audit(mesh, ids, depth=8, scaled=True):
    """Matched samples for attribution. Direct squared distances are recomputed."""
    require(type(depth) is int and 0 <= depth <= 8, "sampling depth")
    _, _, _, x, _, r, t, area = mesh
    w = r**-2 if scaled else np.ones_like(r)
    inside = np.isin(np.arange(len(w)), ids)
    fixed, rows = boundary(contenders(t, x, w), ids)
    s, owners, keep, _ = candidates(t[rows], x, w)
    b = np.eye(3)[None]
    for _ in range(depth):
        b = children(b)
    b = b.mean(1)
    totals = np.tile([area[fixed].sum(), area[fixed]@t[fixed, :, 3].mean(1)], (3, 1))
    transfers = defaultdict(lambda: np.zeros(2))
    errors = []
    circle = []
    for face, scores, owner, mask in zip(rows, s, owners, keep):
        atoms = np.flatnonzero(mask)
        points = b@t[face]
        val = points[:, 3]
        unit = area[face]/len(b)
        direct = (((points[:, None, :3]-x[atoms])**2).sum(2)*w[atoms]).argmin(1)
        truth = atoms[direct]
        affine = atoms[(b@scores[:, atoms]).argmin(1)]
        def parts(take):
            return unit*np.array([take.sum(), val[take].sum()])
        mass = np.array([parts(inside[a]) for a in (np.full_like(truth, owner), affine, truth)])
        totals += mass
        errors.append(mass[:2]-mass[2])
        flip = inside[affine] != inside[truth]
        if flip.any():
            keys = truth[flip]*len(w)+affine[flip]
            for key in np.unique(keys):
                i, j = divmod(int(key), len(w))
                transfers[i, j] += (1 if inside[j] else -1)*parts(flip & (truth == i) & (affine == j))
        if len(atoms) == 2 and abs(w[atoms[0]]-w[atoms[1]]) > 1e-10:
            pair = atoms[np.argsort(~inside[atoms])]
            exact = circular_pair(t[face], x[pair], w[pair])
            circle.append(np.abs(exact-mass[2]))
    require(len(errors) and np.all(totals[:, 0] > 0), "missing boundary or support")
    means = totals[:, 1]/totals[:, 0]
    residual = np.array(errors)@np.array([-means[2], 1.])/totals[:2, 0]
    require(np.allclose(residual.sum(0), means[:2]-means[2], atol=1e-10), "face closure")
    pairs = [dict(direct=i, preview=j, area=da, moment=dm,
                  contribution=(dm-means[2]*da)/totals[1, 0])
             for (i, j), (da, dm) in sorted(transfers.items())]
    require(abs(sum(p["contribution"] for p in pairs)-(means[1]-means[2])) < 1e-10, "pair closure")
    l1 = abs(residual).sum(0)
    return dict(depth=depth, means=means.tolist(), pairs=pairs, local_absolute=l1.tolist(),
                cancellation=[None if z == 0 else 1-abs(e)/z for z, e in zip(l1, residual.sum(0))],
                circular_faces=len(circle), max_abs_area_moment=np.max(circle, axis=0).tolist() if circle else None)


def evaluate(rows, budget):
    groups = sorted({r["identity"] for r in rows})
    require(len(groups) >= 2, "need separate identities")
    errors = defaultdict(list)
    losses_by_method = {m: [] for m in METHODS}
    counts = []
    for row in rows:
        values = {z["method"]: z for z in row["results"] if z["fraction"] == budget}
        if row["eligible"]:
            require(set(values) == set(METHODS) and
                    all(z["faces"] == int(np.ceil(budget*row["eligible"])) for z in values.values()),
                    "unmatched budgets")
        counts.append(values["curve"]["faces"] if values else 0)
        baseline = abs(row["preview"]-row["reference"])
        errors["preview"].append(baseline)
        for method in METHODS:
            err = abs(values[method]["mean"]-row["reference"]) if values else baseline
            errors[method].append(err)
            if err > baseline+1e-12:
                losses_by_method[method].append(dict(mesh=row["mesh"], site=row["site"],
                                                     increase=err-baseline,
                                                     above_drift=bool(err-baseline > 2*row["drift"])))
    labels = np.array([r["identity"] for r in rows])
    mse = {m: {g: np.mean(np.square(e)[labels == g]) for g in groups} for m, e in errors.items()}
    folds = {}
    for g in groups:
        train = {m: np.mean([mse[m][h] for h in groups if h != g]) for m in METHODS}
        winner = min(train, key=train.get)
        base_rmse = np.sqrt(mse["preview"][g])
        test_rmse = {m: np.sqrt(v[g]) for m, v in mse.items()}
        folds[g] = dict(chosen=winner, test_rmse=test_rmse,
                        relative_rmse={m: (None if base_rmse == 0 else test_rmse[m]/base_rmse)
                                       for m in test_rmse})
    return dict(budget=budget, faces=sum(counts),
                budget_model=dict(metric="simulated_parent_faces_with_overlap",
                                  ranking_overhead_excluded=True),
                losses=losses_by_method["curve"], losses_by_method=losses_by_method, held_out=folds,
                pooled={m: np.sqrt(np.mean(np.square(e))) for m, e in errors.items()},
                balanced={m: np.sqrt(np.mean(list(v.values()))) for m, v in mse.items()},
                held_out_balanced=np.sqrt(np.mean([mse[f["chosen"]][g] for g, f in folds.items()])))


def run():
    raw = PIN.read_bytes()
    data = read(raw)
    rows = panel(data)
    require(len(rows) == 57 and len({r["identity"] for r in rows}) == 5, "panel changed")
    reports = [evaluate(rows, b) for b in BUDGETS]
    for row in rows:
        full = [r["mean"] for r in row["results"] if r["fraction"] == 1.]
        if row["eligible"]:
            require(np.ptp(full) < 1e-12, "full budget mismatch")
    require(not reports[-1]["losses"], "full refinement regression")
    require(all(r["balanced"]["curve"] < r["balanced"]["preview"] for r in reports),
            "balanced error regression")
    mesh = load_mesh(EXT, data["pins"][EXT])
    site = next(s for s in mesh[0] if s["label"] == "C17-H")
    check = audit(mesh, site["atoms"])
    ref = data["means"][EXT][RULES[1]][site["label"]]
    require(np.allclose(np.array(check["means"])[[0, 2]], [ref[0], ref[-1]], atol=1e-8, rtol=0),
            "direct replay drift")
    require(check["cancellation"][0] > .99 and check["circular_faces"] > 0 and
            check["max_abs_area_moment"][0] < 2e-6 and check["max_abs_area_moment"][1] < 2e-5,
            "C17-H control drift")
    return dict(schema="espmap.curve/1", reference_sha256=digest(raw), units="kcal/mol",
                default_change="HOLD", claims_allowed=False,
                budget_model=dict(metric="simulated_parent_faces_with_overlap",
                                  ranking_overhead_excluded=True),
                rows=rows, budgets=reports, extended_C17_H=check,
                regressions_pending=sum(len(r["losses"]) for r in reports))


if __name__ == "__main__":
    print(stable(run()).decode("ascii"))
