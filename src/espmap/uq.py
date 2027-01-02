"""Stress-test saved ESP contrasts. No solver calls or predictive intervals."""
import argparse
from collections import defaultdict
from io import BytesIO
import math
from pathlib import Path
from zipfile import BadZipFile
import zlib

import numpy as np
from scipy.optimize import brentq
from scipy.stats import wasserstein_distance

from espmap.constants import BOHR, BONDI
from espmap.paired_uncertainty import paired
from espmap.quadrature import estimate, integrate
from espmap.replay import RULES, require, stable
from espmap.uncertainty import archive


def _events(values, areas):
    """CDF events (jump, derivative jump, quadratic coefficient jump) at each knot."""
    a, b, c = np.sort(np.asarray(values, dtype=np.longdouble), axis=1).T
    w = np.asarray(areas, dtype=np.longdouble)
    require(np.isfinite(values).all() and np.isfinite(w).all() and
            (w >= 0).all() and w.sum() > 0, "invalid triangle weights or potentials")
    w = w/w.sum()
    span = c-a
    lo = np.divide(w, (b-a)*span, out=np.zeros_like(w), where=b>a)
    hi = np.divide(w, (c-b)*span, out=np.zeros_like(w), where=c>b)
    slope = np.divide(2*w, span, out=np.zeros_like(w), where=span>0)
    zero = np.zeros_like(w)
    knots = np.r_[a, b, c]
    events = np.stack([np.r_[w*(a == c), zero, zero],
                       np.r_[slope*(a == b), zero, -slope*(b == c)],
                       np.r_[lo, -lo-hi, hi]], axis=1)
    neg = np.where(a >= 0, 0, np.where(c <= 0, w, np.where(b >= 0, lo*a*a, w-hi*c*c)))
    means = (a+b+c)/3
    return knots, events, dict(negative_fraction=float(neg.sum()), mean=float(w@means),
                               face_negative_fraction=float(w@(means < 0))), means, w


def _unit_roots(A, B, C):
    """Real roots of A u^2 + B u + C = 0 strictly inside (0, 1), safe for tiny/subnormal A."""
    scale = max(abs(B), abs(C))
    if A == 0 or (scale > 0 and abs(A) <= 1e-15*scale):
        if B == 0:
            return ()
        u = -C/B
        return (u,) if 0 < u < 1 else ()
    disc = B*B-4*A*C
    if disc < 0:
        return ()
    root_d = np.sqrt(disc)
    if B == 0:
        ratio = -C/A
        u = np.sqrt(ratio) if ratio > 0 else np.longdouble(-1)
        return (u,) if 0 < u < 1 else ()
    q = -np.longdouble(.5)*(B+(root_d if B > 0 else -root_d))
    cand = [q/A]
    if q != 0:
        cand.append(C/q)
    return tuple(sorted(u for u in cand if 0 < u < 1))


def _absolute_integral(a, b, c, h):
    """Integral of |a + b t + c t²| on [0,h], splitting at all interior roots."""
    end = a+h*(b+h*c)
    signed = h*(a+h*(b/2+h*c/3))
    total = np.abs(signed).sum()
    # A quadratic with same-sign endpoints can cross twice.
    inside = (b*(b+2*h*c) < 0) & (b*b > 4*a*c)
    for i in np.flatnonzero((a*end < 0) | inside):
        roots = _unit_roots(c[i]*h[i]*h[i], b[i]*h[i], a[i])
        t = np.array([np.longdouble(0), *roots, np.longdouble(1)], dtype=np.longdouble)*h[i]
        primitive = t*(a[i]+t*(b[i]/2+t*c[i]/3))
        total += np.abs(np.diff(primitive)).sum()-abs(signed[i])
    return float(total), float(signed.sum())


def continuous(left, right):
    """Area-normalized linear-triangle fields versus the discrete face-mean approximation."""
    x, u, p, m, w = _events(*left)
    y, v, q, n, z = _events(*right)
    knots, idx = np.unique(np.r_[x, y], return_inverse=True)
    delta = np.zeros((len(knots), 3), dtype=np.longdouble)
    np.add.at(delta, idx, np.vstack((u, -v)))
    h = np.diff(knots)
    c = delta[:, 2].cumsum()[:-1]
    b = delta[:, 1].cumsum()[:-1]+np.r_[0., (2*h*c).cumsum()][:len(h)]
    a = delta[:, 0].cumsum()+np.r_[0., (h*(b+h*c)).cumsum()]
    distance, signed = _absolute_integral(a[:-1], b, c, h)
    require(abs(a[-1]) < 1e-7 and math.isclose(signed, q["mean"]-p["mean"],
            abs_tol=1e-7, rel_tol=1e-8), "unstable CDF sweep")
    face = float(wasserstein_distance(m.astype(float), n.astype(float), w.astype(float), z.astype(float)))
    return dict(frames=[p, q], continuous_W1=distance, face_W1=face, difference=distance-face)


def _grid(values):
    coarse, middle, fine = values
    d, e = middle-coarse, fine-middle
    result = dict(values=values, reversal=d*e < 0, growing=abs(e) > abs(d), extrapolation=None)
    if d*e > 0 and abs(d) > abs(e):
        def residual(order):
            return ((.26/.20)**order-1)/(1-(.16/.20)**order)-d/e
        if residual(.5) <= 0 <= residual(4):
            order = brentq(residual, .5, 4)
            result["extrapolation"] = dict(order=order, diagnostic_limit=fine+e/((.20/.16)**order-1))
    return result


def controls(directory):
    source = archive(directory)
    panel = defaultdict(dict)
    for row in source["pairs"]:
        if row["axis"] == "grid" and "/" in row["observable"]:
            key = row["molecule"], row["observable"]
            panel[key][row["settings"][1].split("|")[-1]] = row["values"]
    rows = []
    for (mol, site), pair in sorted(panel.items()):
        require(set(pair) == {"0.2", "0.16"} and pair["0.2"][0] == pair["0.16"][0], "grid drift")
        rows.append(dict(molecule=mol, observable=site, **_grid([*pair["0.2"], pair["0.16"][1]])))
    folds = []
    for name in sorted({r["molecule"] for r in rows}):
        train, test = [], []
        for r in rows:
            _, mid, fine = r["values"]
            (test if name == r["molecule"] else train).append(abs(fine-mid))
        radius = max(train)
        folds.append(dict(held_out=name, width=2*radius, covered=sum(x <= radius for x in test),
                          count=len(test), max_error=max(test)))
    return dict(sources=source["sources"], rows=rows, folds=folds, transferable=False,
                reversals=sum(r["reversal"] for r in rows), growing=sum(r["growing"] for r in rows))


def dependence(values):
    """Equal-weight scenario moments, never population uncertainty."""
    x, y = np.asarray(values, dtype=float).T
    require(len(x) >= 2 and np.isfinite(values).all(), "need finite paired scenarios")
    sx, sy = float(x.std()), float(y.std())
    return dict(covariance=float(np.mean((x-x.mean())*(y-y.mean()))),
                observed_sd=float((y-x).std()), independent_sd=math.hypot(sx, sy),
                sd_bounds=[abs(sx-sy), sx+sy])


def _frame(blob, ids, radii, depth):
    with np.load(BytesIO(blob), allow_pickle=False) as z:
        p, f, v = z["verts"]*BOHR, z["faces"], z["V"]
        xyz, symbols = z["coords"]*BOHR, z["symbols"]
    tri = p[f]
    area = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    rows = []
    for radius in radii:
        inv = np.array([(radius if s == "H" else BONDI[s])**-2 for s in symbols])
        acc, _ = integrate(p, f, v, xyz, inv, ids, depth)
        rows.append(estimate(acc.sum(axis=0)))
    return (v[f], area), rows


def _scenario(name, pair):
    a, b = pair
    if any(r["mean"] is None or r["mean_error_bound"] is None for r in pair):
        return dict(name=name, interval=None)
    shift = b["mean"]-a["mean"]
    bound = a["mean_error_bound"]+b["mean_error_bound"]
    return dict(name=name, means=[a["mean"], b["mean"]], contrast=shift, bound=bound,
                interval=[shift-bound, shift+bound])


def stress(rows, tolerance, material):
    require(all(type(x) in (int, float) and math.isfinite(x) and x > 0 for x in (tolerance, material)), "invalid thresholds")
    labels = ["UNDERIDENTIFIED", "INSUFFICIENT_EVIDENCE"]
    if any(r["interval"] is None for r in rows):
        return dict(labels=labels, envelope=None, adversary=None, dependence=None)
    lo = min(r["interval"][0] for r in rows)
    hi = max(r["interval"][1] for r in rows)
    if max(r["bound"] for r in rows) <= tolerance:
        labels.append("NUMERICALLY_CONVERGED")
    if lo > 0 or hi < 0:
        labels.append("DIRECTION_STABLE")
    spread = max(r["interval"][0] for r in rows)-min(r["interval"][1] for r in rows)
    if spread > material:
        labels.append("CONVENTION_SENSITIVE")
    # Independent bounded offsets on the two site means. Opposite signs attain the bound.
    # The hull can straddle zero even when no sampled interval does.
    edge = min((max(l, min(0., h)) for l, h in (r["interval"] for r in rows)), key=abs)
    margin = abs(edge)
    radius = margin/2
    witness = [radius, -radius] if edge > 0 else [-radius, radius]
    return dict(labels=labels, envelope=[lo, hi], minimum_spread=max(0., spread),
                adversary=dict(per_side_to_touch_zero=radius, closest_edge=edge,
                               offsets_at_edge=witness, hull_straddles_zero=bool(lo <= 0 <= hi)),
                dependence=dependence([r["means"] for r in rows]))


def audit(raw, meshes, site, *, depth=2, extra=(), tolerance=.005, material=.01,
          directory=None, synthetic=False):
    require(len(raw) == len(meshes) == 2, "two records and meshes required")
    extra = list(extra)
    require(all(type(x) in (int, float) and .9 <= x <= 1.5 for x in extra), "H radius outside scan")
    radii = sorted({1.09, BONDI["H"], *extra})
    base = paired(*raw, site, meshes=meshes, depth=depth, synthetic=synthetic)
    sides = base["sides"]
    require(all(isinstance(m, bytes) for m in meshes), "missing mesh")
    frames = [_frame(m, s["atoms"], [r for r in radii if r != BONDI["H"]], depth)
              for m, s in zip(meshes, sides)]
    rows = []
    for rule in RULES:
        pair = []
        for side in sides:
            entry = side["components"]["boundary"]
            pair.append((entry.get("values") or entry["diagnostic"])["rules"][rule])
        rows.append(_scenario(rule, pair))
    by_radius = {BONDI["H"]: rows[1]}
    for radius, pair in zip([r for r in radii if r != BONDI["H"]], zip(frames[0][1], frames[1][1])):
        by_radius[radius] = _scenario(f"H={radius}", pair)
    by_radius[BONDI["H"]]["name"] = f"H={BONDI['H']}"
    rows = [rows[0]]+[by_radius[r] for r in radii]
    brackets = []
    for a, b in zip(radii, radii[1:]):
        x, y = by_radius[a]["interval"], by_radius[b]["interval"]
        if x and y and (x[1] < 0 < y[0] or y[1] < 0 < x[0]):
            brackets.append([a, b])
    result = dict(schema="espmap.uq/1", claims_allowed=False, decision="descriptive_only",
                  units="kcal/mol", H_angstrom=radii, opposite_sign_neighbors=brackets,
                  depth=depth, tolerance=tolerance, material=material, scenarios=rows,
                  diagnostics=stress(rows, tolerance, material), baseline=base,
                  surface=continuous(frames[0][0], frames[1][0]),
                  archive=controls(directory) if directory is not None else None)
    stable(result)
    return result


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--pair", nargs=2, type=Path, action="append", required=True)
    p.add_argument("--site", required=True)
    p.add_argument("--depth", type=int, default=2)
    p.add_argument("--hydrogen", type=float, action="append", default=[])
    p.add_argument("--tolerance", type=float, default=.005)
    p.add_argument("--material", type=float, default=.01)
    p.add_argument("--archive", type=Path)
    p.add_argument("--synthetic", action="store_true")
    args = p.parse_args(argv)
    try:
        require(len(args.pair) == 2, "exactly two pairs required")
        d = audit([a.read_bytes() for a, _ in args.pair], [b.read_bytes() for _, b in args.pair],
                  args.site, depth=args.depth, extra=args.hydrogen, tolerance=args.tolerance,
                  material=args.material, directory=args.archive, synthetic=args.synthetic)
        print(stable(d).decode("ascii"))
    except (OSError, ValueError, TypeError, KeyError, IndexError, AttributeError, BadZipFile,
            EOFError, zlib.error, ArithmeticError) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
