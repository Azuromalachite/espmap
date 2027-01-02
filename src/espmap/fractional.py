"""Opt-in fractional partition checks on saved meshes and analytic controls."""
import argparse
from io import BytesIO
import math
from pathlib import Path
import time
import tracemalloc
from zipfile import BadZipFile
import zlib

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

from espmap.constants import BOHR, BONDI
from espmap.quadrature import polygon
from espmap.replay import RULES, require, stable
from espmap.sites import partition_surface
from espmap.symmetry import _synthetic_mesh
from espmap.uncertainty import report


def _clip(scores, values, atom):
    """Area fraction and first moment per unit face area for affine score differences."""
    d = scores[:, :, atom, None]-scores
    d[:, :, atom] = -np.inf
    high = d.max(axis=1)
    full = (high <= 0).all(axis=1)
    possible = (d.min(axis=1) <= 0).all(axis=1)
    # On a face-wide tie give the cell to the lower atom index.
    if atom:
        possible &= ~np.any((d[:, :, :atom] == 0).all(axis=1), axis=1)
    full &= possible
    fraction = full.astype(float)
    mean = values.mean(axis=1)
    integral = fraction*mean
    edge = possible & ~full
    multi = edge & ((high > 0).sum(axis=1) > 1)
    for i in np.flatnonzero(multi):
        fraction[i], integral[i] = polygon(scores[i], values[i], atom, 0.)
    # A single cut isolates one vertex. Integrate its triangle or the complement.
    ids = np.flatnonzero(edge & ~multi)
    if len(ids):
        u = d[ids, :, high[ids].argmax(axis=1)]
        lone = (u <= 0).sum(axis=1) == 1
        j = np.where(lone, u.argmin(axis=1), u.argmax(axis=1))
        i = np.arange(len(ids))
        base = u[i, j]
        value = values[ids, j]
        part, total = np.ones(len(ids)), value.copy()
        for offset in (1, 2):
            k = (j+offset) % 3
            t = base/(base-u[i, k])
            part *= t
            total += value+t*(values[ids, k]-value)
        mass = part*total/3
        fraction[ids] = np.where(lone, part, 1-part)
        integral[ids] = np.where(lone, mass, mean[ids]-mass)
    return fraction, integral


def fractional(points, faces, sites, field, inverse, ids):
    """Depth-zero preview. Radius-scaled cells require a separate curvature bound."""
    require(len(ids) and len(set(ids)) == len(ids) and
            all(type(i) is int and 0 <= i < len(sites) for i in ids), "invalid atom selection")
    require(inverse.shape == (len(sites),) and np.isfinite(inverse).all() and
            (inverse > 0).all(), "invalid weights")
    out = np.zeros((len(ids), 2))
    for start in range(0, len(faces), 1024):
        f = faces[start:start+1024]
        p, v = points[f], field[f].astype(float)
        area = np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1)/2
        scores = ((p[:, :, None]-sites)**2).sum(axis=3)*inverse
        # Preview scores are affine on a face. An atom strictly beaten
        # at every vertex by the same competitor cannot own any of it.
        winner = scores[:, 0].argmin(axis=1)
        best = scores[np.arange(len(f)), :, winner]
        candidate = (scores <= best[:, :, None]).any(axis=1)
        covered = np.zeros(len(f))
        for j, atom in enumerate(ids):
            take = np.flatnonzero(candidate[:, atom])
            if not len(take):
                continue
            frac, moment = _clip(scores[take], v[take], atom)
            covered[take] += frac
            out[j] += (area[take]@frac, area[take]@moment)
        require(np.all(covered <= 1+1e-9), "overlapping cells")
        if len(ids) == len(sites):
            require(np.allclose(covered, 1, atol=1e-9, rtol=0), "incomplete cells")
    return out


def _timed(fn, enabled):
    if not enabled:
        return fn(), None
    require(not tracemalloc.is_tracing(), "memory tracing already active")
    tracemalloc.start()
    try:
        start = time.perf_counter()
        value = fn()
        return value, dict(seconds=time.perf_counter()-start, peak_traced_bytes=tracemalloc.get_traced_memory()[1])
    finally:
        tracemalloc.stop()


def saved(raw, mesh, site, depth=2, benchmark=False):
    baseline, cost = _timed(lambda: report([raw], site, mesh=mesh, depth=depth), benchmark)
    boundary = baseline["components"]["boundary"]
    reference = boundary.get("values") or boundary["diagnostic"]
    with np.load(BytesIO(mesh), allow_pickle=False) as z:
        p, f, sites, field = z["verts"]*BOHR, z["faces"], z["coords"]*BOHR, z["V"]
        symbols = z["symbols"]
    rows = {}
    for rule in RULES:
        inv = np.ones(len(sites)) if rule == RULES[0] else np.array([BONDI[x]**-2 for x in symbols])
        owner_cost = None
        if benchmark:
            _, owner_cost = _timed(lambda: partition_surface(p, f, sites, symbols, rule), True)
        result, runtime = _timed(lambda: fractional(p, f, sites, field, inv, baseline["atoms"]), benchmark)
        area, moment = map(float, result.sum(axis=0))
        preview = moment/area if area else None
        ref = reference["rules"][rule]
        bound, value = ref["mean_error_bound"], ref["mean"]
        interval = None if bound is None else [value-bound, value+bound]
        if depth == 0 or rule == RULES[0]:
            require(math.isclose(area, ref["area"], abs_tol=1e-8) and
                    math.isclose(moment, ref["integral"], abs_tol=1e-7), "quadrature disagreement")
        rows[rule] = dict(centroid=baseline["inputs"][0]["means"][rule], preview=preview,
                          preview_area_A2=area, refined=value, integration_interval=interval,
                          preview_cost=runtime, centroid_ownership_cost=owner_cost)
    return dict(schema="espmap.fractional/1", decision="experimental_only", claims_allowed=False,
                units="kcal/mol", site=site, record_sha256=baseline["inputs"][0]["sha256"],
                mesh_sha256=reference["sha256"], depth=depth, rules=rows, validation_and_refinement_cost=cost)


def cap_truth(transverse, scaled, signal):
    """Exact axial cap boundary and independent 1D surface quadrature."""
    r, d = 2.4, 1.2
    ratio = BONDI["O"]/BONDI["N"] if scaled else 1.
    def boundary(x):
        return (1-ratio**2)*(x*x+transverse**2*(1-(x/r)**2))+d*d-2*d*x
    cut = brentq(boundary, 0., r)
    def weight(x):
        return math.sqrt(1+(transverse**2/r**2-1)*(x/r)**2)
    norm = quad(weight, cut, r)[0]
    return np.array([quad(lambda x: weight(x)*(x*x/r+sign*signal*x), cut, r)[0]/norm
                     for sign in (-1, 1)])


def _cap(transverse, spacing, phase, signal):
    from skimage.measure import marching_cubes
    step = spacing*BOHR
    axis = np.arange(-33, 34)*step
    x, y, z = axis[:, None, None]+phase*step, axis[None, :, None], axis[None, None, :]
    field = (x/2.4)**2+(y*y+z*z)/transverse**2-1
    v, f, _, _ = marching_cubes(field, level=0)
    p = (v.astype(float)-33)*step+[phase*step, 0, 0]
    sites = np.array([[0., 0, 0], [-1.2, 0, 0], [1.2, 0, 0]])
    return p, f, sites, p[:, 0]**2/2.4+signal*p[:, 0]


def _compare(mesh, rule):
    p, f, sites, field = mesh
    symbols = ["N", "O", "O"]
    inverse = np.ones(3) if rule == RULES[0] else np.array([BONDI[s]**-2 for s in symbols])
    owned = partition_surface(p, f, sites, symbols, rule)
    tri = p[f]
    area = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    hard = np.bincount(owned, area*field[f].mean(axis=1))/np.bincount(owned, area)
    soft = fractional(p, f, sites, field, inverse, [1, 2])
    require(len(hard) == 3 and (soft[:, 0] > 0).all(), "missing control support")
    return np.stack([hard[1:], soft[:, 1]/soft[:, 0]])


def controls(phases=16, angles=(0, 15, 30, 45, 60, 75, 90)):
    require(type(phases) is int and 2 <= phases <= 32 and len(angles), "invalid sweep")
    rows = []
    for h in (.2, .16):
        for kind in ("ellipsoid", "gaussian_sum", "sphere_signal", "spheroid_signal"):
            signal = kind.endswith("_signal")
            transverse = 2.4 if kind == "sphere_signal" else 1.9
            truth = {k: cap_truth(transverse, k == RULES[1], .001) for k in RULES} if signal else {}
            def sample(phase, angle):
                if signal:
                    return _cap(transverse, h, phase, .001)
                return _synthetic_mesh(kind, h, phase, angle)
            for sweep, grid in [("phase", [i/phases for i in range(phases)]),
                                ("rotation", [] if signal else angles)]:
                if not len(grid):
                    continue
                results = {k: [] for k in RULES}
                for value in grid:
                    mesh = sample(value, 0) if sweep == "phase" else sample(0, value)
                    for k in RULES:
                        results[k].append(_compare(mesh, k))
                for k in RULES:
                    x = np.asarray(results[k])
                    gap = x[:, :, 0]-x[:, :, 1]
                    target = float(truth[k][0]-truth[k][1]) if signal else 0.
                    row = dict(shape=kind, spacing_bohr=h, rule=k, sweep=sweep, grid=list(grid),
                               target_gap=target, gaps=gap.tolist(),
                               gap_rmse=np.sqrt(np.mean((gap-target)**2, axis=0)).tolist())
                    if signal:
                        row.update(wrong_sign=(gap*target <= 0).sum(axis=0).tolist(),
                                   mean_rmse=np.sqrt(np.mean((x.mean(2)-truth[k].mean())**2, axis=0)).tolist())
                    rows.append(row)
    return dict(schema="espmap.fractional-controls/1", units="angstrom", synthetic=True,
                methods=["centroid", "fractional_preview"], claims_allowed=False, rows=rows)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--saved", type=Path, nargs=2, metavar=("JSON", "NPZ"))
    group.add_argument("--controls", action="store_true")
    p.add_argument("--site")
    p.add_argument("--depth", type=int)
    p.add_argument("--benchmark", action="store_true")
    args = p.parse_args(argv)
    try:
        if args.controls:
            require(args.site is None and args.depth is None and not args.benchmark, "saved options require --saved")
            result = controls()
        else:
            require(args.site, "specify --site")
            result = saved(*(path.read_bytes() for path in args.saved), args.site,
                           2 if args.depth is None else args.depth, args.benchmark)
        print(stable(result).decode("ascii"))
    except (OSError, ValueError, TypeError, KeyError, AttributeError, IndexError, ArithmeticError,
            EOFError, BadZipFile, zlib.error) as exc:
        p.error(str(exc))


if __name__ == "__main__":
    main()
