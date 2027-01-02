"""Symmetry diagnostics for pinned grid controls and synthetic scalar fields."""
import argparse
import math
from pathlib import Path

import numpy as np

from espmap.constants import BOHR
from espmap.replay import RULES, digest, number, read, require, stable
from espmap.sites import partition_surface
from espmap.uncertainty import PINS

SPACINGS = (.26, .20, .16)
ORBITS = {"nitrite": ("O1", "O2"), "benzene": tuple(f"C{i}" for i in range(6))}


def orbit(sites, labels):
    """Conditional on exact equivalence. Do not infer symmetry from similar means."""
    require(len(labels) >= 2 and len(set(labels)) == len(labels), "invalid orbit")
    values, weights = [], []
    for key in labels:
        entry = sites.get(key)
        require(entry and number(entry.get("area_A2")) > 0, "missing orbit support")
        values.append(number(entry.get("V_area_mean")))
        weights.append(entry["area_A2"])
    mean = math.fsum(values)/len(values)
    pooled = math.fsum(a*v for a, v in zip(weights, values))/math.fsum(weights)
    return dict(values=dict(zip(labels, values)), areas_A2=dict(zip(labels, weights)),
                mean=mean, pooled=pooled, residuals={k: v-mean for k, v in zip(labels, values)},
                max_error_floor=(max(values)-min(values))/2)


def transition(before, after, tolerance):
    require(number(tolerance) > 0, "positive tolerance required")
    require(before["values"].keys() == after["values"].keys(), "orbit mismatch")
    common = after["mean"]-before["mean"]
    flags = []
    if after["max_error_floor"] > tolerance:
        flags.append("SYMMETRY_FLOOR_EXCEEDS_TOLERANCE")
    if after["max_error_floor"] > before["max_error_floor"]:
        flags.append("SYMMETRY_GAP_GREW")
    if len(before["values"]) == 2:
        first = next(iter(before["values"]))
        if before["residuals"][first]*after["residuals"][first] < 0:
            flags.append("EQUIVALENT_SITE_ORDER_REVERSED")
    rows = {}
    for key, value in before["values"].items():
        residual = after["residuals"][key]-before["residuals"][key]
        change = after["values"][key]-value
        magnitude = abs(common)+abs(residual)
        cancelled = max(0., magnitude-abs(change))
        hidden = abs(change) <= tolerance < max(abs(common), abs(residual))
        rows[key] = dict(change=change, residual_change=residual, cancelled=cancelled,
                         cancelled_fraction=cancelled/magnitude if magnitude else 0.,
                         apparent_stability=hidden)
        if hidden:
            flags.append("CANCELLATION:"+key)
    return dict(common=common, pooled_change=after["pooled"]-before["pooled"],
                sites=rows, warnings=flags)


def _folds(rows, start, rules):
    # Each molecule contributes a single maximum, even if multiple sites or rules miss.
    errors = {}
    for name, panel in rows.items():
        if name == "benzene":
            continue  # separate symmetry benchmark, outside the registered grid panel
        a, b = [panel[h]["sites"] for h in SPACINGS[start:start+2]]
        errors[name] = {(rule, site): abs(number(b[rule][site]["V_area_mean"]) -
                                           number(row["V_area_mean"]))
                        for rule in rules for site, row in a[rule].items()}
    folds = {}
    for name, sample in errors.items():
        limit = max(max(other.values()) for key, other in errors.items() if key != name)
        misses = [dict(rule=r, site=s, error=v) for (r, s), v in sample.items() if v > limit]
        folds[name] = dict(half_width=limit, count=len(sample), misses=misses,
                           missed_sites=sorted({x["site"] for x in misses}), covered=not misses)
    return dict(spacings=SPACINGS[start:start+2], rules=rules, folds=folds,
                molecules_covered=sum(x["covered"] for x in folds.values()), molecules=len(folds))


def archive_audit(directory, tolerance=.01):
    raw = (directory/"site_partition.jsonl").read_bytes()
    require(digest(raw) == PINS["site_partition"], "archive digest mismatch")
    panels = {}
    for line in raw.splitlines():
        if not line.strip():
            continue
        row = read(line)
        if row["part"] in ("grid", "symmetry"):
            panels.setdefault(row["molecule"], {})[row["spacing_bohr"]] = row
    result = {}
    for name, labels in ORBITS.items():
        result[name] = {}
        for rule in RULES:
            levels = [orbit(panels[name][h]["sites"][rule], labels) for h in SPACINGS]
            steps = [transition(a, b, tolerance) for a, b in zip(levels, levels[1:])]
            result[name][rule] = dict(levels=levels, steps=steps)
    return dict(schema="espmap.symmetry/1", decision="descriptive_only", claims_allowed=False,
                sha256=digest(raw), spacings_bohr=SPACINGS, units="kcal/mol", tolerance=tolerance,
                orbits=result, grid_proxy=[_folds(panels, i, rules) for i in (0, 1)
                                           for rules in (RULES, (RULES[0],), (RULES[1],))])


def _gaps(points, faces, sites, scalar):
    tri = points[faces]
    area = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    moments = area*scalar[faces].mean(axis=1)
    gaps = {}
    for rule in RULES:
        owner = partition_surface(points, faces, sites, ["N", "O", "O"], rule)
        weights = np.bincount(owner, area, minlength=3)
        require(np.all(weights[1:] > 0), "missing synthetic support")
        means = np.bincount(owner, moments, minlength=3)[1:]/weights[1:]
        gaps[rule] = float(means[0]-means[1])
    return gaps


def _rotation(degrees):
    angle = math.radians(degrees)
    x, y = math.cos(angle), math.sin(angle)
    return np.array([[x, -y, 0], [y, x, 0], [0, 0, 1]])


def _synthetic_mesh(kind, spacing, phase, degrees):
    from skimage.measure import marching_cubes
    step = spacing*BOHR
    rot = _rotation(degrees)
    theta = math.radians(58.2)
    dx, dy = round(1.2577*math.sin(theta), 6), round(1.2577*math.cos(theta), 6)
    sites = np.array([[0, 0, 0], [-dx, -dy, 0], [dx, -dy, 0]])
    axis = np.arange(-44, 45)*step
    # Transform laboratory grid coordinates into the scalar field's frame.
    u, v = (axis[:, None, None]+phase*step), axis[None, :, None]
    x, y = u*rot[0, 0]+v*rot[1, 0], u*rot[0, 1]+v*rot[1, 1]
    z = axis[None, None, :]
    if kind == "ellipsoid":
        field = (x/2.85)**2+((y+.45)/2.25)**2+(z/1.8)**2-1
    else:
        field = sum(np.exp(-((x-a)**2+(y-b)**2+z*z)) for a, b, _ in sites)-.05
    require(all(np.all(face > 0) or np.all(face < 0)
                for dim in range(3) for face in np.take(field, [0, -1], axis=dim).swapaxes(0, dim)),
            "clipped synthetic field")
    vertices, faces, _, _ = marching_cubes(field, level=0)
    points = (vertices.astype(float)-44)*step+[phase*step, 0, 0]
    return points, faces, sites@rot.T, (points@rot)[:, 1]


def synthetic(phases=16, angles=(0, 15, 30, 45, 60, 75, 90)):
    """Phase in grid cells. Scalar is body-frame y, never an electronic potential."""
    require(type(phases) is int and 2 <= phases <= 64, "invalid phase count")
    angles = tuple(angles)
    require(angles and all(math.isfinite(number(a)) for a in angles), "invalid angles")
    rows = []
    for kind in ("ellipsoid", "gaussian_sum"):
        for h in SPACINGS[1:]:
            base = _synthetic_mesh(kind, h, 0, 0)
            p, f, sites, scalar = base
            initial = _gaps(*base)
            offsets = [initial]+[_gaps(*_synthetic_mesh(kind, h, i/phases, 0))
                                 for i in range(1, phases)]
            rotations = []
            for angle in angles:
                matrix = _rotation(angle)
                fixed = _gaps(p@matrix.T, f, sites@matrix.T, scalar)
                remesh = _gaps(*_synthetic_mesh(kind, h, 0, angle))
                rotations.append(dict(degrees=angle, remeshed=remesh,
                                      fixed_drift={k: fixed[k]-initial[k] for k in RULES}))
            diagnostics = {}
            for rule in RULES:
                phase = [x[rule] for x in offsets]
                rotated = [x["remeshed"][rule] for x in rotations]
                diagnostics[rule] = dict(phase_range=[min(phase), max(phase)],
                                         phase_sign_flip=min(phase) < 0 < max(phase),
                                         rotation_range=[min(rotated), max(rotated)],
                                         rotation_sign_flip=min(rotated) < 0 < max(rotated),
                                         max_fixed_drift=max(abs(x["fixed_drift"][rule]) for x in rotations))
            rows.append(dict(shape=kind, spacing_bohr=h, phase_gaps=offsets, rotations=rotations,
                             diagnostics=diagnostics))
    return dict(kind="synthetic", scalar="body_y", units="angstrom", phases=phases, rows=rows)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--tolerance", type=float, default=.01)
    parser.add_argument("--synthetic", action="store_true")
    args = parser.parse_args(argv)
    try:
        result = archive_audit(args.archive, args.tolerance)
        if args.synthetic:
            result["control"] = synthetic()
        print(stable(result).decode("ascii"))
    except (ValueError, OSError, KeyError, TypeError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
