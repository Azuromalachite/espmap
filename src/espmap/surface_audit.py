"""Read-only, descriptive comparison of saved conformer surfaces."""
import argparse
from html import escape
from io import BytesIO
from itertools import combinations
import json
import math
from pathlib import Path
from zipfile import BadZipFile
import zlib

import numpy as np
from scipy.stats import wasserstein_distance

from espmap.constants import BOHR
from espmap.paired_uncertainty import CONTROLS, paired
from espmap.replay import RULES, digest, records, require, stable
from espmap.uncertainty import report


def _surface(blob, benchmark):
    with np.load(BytesIO(blob), allow_pickle=False) as z:
        vertices, faces, potential = z["verts"]*BOHR, z["faces"], z["V"]
    tri = vertices[faces]
    areas = np.linalg.norm(np.cross(tri[:, 1]-tri[:, 0], tri[:, 2]-tri[:, 0]), axis=1)/2
    require(np.isfinite(areas).all() and areas.sum() > 0, "invalid surface area")
    values = potential[faces].mean(axis=1)
    keep = areas > 0
    x, w = values[keep], areas[keep]
    order = x.argsort()
    cdf = np.cumsum(w[order])
    quantiles = x[order[np.searchsorted(cdf, cdf[-1]*np.array([.05, .5, .95]))]]
    fp = dict(area_A2=float(w.sum()), mean=float(np.average(x, weights=w)),
              negative_fraction=float(w[x < 0].sum()/w.sum()), q05_q50_q95=quantiles.tolist())
    if benchmark:
        import trimesh
        mesh = trimesh.Trimesh(vertices=vertices, faces=faces, process=False)
        other = mesh.area_faces
        require(np.allclose(other, areas, atol=1e-12, rtol=1e-10), "Trimesh area mismatch")
        other_mean = float(np.average(values, weights=other))
        require(math.isclose(other_mean, fp["mean"], abs_tol=1e-10), "Trimesh mean mismatch")
        fp["benchmark"] = dict(trimesh=trimesh.__version__, area_A2=float(mesh.area),
                               mean=other_mean, max_face_error=float(np.max(abs(other-areas))))
    return fp, (x, w)


def _distance(left, right):
    x, w = left
    y, v = right
    result = float(wasserstein_distance(x, y, w, v))
    # Independent signed-mass sweep across the pooled support.
    pooled = np.concatenate((x, y))
    order = np.argsort(pooled)
    mass = np.concatenate((w/w.sum(), -v/v.sum()))
    check = float(np.dot(abs(np.cumsum(mass[order])[:-1]), np.diff(pooled[order])))
    require(math.isclose(check, result, rel_tol=1e-9, abs_tol=1e-9), "CDF benchmark mismatch")
    return result


def _intervals(data):
    rows = data["changes"].get("boundary")
    if not rows:
        return None
    return {k: [r["after"]-r["integration_bound"], r["after"]+r["integration_bound"]]
            for k, r in rows.items()}


def _adaptive(raw, meshes, site, tolerance, cap, synthetic):
    trace = []
    for depth in range(cap+1):
        data = paired(*raw, site, meshes=meshes, depth=depth, synthetic=synthetic)
        intervals = _intervals(data)
        trace.append(dict(depth=depth, intervals=intervals))
        if intervals and all(r["integration_bound"] <= tolerance
                             for r in data["changes"]["boundary"].values()):
            stop = "tolerance_met"
            break
        if not data["attribution"]["site_evaluable"]:
            stop = "missing_support"
            break
    else:
        stop = "depth_limit"
    missing = {k: v["reason"] for k, v in data["coverage"].items() if v["status"] == "unavailable"}
    return dict(trace=trace, stop=stop, missing=missing, paired=data)


def audit(raw, meshes, site, *, tolerance=.01, cap=2, benchmark=False, synthetic=False):
    """First two conformers define the directed contrast. All enter the distance matrix."""
    require(len(raw) == len(meshes) >= 2, "supply one mesh per record and at least two records")
    require(all(isinstance(m, bytes) for m in meshes), "missing mesh")
    require(type(cap) is int and 0 <= cap <= 4 and type(tolerance) in (float, int)
            and math.isfinite(tolerance) and tolerance > 0, "invalid refinement controls")
    records(raw, allow_default=True, allow_release=True)
    detail = _adaptive(raw[:2], meshes[:2], site, tolerance, cap, synthetic)
    source = detail["paired"]["sides"][0]["inputs"][0]["source"]
    frames, distributions = [], []
    for i, (record, mesh) in enumerate(zip(raw, meshes)):
        if i >= 2:
            extra = report([record], site, mesh=mesh, depth=0)
            require(extra["inputs"][0]["source"] == source, "site source drift")
        fp, distribution = _surface(mesh, benchmark)
        distributions.append(distribution)
        label = "synthetic" if synthetic else (
            "measured" if CONTROLS.get(digest(record)) == digest(mesh) else "unverified")
        frames.append(dict(record=digest(record), mesh=digest(mesh), evidence=label, fingerprint=fp))
    distances = np.zeros((len(raw), len(raw)))
    for i, j in combinations(range(len(raw)), 2):
        distances[i, j] = distances[j, i] = _distance(distributions[i], distributions[j])
    result = dict(schema="espmap.surface-audit/1", decision="descriptive_only", claims_allowed=False,
                  site=site, units="kcal/mol", tolerance=tolerance, cap=cap, frames=frames,
                  wasserstein=distances.tolist(), first_pair=detail,
                  reference="scipy + pooled CDF", benchmark_requested=benchmark)
    stable(result)
    return result


def dashboard(data):
    """Standalone HTML with a depth selector, no scripts or external assets."""
    detail = data["first_pair"]
    parts = ['<!doctype html><meta charset="utf-8"><title>ESPMap surface audit</title>',
             '<style>body{font:16px system-ui;max-width:900px;margin:3em auto;padding:1em;color:#173552}'
             'summary{cursor:pointer}details{padding:1em;background:#eef6fa;margin:.6em 0}'
             'pre{overflow:auto}meter{width:60%}</style>',
             '<h1>Surface audit &middot; '+escape(data["site"])+'</h1>',
             '<p>Descriptive only &middot; first pair B &minus; A &middot; kcal/mol &middot; '+escape(detail["stop"])+'</p>',
             '<p>Integration intervals on saved meshes. Expand a depth to inspect both rules.</p>']
    bound = max([abs(t) for step in detail["trace"] for pair in (step["intervals"] or {}).values()
                 for t in pair]+[1e-12])
    for step in detail["trace"]:
        opened = ' open' if step is detail["trace"][-1] else ''
        parts.append(f'<details{opened}><summary>Depth {step["depth"]}</summary>')
        if not step["intervals"]:
            parts.append('<p>Insufficient support</p>')
        else:
            for k in RULES:
                lo, hi = step["intervals"][k]
                start, width = 50+50*lo/bound, 50*(hi-lo)/bound
                parts.append(f'<p>{k} [{lo:+.7g}, {hi:+.7g}]</p>'
                             '<div style="background:linear-gradient(90deg,#fff 49.8%,#789 50%,#fff 50.2%)">'
                             f'<div style="height:12px;background:#007e70;margin-left:{start}%;'
                             f'width:{width}%;min-width:2px"></div></div>')
        parts.append('</details>')
    for title, item in (("Missing evidence", detail["missing"]), ("Whole-surface W1", data["wasserstein"]),
                        ("Conformer fingerprints and provenance", data["frames"])):
        parts.append('<details><summary>'+title+'</summary><pre>'+
                     escape(json.dumps(item, indent=2))+'</pre></details>')
    return ''.join(parts)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    p.add_argument("--pair", nargs=2, action="append", required=True, type=Path, metavar=("JSON", "NPZ"))
    p.add_argument("--site", required=True)
    p.add_argument("--cap", type=int, default=2)
    p.add_argument("--tolerance", type=float, default=.01)
    p.add_argument("--benchmark", action="store_true", help="also check areas with optional trimesh")
    p.add_argument("--synthetic", action="store_true")
    p.add_argument("--html", action="store_true")
    args = p.parse_args(argv)
    try:
        data = audit([a.read_bytes() for a, _ in args.pair], [b.read_bytes() for _, b in args.pair],
                     args.site, tolerance=args.tolerance, cap=args.cap, benchmark=args.benchmark,
                     synthetic=args.synthetic)
    except (ValueError, KeyError, OSError, AttributeError, IndexError, TypeError, OverflowError,
            ImportError, BadZipFile, EOFError, zlib.error) as exc:
        p.error(str(exc))
    print(dashboard(data) if args.html else stable(data).decode("ascii"))


if __name__ == "__main__":
    main()
