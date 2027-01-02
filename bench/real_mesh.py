"""Pinned CPU-only regression of fractional means against recursive point sampling."""
import argparse
from collections import defaultdict
from io import BytesIO, StringIO
from itertools import combinations
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import numpy as np

from espmap.constants import BOHR, BONDI
from espmap.fractional import fractional
from espmap.quadrature import estimate, integrate
from espmap.replay import RULES, digest, read, require, stable

HERE = Path(__file__).resolve().parent
FIX = HERE.parent/"fixtures"/"records"
EXT, FOLD = ["Z3Z13-18OAc_"+s for s in ("extended", "folded")]
PIN = HERE/"real_reference.json"
DEPTHS = (0, 4, 6, 8)


def load_mesh(name, pins):
    raw, blob = [(FIX/(name+suffix)).read_bytes() for suffix in (".json", ".npz")]
    require([digest(raw), digest(blob)] == pins, "fixture drift: "+name)
    sites = read(raw)["sites"]["reaction_sites"]
    with np.load(BytesIO(blob), allow_pickle=False) as z:
        p, f, xyz, v = z["verts"]*BOHR, z["faces"], z["coords"]*BOHR, z["V"]
        radii = np.array([BONDI[s] for s in z["symbols"]])
    tri = np.column_stack((p, v))[f]
    area = np.linalg.norm(np.cross(tri[:, 1, :3]-tri[:, 0, :3],
                                   tri[:, 2, :3]-tri[:, 0, :3]), axis=1)/2
    return sites, p, f, xyz, v, radii, tri, area


def site_means(parts, sites, tri, area):
    total = [area.sum(), area@tri[:, :, 3].mean(1)]
    require(np.allclose(parts.sum(0), total, rtol=1e-9, atol=1e-7), "conservation failure")
    # Sum by atom before constructing overlapping sites (acetyl contains carbonyl O).
    result = {}
    for s in sites:
        a, m = parts[s["atoms"]].sum(0)
        require(a > 0 and s["label"] not in result, "missing support or duplicate label")
        result[s["label"]] = float(m/a)
    return result


def reference(exe, depth, xyz, radii, tri, area):
    data = exe.parent/"mesh.bin"
    with data.open("wb") as out:
        out.write(f"{len(xyz)} {len(area)} {depth}\n".encode("ascii"))
        np.column_stack((xyz, np.zeros(len(xyz)))).astype("=f8").tofile(out)
        radii.astype("=f8").tofile(out)
        np.column_stack((tri.reshape(len(area), 12), area)).astype("=f8").tofile(out)
    text = subprocess.check_output([str(exe), str(data)], encoding="utf-8")
    parts = np.loadtxt(StringIO(text), ndmin=2)
    require(parts.shape == (len(xyz), 2), "reference output shape")
    return parts


def generate(pins, directory):
    exe = directory/"subdivide"
    subprocess.run(["c++", "-std=c++17", "-O3", str(HERE/"real_reference.cpp"), "-o", str(exe)], check=True)
    result, costs = {}, {}
    for name, pin in pins.items():
        sites, _, _, xyz, _, radii, tri, area = load_mesh(name, pin)
        result[name], costs[name] = {}, {}
        for rule in RULES:
            r = np.ones_like(radii) if rule == RULES[0] else radii
            values, times = [], []
            for depth in DEPTHS:
                start = perf_counter()
                parts = reference(exe, depth, xyz, r, tri, area)
                times.append(perf_counter()-start)
                values.append(site_means(parts, sites, tri, area))
            result[name][rule] = {k: [v[k] for v in values] for k in values[0]}
            costs[name][rule] = times
    return result, costs


def refine(mesh, ids, target=.003, cap=3):
    """Offline diagnostic. Stop on integration bound, never on reference agreement."""
    _, p, f, xyz, v, radii, _, _ = mesh
    require(type(target) in (int, float) and 0 < target < float("inf") and type(cap) is int and 0 <= cap <= 4, "bad controls")
    # Enclose the same mean after a constant potential shift. Use the
    # parent triangle maximum to bound every unresolved child's residual.
    face_extrema = v[f]
    trace = []
    for depth in range(cap+1):
        start = perf_counter()
        acc, _ = integrate(p, f, v, xyz, radii**-2, ids, depth)
        row = estimate(acc.sum(axis=0))
        raw_bound = row["mean_error_bound"]
        centered = None
        if raw_bound is not None:
            unresolved = acc[:, :, 2].sum(axis=0)
            residual = np.max(np.abs(face_extrema-row["mean"]), axis=1)
            centered = float(unresolved @ residual)/(row["area"]-row["area_error_bound"])
        bound = None if centered is None else min(raw_bound, centered)
        trace.append(dict(depth=depth, mean=row["mean"], bound=bound, original_bound=raw_bound,
                          centered_bound=centered, seconds=perf_counter()-start))
        if bound is not None and bound <= target:
            return dict(stop="tolerance_met", trace=trace)
    return dict(stop="depth_limit", trace=trace)


def scores(values):
    # columns: centroid, preview, reference
    a = np.array(values)
    err = np.abs(a[:, :2]-a[:, 2:3])
    return dict(count=len(a), wins=int((err[:, 1] < err[:, 0]).sum()),
                rmse=np.sqrt(np.mean(err**2, axis=0)).tolist(), worst=err.max(axis=0).tolist())


def ranks(values):
    result = []
    for a, b in combinations(sorted(values), 2):
        delta = np.subtract(values[a], values[b])
        for i, method in enumerate(("centroid", "preview")):
            if np.sign(delta[i]) != np.sign(delta[2]):
                result.append(dict(pair=[a, b], method=method, differences=delta.tolist()))
    return result


def summary(rows):
    molecules, meshes, rules = defaultdict(list), defaultdict(list), defaultdict(list)
    for (name, rule, _), value in rows.items():
        molecules["C18" if name in (EXT, FOLD) else name].append(value)
        meshes[name].append(value)
        rules[rule].append(value)
    per = {name: scores(group) for name, group in molecules.items()}
    macro = np.sqrt(np.mean(np.square([s["rmse"] for s in per.values()]), axis=0))
    contrasts = {}
    for rule in RULES:
        diff = {site: np.subtract(rows[FOLD, rule, site], v)
                for (name, r, site), v in rows.items() if name == EXT and r == rule}
        contrasts[rule] = dict(**scores(list(diff.values())), rank_disagreements=ranks(diff),
                               sign_disagreements=[k for k, v in diff.items()
                                                   if any(np.sign(v[:2]) != np.sign(v[2]))])
    return dict(pooled=scores(list(rows.values())), by_molecule=per, macro_rmse=macro.tolist(),
                by_rule={k: scores(v) for k, v in rules.items()},
                by_mesh={k: scores(v) for k, v in meshes.items()}, contrasts=contrasts,
                without_acetyl=scores([v for (_, _, site), v in rows.items() if site != "acetyl"]),
                without_C18=scores([v for (name, _, _), v in rows.items() if name not in (EXT, FOLD)]))


def run(rebuild=False, adaptive=False):
    data = read(PIN.read_bytes())
    ref, pins = data["means"], data["pins"]
    require(data["depths"] == list(DEPTHS) and set(ref) == set(pins) ==
            {EXT, FOLD, "benzene", "enolate", "nitrite", "thiocyanate"}, "panel drift")
    costs = None
    if rebuild:
        with tempfile.TemporaryDirectory() as tmp:
            rebuilt, costs = generate(pins, Path(tmp))
        for name in pins:
            for rule in RULES:
                for site, values in ref[name][rule].items():
                    require(np.allclose(values, rebuilt[name][rule][site], rtol=0, atol=1e-7),
                            f"reference drift {name} {rule} {site}")
        ref = rebuilt
    rows = {d: {} for d in DEPTHS[1:]}
    times, failures, curves = {}, [], []
    for name, pin in pins.items():
        mesh = load_mesh(name, pin)
        sites, p, f, xyz, v, radii, tri, area = mesh
        times[name] = dict(faces=len(f), atoms=len(xyz), preview_seconds={})
        for rule in RULES:
            inv = np.ones_like(radii) if rule == RULES[0] else radii**-2
            start = perf_counter()
            parts = fractional(p, f, xyz, v, inv, list(range(len(xyz))))
            times[name]["preview_seconds"][rule] = perf_counter()-start
            preview = site_means(parts, sites, tri, area)
            require(preview.keys() == ref[name][rule].keys(), "roster drift")
            for site in sites:
                label = site["label"]
                values = ref[name][rule][label]
                centroid = site[rule]["V_area_mean_kcal_mol"]
                require(len(values) == len(DEPTHS) and abs(centroid-values[0]) < 1e-8, "centroid drift")
                for depth, target in zip(DEPTHS[1:], values[1:]):
                    rows[depth][name, rule, label] = [centroid, preview[label], target]
                target = values[-1]
                err = abs(preview[label]-target)
                missed = err >= abs(centroid-target)
                if missed:
                    failures.append(dict(mesh=name, rule=rule, site=label, centroid=centroid,
                                         preview=preview[label], reference=target))
                if adaptive and rule == RULES[1] and (missed or err > .005):
                    check = refine(mesh, site["atoms"])
                    curves.append(dict(mesh=name, site=label, reference=target, **check))
    return dict(schema="espmap.real-mesh/1", units="kcal/mol", claims_allowed=False,
                methods=["centroid", "preview"], reference_depths=list(DEPTHS),
                by_depth={str(d): summary(r) for d, r in rows.items()}, exceptions=failures,
                preview_cost=times, reference_seconds=costs, adaptive=curves,
                reference_rebuilt=rebuild, default_change="HOLD", reference_sha256=digest(PIN.read_bytes()))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rebuild", action="store_true", help="compile and verify pinned CPU reference")
    parser.add_argument("--adaptive", action="store_true", help="replay outliers with bounded refinement")
    args = parser.parse_args()
    print(stable(run(args.rebuild, args.adaptive)).decode("ascii"))


if __name__ == "__main__":
    main()
