"""Offline exploratory diagnostics on paired ESPMap records and triangle meshes."""
import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
from espmap.constants import BOHR, BONDI
from espmap.records import record_key

if __package__:
    from . import study
else:
    import study

require = study.require
A, B = study.RULES


def summary(area, potential, mask):
    weights = area[mask]
    total = float(weights.sum())
    integral = float((weights * potential[mask]).sum())
    return dict(area=total, integral=integral, mean=integral/total if total else None)


def split(area, potential, first, second):
    common, left, right = [summary(area, potential, m) for m in
                           (first & second, first & ~second, second & ~first)]
    c, l, r = (x["area"] for x in (common, left, right))
    terms = None
    if c+l and c+r:
        terms = dict(shared_normalization=common["integral"]*(1/(c+l)-1/(c+r)),
                     nearest_only=left["integral"]/(c+l), scaled_only=-right["integral"]/(c+r))
    return dict(shared=common, nearest_only=left, scaled_only=right,
                jaccard=c/(c+l+r) if c+l+r else None, nearest_minus_scaled_terms=terms)


def triangle_data(points, faces, values, coords, symbols):
    tri = points[faces]
    centers = tri.mean(axis=1)
    areas = np.linalg.norm(np.cross(tri[:, 0]-tri[:, 2], tri[:, 1]-tri[:, 2]), axis=1)/2
    radii = np.array([BONDI[x] for x in symbols])
    owners = {r: [] for r in study.RULES}
    for start in range(0, len(centers), 2048):
        d = centers[start:start+2048, None, :] - coords[None, :, :]
        d2 = np.einsum("ijk,ijk->ij", d, d)
        owners[A].append(d2.argmin(axis=1))
        owners[B].append((d2/radii**2).argmin(axis=1))
    return centers, areas, values[faces].mean(axis=1), {r: np.concatenate(v) for r, v in owners.items()}


def oh_change(first, second, rule):
    """Symmetric decomposition of first minus second, using atom area fractions."""
    require(first["frame"] == second["frame"] and rule in study.RULES, "unmatched frame")
    rows = []
    for item in (first, second):
        o, h, combined = (item[k][rule] for k in ("oxygen", "hydrogen", "combined"))
        if min(o["area"], h["area"]) == 0:
            return None
        require(abs(o["area"]+h["area"]-combined["area"]) < 1e-8, "OH area")
        rows.append((o["mean"], h["mean"], h["area"]/combined["area"], combined["mean"]))
    (a, b, w, m), (c, d, u, n) = rows
    avg = (w+u)/2
    terms = dict(oxygen=(1-avg)*(a-c), hydrogen=avg*(b-d), area_mix=(w-u)*(b+d-a-c)/2)
    require(abs(sum(terms.values())-(m-n)) < 1e-8, "OH reconstruction")
    return dict(delta=m-n, terms=terms)


def direction(centers, area, potential, mask, coords, frame):
    """Equal solid-angle bins in the local OH frame. Weights are actual patch areas."""
    o, h, c = coords[list(frame)]
    z = h-o
    require(np.linalg.norm(z) > 1e-9, "zero axis")
    z = z/np.linalg.norm(z)
    x = c-o - np.dot(c-o, z)*z
    require(np.linalg.norm(x) > 1e-9, "undefined azimuth")
    x = x/np.linalg.norm(x)
    v = (centers[mask]-o) @ np.column_stack((x, np.cross(z, x), z))
    norms = np.linalg.norm(v, axis=1)
    require(np.all(norms > 0), "undefined direction")
    v /= norms[:, None]
    # Resolve exact sector boundaries consistently after a rigid transform.
    v = np.round(v, 12)
    sectors = 4*np.searchsorted([-.5, 0., .5], v[:, 2], side="right")
    sectors += 2*(v[:, 1] < 0).astype(int)+(v[:, 0] < 0).astype(int)
    return [summary(area[mask], potential[mask], sectors == i) for i in range(16)]


def persistence(faces, values, sign):
    """Lower-star H0 on the mesh graph, elder rule, index breaks ties."""
    level = sign*values
    adj = [set() for _ in level]
    for i, j, k in faces.tolist():
        adj[i].update((j, k))
        adj[j].update((i, k))
        adj[k].update((i, j))
    parent = [-1]*len(level)

    def root(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    bars = []
    for i in np.argsort(level, kind="stable").tolist():
        parent[i] = i
        for j in adj[i]:
            if parent[j] == -1:
                continue
            a, b = root(i), root(j)
            if a == b:
                continue
            if (level[a], a) > (level[b], b):
                a, b = b, a
            parent[b] = a
            if level[i] > level[b]:
                bars.append(dict(vertex=b, birth=float(values[b]), merge=float(values[i]),
                                 lifetime=float(level[i]-level[b])))
    return dict(essential=[i for i, k in enumerate(parent) if i == k],
                finite=sorted(bars, key=lambda x: (-x["lifetime"], x["vertex"])))


def hydroxyls(symbols, bonds):
    adj = [set() for _ in symbols]
    for i, j, order in bonds:
        require(0 <= i < j < len(symbols) and order in (1, 2, 3), "bond")
        adj[i].add(j)
        adj[j].add(i)
    for i, s in enumerate(symbols):
        if s == "O" and sorted(symbols[j] for j in adj[i]) == ["C", "H"]:
            yield (i, next(j for j in adj[i] if symbols[j] == "H"),
                   next(j for j in adj[i] if symbols[j] == "C"))


def inspect_mesh(record, mesh):
    g = record["geometry"]
    require(record["schema"] == "espmap.record/1" and record["input"]["structure_verified"] is True
            and all(record["validity"][k] is True for k in ("input", "surface", "electronic", "sites"))
            and record["validity"] == study.read(str(mesh["validity"]))
            and not study.read(str(mesh["surface_problems"])) and not record["results"]["surface"]["problems"]
            and not record["results"]["electronic"]["problems"], "invalid record")
    require(str(mesh["units"]) == "coords, verts: bohr; V, vlim: kcal/mol"
            and str(mesh["analysis_key"]) == record["analysis_key"] == record_key(record["key_fields"]["analysis"])
            and str(mesh["geometry_sha1"]) == g["sha1"] and mesh["symbols"].tolist() == g["symbols"],
            "pair mismatch")
    p, f, v, xyz = mesh["verts"]*BOHR, mesh["faces"], mesh["V"], mesh["coords"]*BOHR
    symbols = g["symbols"]
    require(len(p) == record["results"]["n_verts"] and p.shape == (len(v), 3) and v.ndim == 1
            and xyz.shape == (len(symbols), 3) and np.allclose(xyz, g["xyz_angstrom"], rtol=0, atol=1e-8)
            and np.isfinite(p).all() and np.isfinite(v).all() and f.ndim == 2 and f.shape[1] == 3
            and len(f) and f.dtype.kind in "iu" and f.min() >= 0 and f.max() < len(p), "mesh drift")
    centers, area, field, owners = triangle_data(p, f, v, xyz, symbols)
    for r in study.RULES:
        stored = mesh["tri_atom_"+r]
        require(stored.dtype.kind in "iu" and np.array_equal(owners[r], stored), "ownership drift")
    sites = record["sites"]
    require([a["index"] for a in sites["atoms"]] == list(range(len(symbols))) and
            all(x["element"] == symbols[i] for i, x in enumerate(sites["atoms"])), "atom order")

    def group(ids, expected=None):
        require(ids and len(set(ids)) == len(ids) and
                all(type(i) is int and 0 <= i < len(symbols) for i in ids), "invalid site")
        masks = {r: np.isin(owners[r], ids) for r in study.RULES}
        out = dict(atoms=ids, overlap=split(area, field, masks[A], masks[B]))
        for r, mask in masks.items():
            x = out[r] = summary(area, field, mask)
            if expected is not None:
                y = expected[r]
                mean = y["V_area_mean_kcal_mol"]
                require(abs(x["area"]-study.number(y["area_A2"])) < 1e-8 and
                        ((mean is None and x["mean"] is None) or
                         (mean is not None and x["mean"] is not None and
                          abs(x["mean"]-study.number(mean)) < 1e-8)), "site replay drift")
        return out

    atoms = [group([i], x) for i, x in enumerate(sites["atoms"])]
    rows = [dict(label=x["label"], **group(x["atoms"], x)) for x in sites["reaction_sites"]]
    oh = []
    for frame in hydroxyls(symbols, g["bonds"]):
        o, h, c = frame
        combined = group([o, h])
        bins = {r: direction(centers, area, field, np.isin(owners[r], [o, h]), xyz, frame)
                for r in study.RULES}
        oh.append(dict(frame=frame, oxygen=atoms[o], hydrogen=atoms[h], combined=combined, sectors=bins))
    for item in oh:
        for r in study.RULES:
            for k in ("area", "integral"):
                require(abs(sum(b[k] for b in item["sectors"][r])-item["combined"][r][k]) < 1e-8,
                        "sector conservation")
    # Rebuild under one proper rigid motion and a simultaneous index reversal.
    rotation = np.array([[0., 1., 0.], [0., 0., 1.], [1., 0., 0.]])
    def moved(x):
        return x[::-1] @ rotation + [2., -3., .75]

    centers2, area2, field2, owners2 = triangle_data(moved(p), len(p)-1-f[::-1], v[::-1],
                                                     moved(xyz), symbols[::-1])
    require(np.allclose(area2[::-1], area, atol=1e-12, rtol=0) and
            np.array_equal(field2[::-1], field) and
            all(np.array_equal(len(xyz)-1-owners2[r][::-1], owners[r]) for r in study.RULES),
            "rigid motion or indexing drift")
    for x in oh:
        frame = [len(xyz)-1-i for i in x["frame"]]
        for r in study.RULES:
            bins = direction(centers2, area2, field2, np.isin(owners2[r], frame[:2]), moved(xyz), frame)
            require(all(abs(y[k]-z[k]) < 1e-8 for y, z in zip(bins, x["sectors"][r])
                        for k in ("area", "integral")), "angular drift")
    return dict(schema="espmap.mesh-review/1", claims_allowed=False, invariant=True,
                symbols=symbols, bonds=g["bonds"],
                analysis_key=record["analysis_key"], sites=rows, hydroxyls=oh,
                minima=persistence(f, v, 1), maxima=persistence(f, v, -1))


def replay(record_path, record_pin, mesh_path, mesh_pin):
    data, raw = record_path.read_bytes(), mesh_path.read_bytes()
    require(study.digest(data) == record_pin and study.digest(raw) == mesh_pin, "input pin mismatch")
    with np.load(BytesIO(raw), allow_pickle=False) as mesh:
        return dict(inputs=[record_pin, mesh_pin], **inspect_mesh(study.read(data), mesh))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("record", "record_pin", "mesh", "mesh_pin", "out"):
        parser.add_argument(key, type=str if key.endswith("pin") else Path)
    args = parser.parse_args()
    result = replay(args.record, args.record_pin, args.mesh, args.mesh_pin)
    with args.out.open("xb") as handle:
        handle.write(study.stable(result))
