"""Boundary integration on stored piecewise-linear surface meshes."""
import numpy as np
from espmap.replay import require


def polygon(scores, values, atom, offset):
    """Clip the barycentric reference triangle by affine pairwise inequalities."""
    d = scores[:, atom, None] - scores + offset
    d[:, atom] = 0
    if np.any(d.min(axis=0) > 0) or (np.all(offset == 0) and np.any(np.all(d[:, :atom] == 0, axis=0))):
        return 0., 0.
    poly = list(np.eye(3))
    for j in np.flatnonzero(d.max(axis=0) > 0):
        out = []
        q, y = poly[-1], poly[-1] @ d[:, j]
        for p in poly:
            x = p @ d[:, j]
            if (x <= 0) != (y <= 0):
                out.append((x*q-y*p)/(x-y))
            if x <= 0:
                out.append(p)
            q, y = p, x
        if len(out) < 3:
            return 0., 0.
        poly = out
    a = poly[0]
    area = integral = 0.
    for b, c in zip(poly[1:-1], poly[2:]):
        frac = abs((b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0]))
        area += frac
        integral += frac*((a+b+c) @ values)/3
    return area, integral


def clipped(scores, values, atom, inverse, spread):
    # True difference = affine difference - (inverse_i-inverse_j)*variance.
    # Variance lies in [0, spread]. The unshifted cell is sandwiched too.
    shift = (inverse-inverse[atom])*spread
    fraction, integral = polygon(scores, values, atom, 0.)
    if not np.any(shift):
        return fraction, integral, 0.
    inner = polygon(scores, values, atom, np.maximum(shift, 0.))[0]
    outer = polygon(scores, values, atom, np.minimum(shift, 0.))[0]
    require(inner <= fraction+1e-10 and fraction <= outer+1e-10, "cell enclosure")
    return fraction, integral, max(0., outer-inner)


def children(tri):
    a, b, c = tri[:, 0], tri[:, 1], tri[:, 2]
    ab, bc, ca = (a+b)/2, (b+c)/2, (c+a)/2
    return np.concatenate([np.stack(t, axis=1) for t in
                           ((a, ab, ca), (ab, b, bc), (ca, bc, c), (ab, bc, ca))])


def integrate(points, faces, potential, xyz, inverse, ids, depth):
    """Keep per-parent-face contributions. Refine only unresolved selected cells."""
    require(type(depth) is int and 0 <= depth <= 6, "depth must be 0..6")
    require(ids and len(set(ids)) == len(ids) and all(type(i) is int and 0 <= i < len(xyz)
                                                     for i in ids), "invalid indices")
    require(np.all(np.isfinite(inverse)) and np.all(inverse > 0), "invalid radii")
    # Columns are area, integral, uncertain area and uncertain absolute integral.
    acc = np.zeros((len(ids), len(faces), 4))
    tri = np.column_stack([points, potential])[faces]
    areas = np.linalg.norm(np.cross(tri[:, 1, :3]-tri[:, 0, :3],
                                    tri[:, 2, :3]-tri[:, 0, :3]), axis=1)/2
    parent = np.arange(len(faces))
    levels = []
    selected = np.isin(np.arange(len(xyz)), ids)
    for level in range(depth+1):
        pending = []
        sample = np.zeros(2)
        correction = np.zeros(2)
        for start in range(0, len(tri), 1024):
            part = tri[start:start+1024]
            src = parent[start:start+1024]
            area = areas[src]/4**level
            p, v = part[:, :, :3], part[:, :, 3]
            centroid = p.mean(axis=1)
            owner = (((centroid[:, None]-xyz)**2).sum(axis=2)*inverse).argmin(axis=1)
            scores = ((p[:, :, None]-xyz)**2).sum(axis=3)*inverse
            # sum_{i<j} lambda_i lambda_j <= 1/3 for three barycentric weights.
            spread = ((p-np.roll(p, 1, axis=1))**2).sum(axis=2).max(axis=1)/3
            ref = scores[np.arange(len(part)), :, owner]
            upper = (ref[:, :, None]-scores).max(axis=1) + spread[:, None]*np.maximum(
                inverse[None, :]-inverse[owner, None], 0.)
            # An outside winner only needs to beat the selected atoms.
            upper[np.arange(len(part)), owner] = -np.inf
            fixed = np.where(selected[owner], upper.max(axis=1), upper[:, ids].max(axis=1)) < -1e-12
            mean = v.mean(axis=1)
            for j, atom in enumerate(ids):
                mask = (owner == atom) & fixed
                np.add.at(acc[j, :, 0], src[mask], area[mask])
                np.add.at(acc[j, :, 1], src[mask], (area*mean)[mask])
            unknown = np.flatnonzero(~fixed)
            pending.append(unknown+start)
            inside = (~fixed) & selected[owner]
            sample += [area[inside].sum(), (area*mean)[inside].sum()]
            if level == depth:
                for k in unknown:
                    for j, atom in enumerate(ids):
                        if atom != owner[k] and upper[k, atom] < -1e-12:
                            continue
                        frac, integral, shell = clipped(scores[k], v[k], atom, inverse, spread[k])
                        correction += area[k]*np.array([frac, integral])
                        acc[j, src[k]] += area[k]*np.array(
                            [frac, integral, shell, shell*max(abs(v[k]))])
        idx = np.concatenate(pending) if pending else np.array([], dtype=int)
        sample += acc[:, :, :2].sum(axis=(0, 1))-correction
        levels.append(dict(depth=level, unresolved=len(idx),
                           midpoint_mean=float(sample[1]/sample[0]) if sample[0] > 1e-12 else None))
        if level < depth:
            tri = children(tri[idx])
            parent = np.tile(parent[idx], 4)
    require(np.all(acc[:, :, 0].sum(axis=0) <= areas+1e-9), "area overcount")
    return acc, levels


def estimate(contributions):
    area, integral, shell, moment = map(float, contributions.sum(axis=0))
    mean = integral/area if area else None
    error = (moment+abs(mean)*shell)/(area-shell) if area > shell else None
    return dict(area=area, integral=integral, mean=mean, area_error_bound=shell,
                mean_error_bound=error)
