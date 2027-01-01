"""Exploratory integration on saved surfaces. No density or potential evaluations."""
import argparse
from io import BytesIO
from pathlib import Path

import numpy as np
from espmap.constants import BOHR, BONDI

if __package__:
    from . import mesh_review as mesh
else:
    import mesh_review as mesh

study, require = mesh.study, mesh.require
A, B = study.RULES


from espmap.quadrature import children, clipped, estimate, integrate, polygon


def analyze(record, arrays, ids, depth):
    review = mesh.inspect_mesh(record, arrays)
    p, f, v, x = arrays["verts"]*BOHR, arrays["faces"], arrays["V"], arrays["coords"]*BOHR
    symbols = review["symbols"]
    _, area, field, owners = mesh.triangle_data(p, f, v, x, symbols)
    rules = {}
    for rule in study.RULES:
        inverse = np.ones(len(x)) if rule == A else np.array([1/BONDI[t]**2 for t in symbols])
        acc, levels = integrate(p, f, v, x, inverse, ids, depth)
        new = acc.sum(axis=0)
        result = estimate(new)
        old = mesh.summary(area, field, np.isin(owners[rule], ids))
        require(old["area"] > 0 and result["area"] > 0, "missing patch")
        before = area*np.isin(owners[rule], ids)
        # Exact additive contributions to (new mean - old mean).
        diff = (new[:, 1]-before*field-old["mean"]*(new[:, 0]-before))/result["area"]
        require(abs(diff.sum()-result["mean"]+old["mean"]) < 1e-8, "attribution drift")
        order = np.argsort(-abs(diff), kind="stable")
        rules[rule] = dict(original=old, refined=result, subdivision=levels,
                           atoms=[estimate(a) for a in acc],
                           changes=[dict(face=int(i), delta=float(diff[i])) for i in order if abs(diff[i]) > 1e-13],
                           omitted_abs=float(abs(diff[abs(diff) <= 1e-13]).sum()))
    return dict(schema="espmap.boundary/1", claims_allowed=False, depth=depth,
                symbols=symbols, bonds=review["bonds"], analysis_key=review["analysis_key"],
                atoms=ids, rules=rules)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("record", "record_pin", "mesh", "mesh_pin", "out"):
        parser.add_argument(key, type=str if key.endswith("pin") else Path)
    parser.add_argument("--atoms", nargs="+", type=int, required=True)
    parser.add_argument("--depth", type=int, default=3)
    args = parser.parse_args()
    raw, blob = args.record.read_bytes(), args.mesh.read_bytes()
    pins = [study.digest(raw), study.digest(blob)]
    require(pins == [args.record_pin, args.mesh_pin], "input pins")
    with np.load(BytesIO(blob), allow_pickle=False) as arrays:
        report = analyze(study.read(raw), arrays, args.atoms, args.depth)
    output = study.stable(dict(report, inputs=pins))
    with args.out.open("xb") as handle:
        handle.write(output)
    print(study.digest(output))
