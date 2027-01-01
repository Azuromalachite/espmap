"""Finite-support TV sensitivity and prospective benchmark checks. Offline only."""
import argparse
from pathlib import Path

import numpy as np

if __package__:
    from . import study
else:
    import study

require = study.require


def envelope(values, weights, radius):
    """Sharp bounds over the probability simplex within TV radius of weights."""
    require(len(values) == len(weights) > 0 and 0 <= study.number(radius) <= 1, "panel or radius")
    x = np.array(list(map(study.number, values)), dtype=float)
    p = np.array(list(map(study.number, weights)), dtype=float)
    require(p.ndim == 1 and np.all(p >= 0) and abs(p.sum()-1.) < 1e-12, "weights")
    p /= p.sum()

    def solve(sign):
        order = np.argsort(sign*x, kind="stable")
        q = p.copy()
        target = order[-1]
        budget = min(radius, 1.-q[target])
        for donor in order[:-1]:
            if budget <= 0 or x[donor] == x[target]:
                break
            amount = min(q[donor], budget)
            q[donor] -= amount
            q[target] += amount
            budget -= amount
        require(abs(q.sum()-1.) < 1e-12 and np.min(q) >= 0 and
                np.abs(q-p).sum()/2 <= radius+1e-12, "infeasible witness")
        return dict(mean=float(q @ x), weights=q.tolist())

    return dict(center=float(p @ x), low=solve(-1), high=solve(1))


def sensitivity(plan):
    ids = plan["support"]
    require(isinstance(ids, list) and ids and all(isinstance(i, str) and i.strip() for i in ids)
            and len(set(ids)) == len(ids) and len(ids) == len(plan["weights"]), "support")
    require(set(plan["values"]) == set(study.RULES) and plan["radii"], "paired rules and radii")
    # Same distribution for the paired comparison. Optimize the difference directly.
    a, b = study.RULES
    series = dict(plan["values"])
    require(all(len(x) == len(ids) for x in series.values()), "value census")
    series["nearest_minus_scaled"] = [study.number(x)-study.number(y)
                                      for x, y in zip(series[a], series[b])]
    return dict(support=ids, scenarios=[dict(radius=r, bounds={
        k: envelope(x, plan["weights"], r) for k, x in series.items()}) for r in plan["radii"]])


def validate_panel(protocol, rows):
    """One row per molecule. Group scaffolds and parent families across all strata."""
    require(protocol["schema"] == "espmap.external-design/1" and
            protocol["status"] == "design_only", "benchmark design")
    seen, groups, counts = set(), {}, {}
    for row in rows:
        require(all(isinstance(row[k], str) and row[k].strip() for k in
                    ("id", "parent", "scaffold", "source", "license")), "identity or provenance")
        require(row["id"] not in seen, "duplicate molecule")
        seen.add(row["id"])
        lane, split = row["stratum"], row["split"]
        require(lane in protocol["strata"] and split in protocol["per_stratum"], "unknown cell")
        require(type(row["charge"]) is int and (row["charge"] != 0) == (lane == "ionic"),
                "charge lane")
        for k in ("parent", "scaffold"):
            key = (k, row[k].strip().casefold())
            require(groups.setdefault(key, split) == split, "split leakage")
        counts[lane, split] = counts.get((lane, split), 0)+1
    require(all(counts.get((k, s), 0) == n for k in protocol["strata"]
                for s, n in protocol["per_stratum"].items()), "panel census")
    return dict(molecules=len(seen), allocation_checked=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("bounds", "panel"))
    parser.add_argument("input", type=Path)
    parser.add_argument("pin")
    args = parser.parse_args()
    raw = args.input.read_bytes()
    require(study.digest(raw) == args.pin, "input pin")
    data = study.read(raw)
    if args.mode == "bounds":
        result = sensitivity(data)
    else:
        design = Path(__file__).with_name("studies").joinpath("external_design.json").read_bytes()
        result = dict(design_sha256=study.digest(design), **validate_panel(study.read(design), data))
    print(study.stable(dict(claims_allowed=False, input_sha256=args.pin, result=result)).decode())
