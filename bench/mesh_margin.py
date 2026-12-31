"""Conditional, fixed-mesh sensitivity. Three ordered inputs, no pilot edits."""
import argparse
from pathlib import Path

import numpy as np

if __package__:
    from . import mesh_review as mesh
else:
    import mesh_review as mesh

study, require = mesh.study, mesh.require
ROLES = ("singleton", "neighbor", "recovery")
BRANCHES = np.array([[2., -1., -1.], [0., -1., 1.]])


def certificate(means, errors, orientation=1, modes=(), epsilon=0.):
    """Worst directed margin over a box plus independent bounded mode amplitudes."""
    require(orientation in (-1, 1) and study.number(epsilon) >= 0, "orientation or tolerance")
    x = np.array([study.number(t) for t in means])
    e = np.array([study.number(t) for t in errors])
    require(x.shape == e.shape == (3,) and min(e) >= 0, "frame errors")
    basis = np.array([[study.number(t) for t in mode] for mode in modes]) if modes else np.empty((0, 3))
    require(basis.ndim == 2 and basis.shape[1] == 3, "mode shape")
    gradients = orientation*BRANCHES
    margins = gradients @ x
    losses = abs(gradients) @ e + abs(gradients @ basis.T).sum(axis=1)
    slopes = abs(gradients).sum(axis=1)
    worst = margins-losses-slopes*epsilon
    active = int(worst.argmin())
    g = gradients[active]
    shift = -np.sign(g)*(e+epsilon)-np.sign(g @ basis.T) @ basis
    require(abs(min(gradients @ (x+shift))-worst[active]) < 1e-9, "witness drift")
    s, n, r = x
    return dict(primary=float(s-n), recovery=float(s-r), margin=float(abs(s-n)-abs(s-r)),
                directed=float(min(margins)), branch_slacks=margins.tolist(),
                worst=float(min(worst)), witness_shift=shift.tolist(),
                strict_pass=bool(min(worst) > 1e-12),
                extra_uniform_radius_to_tie=float(max(0., min((margins-losses)/slopes))))


def cancellation(parts):
    net = sum(parts)
    gross = sum(abs(x) for x in parts)
    return dict(net=net, absolute_sum=gross, fraction=1-abs(net)/gross if gross else None)


def atom_terms(rows, weights):
    """General symmetric mixture identity, including a two-atom OH site."""
    results = []
    for j in (1, 2):
        terms = []
        for a, b in zip(rows[0]["atoms"], rows[j]["atoms"]):
            if a["mean"] is None or b["mean"] is None:
                return None
            p, q = a["area"]/rows[0]["refined"]["area"], b["area"]/rows[j]["refined"]["area"]
            terms.append([(p+q)*(a["mean"]-b["mean"])/2, (p-q)*(a["mean"]+b["mean"])/2])
        results.append(terms)
    by_atom = -np.tensordot(weights[1:], np.array(results), axes=1)
    # Individual area terms depend on the potential zero. Sum them before
    # taking absolute values so the primary cancellation statistic does not.
    grouped = [*by_atom[:, 0].tolist(), float(by_atom[:, 1].sum())]
    return dict(mean_and_area_by_atom=by_atom.tolist(), means_then_area_mix=grouped,
                cancellation=cancellation(grouped),
                offset_sensitive_split=cancellation(by_atom.ravel().tolist()))


def assess(reports, epsilon, modes=()):
    require(len(reports) == 3 and len({x["inputs"][0] for x in reports}) == 3
            and len({x["inputs"][1] for x in reports}) == 3, "distinct record and mesh inputs")
    first = reports[0]
    for x in reports:
        require(x["schema"] == "espmap.boundary/1" and x["claims_allowed"] is False and
                all(x[k] == first[k] for k in ("analysis_key", "bonds", "symbols", "atoms", "depth")),
                "incompatible frames")
    result = {}
    sign = 1 if first["rules"][mesh.A]["original"]["mean"] > reports[1]["rules"][mesh.A]["original"]["mean"] else -1
    for rule in study.RULES:
        rows = [x["rules"][rule] for x in reports]
        before = [x["original"]["mean"] for x in rows]
        after = [x["refined"]["mean"] for x in rows]
        errors = [x["refined"]["mean_error_bound"] for x in rows]
        require(None not in errors, "no positive lower area bound")
        for row in rows:
            require(len(row["atoms"]) == len(first["atoms"]) and
                    abs(sum(t["area"] for t in row["atoms"])-row["refined"]["area"]) < 1e-8 and
                    abs(sum(t["integral"] for t in row["atoms"])-row["refined"]["integral"]) < 1e-8,
                    "atom census or conservation")
        old = certificate(before, [0.]*3, sign)
        new = certificate(after, errors, sign, modes, epsilon)
        i, j = int(np.argmin(old["branch_slacks"])), int(np.argmin(new["branch_slacks"]))
        weights = sign*BRANCHES[i]
        impacts = [dict(role=role, face=t["face"], delta=float(w*t["delta"]))
                   for row, role, w in zip(rows, ROLES, weights) for t in row["changes"] if w]
        impacts.sort(key=lambda t: -abs(t["delta"]))
        skipped = sum(abs(float(w))*r["omitted_abs"] for w, r in zip(weights, rows))
        switch = new["directed"]-new["branch_slacks"][i]
        cancellation_report = cancellation([t["delta"] for t in impacts])
        require(abs(old["directed"]+cancellation_report["net"]+switch-new["directed"]) <= skipped+1e-8,
                "decision reconstruction")
        atoms = atom_terms(rows, sign*BRANCHES[j])
        if atoms is not None:
            require(abs(atoms["cancellation"]["net"]-new["directed"]) < 1e-8, "atom reconstruction")
        result[rule] = dict(original=old, refined=new, original_branch=i, refined_branch=j,
                            top_faces=impacts[:20], face_cancellation=cancellation_report,
                            skipped_abs_bound=skipped, branch_switch=switch, refined_atoms=atoms)
    return dict(schema="espmap.margin/1", claims_allowed=False, orientation=sign,
                epsilon=epsilon, modes=modes, rules=result,
                both_strict=all(x["refined"]["strict_pass"] for x in result.values()))


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for role in ROLES:
        cli.add_argument(role, type=Path)
        cli.add_argument(role+"_pin")
    cli.add_argument("--epsilon", type=float, required=True)
    cli.add_argument("--mode", type=float, nargs=3, action="append", default=[])
    args = cli.parse_args()
    inputs, pins = [], []
    for role in ROLES:
        raw = getattr(args, role).read_bytes()
        pins.append(study.digest(raw))
        require(pins[-1] == getattr(args, role+"_pin"), "boundary pin")
        inputs.append(study.read(raw))
    print(study.stable(dict(assess(inputs, args.epsilon, args.mode), inputs=pins)).decode())
