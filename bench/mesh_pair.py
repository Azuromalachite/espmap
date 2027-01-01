"""Compare two independently pinned mesh reviews with the same mapped atom order."""
import argparse
from pathlib import Path

if __package__:
    from . import mesh_review as mesh
else:
    import mesh_review as mesh

study, require = mesh.study, mesh.require


def compare(first, second):
    for x in (first, second):
        require(x["schema"] == "espmap.mesh-review/1" and x["claims_allowed"] is False
                and x["invariant"] is True, "invalid review")
    require(all(first[k] == second[k] for k in ("analysis_key", "symbols", "bonds")),
            "method or atom order mismatch")
    require(first["inputs"] != second["inputs"], "duplicate input")
    a, b = first["hydroxyls"], second["hydroxyls"]
    require(a and [x["frame"] for x in a] == [x["frame"] for x in b], "OH census")
    pairs = []
    for x, y in zip(a, b):
        delta = {r: mesh.oh_change(x, y, r) for r in study.RULES}
        terms = [z["combined"]["overlap"]["nearest_minus_scaled_terms"] for z in (x, y)]
        partition = None
        if all(t is not None for t in terms):
            partition = {k: terms[0][k]-terms[1][k] for k in terms[0]}
            if all(v is not None for v in delta.values()):
                require(abs(sum(partition.values())-delta[mesh.A]["delta"]+delta[mesh.B]["delta"]) < 1e-8,
                        "partition contrast drift")
        pairs.append(dict(frame=x["frame"], first_minus_second=delta,
                          contrast_nearest_minus_scaled_terms=partition))
    return dict(claims_allowed=False, inputs=[first["inputs"], second["inputs"]], hydroxyls=pairs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("first", "first_pin", "second", "second_pin"):
        parser.add_argument(name, type=str if name.endswith("pin") else Path)
    args = parser.parse_args()
    inputs = [args.first.read_bytes(), args.second.read_bytes()]
    require([study.digest(x) for x in inputs] == [args.first_pin, args.second_pin], "review pin mismatch")
    print(study.stable(compare(*(study.read(x) for x in inputs))).decode())
