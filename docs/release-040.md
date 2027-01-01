# ESPMap 0.4.0 draft | Paired site sensitivity

Which way does a mapped site's mean potential move between two geometries,
and does that direction survive a change of measurement convention?
The [contract](../contracts/paired-uncertainty.json) covers one mapped
ligand, one saved record on each side and a single site per detailed report.
The output is a separate JSON document. Existing uncertainty, comparison,
record and ensemble readers and thresholds stay unchanged.

## Try the saved example

From the checkout with the package installed, run

```sh
D=fixtures/records/Z3Z13-18OAc
python -m espmap.paired_uncertainty "${D}_extended.json" "${D}_folded.json" \
  --site C1-H --meshes "${D}_extended.npz" "${D}_folded.npz" --archive bench
```

Append `--json` to obtain the underlying reports, including input digests,
settings and support. Omit the meshes for a quick partition check. Mesh
depth defaults to 1. The optional archive adds separate historical counts.
It cannot supply a missing perturbation.

### Screen every mapped site first

```sh
python -m espmap.paired_uncertainty "${D}_extended.json" "${D}_folded.json" --scan
```

The partition scan orders sites by the smaller absolute B-minus-A contrast
across the two rules. Read the direction column separately. A small
magnitude identifies a site worth checking for sensitivity. A reversal
can also have two large magnitudes. Missing support sorts last and has
no minimum. Use `--json` for the separate `espmap.partition-scan/1`
document with input hashes, counts and per-site evidence labels.

The scan uses only the two records. Follow up with `--site "head O"`
and both saved meshes to check the closest approach to zero in the C18
example. Repeat at depths 1 and 2 and compare the refined contrast with
its integration bound. This check is exploratory because the site was
selected from the scan. The bound covers integration on the fixed mesh
only. It does not establish a causal contribution from an atom.

### Notebook cell

Run from the repository root. This reads only saved records.

```python
from pathlib import Path
from espmap.paired_uncertainty import paired, table

root = Path("fixtures/records")
a, b = [(root / f"Z3Z13-18OAc_{name}.json").read_bytes()
        for name in ("extended", "folded")]
result = paired(a, b, "C1-H")
print(table(result))
assert all(row["resolved"] is False for row in result["baseline"].values())
```

## Evidence and limits

- The two records must pass same-ligand replay, with distinct geometries,
  matching protocol, ordered graph, site roster and source. Supply
  `--variant basis A2.json B2.json` for a paired intervention. Repeat with
  distinct axes. Each side must change only the specified settings under
  the existing uncertainty rules. Both sides must use the same new protocol.
  Geometry-source changes require new coordinates. Matching settings alone
  cannot establish that the new geometries preserve conformer identity.
- Only the exact pinned C18 records and corresponding mesh bytes qualify as
  measured controls. Use `--synthetic` to label an entire control run.
  Unpinned observations stay unverified. Unavailable axes have no change
  entry. A single geometry on either side cannot measure within-side spread.
- An optional `--comparison saved.json` checks the selected map-based
  compare/1 projection with the same name, resolved atom indices, ordered
  hashes, analysis key, default rule, partition and baseline quantities.
  Other sites, original map expressions and global extrema are outside
  that check. The report recomputes means from atomic areas. It never
  promotes a comparison or authenticates a file's origin.
- For each rule the contrast is B minus A. Partition compares nearest
  against radius-scaled. A sign change is a reversal, equality to zero a
  tie. If the refined integration interval includes zero, the direction
  is indeterminate. These describe direction only. They cannot establish
  ensemble resolution or chemical significance.
- Cancelled magnitude is |shift A| + |shift B| − |shift B − shift A|.
  The partition interaction is the change in contrast under the scaled
  rule minus that under nearest. The integration bound sums absolute
  numerical bounds over the contributing means. It covers only integration
  on the supplied mesh. An interaction smaller than this bound has
  uncertain sign. Shared inputs preclude treating these diagnostics as
  independent errors. No joint budget or confidence interval is inferred.
- Exposed atom indices and their intersection describe baseline support.
  A site can remain evaluable when some of its atoms lose surface.
  Even common support cannot identify an individual atom as the cause.

## Before release

1. Independently replay the saved controls, including the real RDKit
   comparison, verify the contract and run repository, mutation and fast
   test gates in a full environment.
2. Keep the live test inventory separate from the frozen 0.3.2 census
   and expected-failure digests. Review collection changes independently.
   Reconcile after the 0.3.2 release work. Stage package version, release
   registry, citation, codemeta and generated notebook pins together.
   Verify an installed wheel and the unchanged numerical contract.
3. Review scope and obtain separate release approval. This draft authorizes
   no new computations, pilot changes, production run, tag or publication.
