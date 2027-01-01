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

## Surface audit preview

From the repository root with the package installed, run the following
on saved records only. The output schema is `espmap.surface-audit/1`.

```sh
D=fixtures/records/Z3Z13-18OAc
python -m espmap.surface_audit \
  --pair "${D}_extended.json" "${D}_extended.npz" \
  --pair "${D}_folded.json" "${D}_folded.npz" \
  --site "head O" --tolerance .005 --cap 2
```

Append `--html > audit.html` for an offline interactive report.
Expand the depth rows to compare the uncertainty bars for the two
rules. The central line is zero, with a shared symmetric scale and
a minimum mark width for zero-width intervals. Read the printed
endpoints for precision. JSON includes the full first-pair report.
Use `--synthetic` for constructed controls.

- **Site intervals.** The first two records define B minus A. Starting
  at depth zero, subdivide unresolved boundary cells on the saved faces
  until both rule-specific integration bounds meet the positive absolute
  tolerance in kcal/mol or the depth cap (0–4) is reached. Each level
  replays from the original mesh. The endpoints are contrast ± the sum
  of the two numerical bounds. Inspect the stop reason and missing
  evidence before interpreting them. These are neither confidence
  intervals nor bounds on the underlying electronic calculation.
- **Coverage.** Missing evidence retains the reasons from the paired
  report. Additional records contribute to the conformer distance
  matrix only. They cannot measure within-side variation for the first
  pair, substitute for method variants or establish ensemble convergence.
- **Surface fingerprint.** Add one `--pair JSON NPZ` per distinct geometry
  of the same mapped ligand and protocol. After record and mesh validation,
  the whole-surface calculation uses only triangles and potential values.
  Fingerprints include total area in Å², area-weighted mean, fraction of
  area with negative face mean and weighted 5th/50th/95th percentiles.
  Each triangle contributes its vertex-average potential with its area
  as weight. The sign fraction and quantiles approximate the continuous
  field by face means. Zero-area faces have no weight.
- **Comparison.** The symmetric matrix is the 1D Wasserstein distance
  in kcal/mol between normalized face-mean distributions in input order.
  It ignores atom ownership, total area and spatial arrangement. Different
  spatial patterns may have zero distance. No alignment, atom attribution,
  conformer population weighting or cross-ligand correspondence is inferred.
- **Reproducibility.** SciPy distances are checked against a pooled
  cumulative-mass calculation. With optional Trimesh installed, append
  `--benchmark` to compare every triangle area and the weighted mean
  against Trimesh with processing disabled. JSON reports its version
  and maximum face-area discrepancy. This tests geometry arithmetic on
  the same saved field. It cannot validate the field across solvers.

## Uncertainty stress test

Run from the checkout. The result is a separate `espmap.uq/1` JSON report.

```sh
D=fixtures/records/Z3Z13-18OAc
python -m espmap.uq \
  --pair "${D}_extended.json" "${D}_extended.npz" \
  --pair "${D}_folded.json" "${D}_folded.npz" \
  --site "head O" --depth 2 --hydrogen 1.15 --archive bench
```

Use `--synthetic` for constructed tests. Evidence labels in the embedded
baseline describe only its inputs. Alternative rules are sensitivity
calculations. All results are descriptive and cannot authorize resolution.

### Reading the report

1. **RADII.** Compare nearest nucleus and radius-scaled assignment.
   The latter uses 1.20 Å for H and a 1.09 Å alternative motivated by
   [Rowland and Taylor as discussed by Mantina et al.](https://doi.org/10.1021/jp8111556).
   Only H changes. Repeat `--hydrogen` for additional samples between
   0.9 and 1.5 Å. This input range is a software limit. Opposite-sign
   neighbors flag sampled intervals strictly on opposite sides of zero.
   No interpolation, monotonicity or continuous-radius guarantee is assumed.
2. **GRID.** The optional hash-checked archive supplies three spacings
   (0.26, 0.20 and 0.16 bohr). Reversal and growing correction flags can
   overlap. Fit a diagnostic limit only for decreasing, same-sign
   corrections consistent with a single power law of order 0.5–4.
   Three points cannot validate that model. See the
   [grid convergence guidance](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html).
3. **EXACT.** For sorted vertex potentials a < b < c, the area CDF between
   a and b is (t−a)²/((b−a)(c−a)). Above b use one minus the corresponding
   upper cap. Repeated knots use linear derivative jumps or point masses.
   Integrate the absolute difference of normalized CDFs between knots,
   splitting at roots. Check endpoint closure and the signed mean identity.
   This integrates the piecewise-linear model analytically up to floating
   point error. It does not bound error in the source field. Negative
   fractions exclude exact zeros. Face-mean comparators remain visible.
4. **ADVERSARY.** With independent additive errors of magnitude at most
   ε on each site mean, B−A can move by 2ε. The reported offsets bring
   the nearest sampled interval edge to zero. This is a mathematical
   sensitivity threshold. It need not be a realizable electronic change.
5. **COV.** Give each tested convention equal weight. Compare the SD of
   paired differences with the zero-covariance SD and the bounds
   |SD(A)−SD(B)| to SD(A)+SD(B). These depend on the sampled conventions
   and are not physical probabilities or additional errors to add.
6. **CAL.** Hold out a whole molecule. Center each interval on its 0.20
   value and use the largest absolute 0.16 minus 0.20 discrepancy from
   the other molecules as half-width. Check against 0.16. Report hits,
   width and worst discrepancy by molecule. This small, clustered replay
   has no nominal coverage guarantee. The finer grid is a proxy, not ground
   truth. See [Pernot on uncertainty validation](https://pubmed.ncbi.nlm.nih.gov/36243522/).
7. **IDENTIFY.** Report the hull of sampled integration intervals and a
   lower bound on their spread. Missing support suppresses the hull.
   A gap in the hull need not be attainable. Atom-specific causal attribution
   and predictive reliability remain UNDERIDENTIFIED and INSUFFICIENT_EVIDENCE.
8. **REPORT.** NUMERICALLY_CONVERGED means every sampled integration
   bound meets `--tolerance` (default 0.005 kcal/mol). DIRECTION_STABLE
   requires the hull to exclude zero. CONVENTION_SENSITIVE means even
   the minimum spread exceeds `--material` (default 0.01 kcal/mol).
   Both defaults are illustrative screening choices. Neither establishes
   chemical significance. No grid control transfers to a new molecule.

## Symmetry audit on saved controls

From the repository root run

```sh
python -m espmap.symmetry --archive bench --tolerance 0.01 --synthetic
```

The JSON document `espmap.symmetry/1` is descriptive. Omit `--synthetic`
for the table replay alone. The reader checks the SHA-256 of
`bench/site_partition.jsonl`. The two equivalence groups come from
the geometry constructions in `bench/site_partition.py`: nitrite O1/O2
and the six benzene C sites with attached hydrogens. No symmetry is
inferred for arbitrary ligands, conformers or asymmetric environments.

### Reading the saved results

- **ORBIT and DECOMP.** For each rule and grid, retain the labeled
  site means, areas, equal-site mean M, area-pooled mean and signed
  residuals Vᵢ−M. Only the equal-site mean defines the decomposition.
  Each site correction equals the shared change in M plus the change
  in its residual. The two oxygen residuals are equal and opposite.
- **BOUND.** If the ideal sites share a common value, at least one
  absolute discrepancy is at least half the observed range. This follows
  from the triangle inequality on the maximum and minimum. The floor
  does not locate the error, bound it above, or detect a common bias.
  It includes any symmetry loss upstream of the surface measurement.
- **CANCEL and REPORT.** The cancelled fraction is one minus the
  absolute net correction divided by the sum of absolute component
  changes (zero when both vanish). A cancellation warning requires
  a net change within tolerance and a component outside it. Other
  warnings flag a growing range, a floor above tolerance or a reversed
  pair ordering. The default 0.01 kcal/mol is an illustrative screening
  threshold. Absence of a warning does not establish convergence.
- **CAL.** For each adjacent spacing pair and pooled or individual rule,
  the largest absolute change among other molecules sets a held-out
  half-width. Report all failed rows, distinct site labels and whether
  every row for that molecule fits. Only the four original grid molecules
  enter these folds. Benzene is a separate control. A unique global
  maximum must miss under this procedure. Treat the result as a stress
  diagnostic with dependent rows, never a predictive coverage estimate.

### Synthetic controls

PHASE shifts the laboratory grid by i/16 of a cell along x for i=0…15.
ROTATE uses seven orientations about z at zero phase. One arm transforms
the existing vertices and sites together with their scalar labels held
fixed. The other resamples the rotated analytic shape on the laboratory
grid and reconstructs triangles with marching cubes. Both use a symmetric
ellipsoid and a symmetric sum of Gaussians at two spacings, with the same
centroid ownership rules as the site measurements. The scalar is the
body-frame y coordinate **in Å**, invariant under swapping the two
oxygen positions. Read these gaps only within the synthetic control.
They test whether sampling can break symmetry and cannot determine the
physical origin or size of a nitrite error. No electronic field is generated.

## Fractional ownership preview

Run the experimental reader on an existing record and its matching mesh.
The nitrite fixture has labels O2 and O3. It differs from the symmetric
grid archive and its N–O lengths differ slightly. Do not equalize these sites.

```sh
D=fixtures/records/nitrite
python -m espmap.fractional --saved "$D.json" "$D.npz" --site O2 --depth 2 --benchmark
python -m espmap.fractional --controls
```

### Saved fields and migration

The separate `espmap.fractional/1` JSON document retains the original
record and mesh digests. It reuses the existing site reader's validation,
including atom ownership, moments and geometry. Each rule reports the
stored centroid mean, depth-zero fractional preview and refined mean.
Area is in Å² and potential in kcal/mol. Missing support yields nulls.

The preview uses bounded batches of faces. A single cutting plane isolates
one vertex. Products of the two edge interpolation fractions give that
corner's area fraction. Its integrated potential is its area times the
mean of its three interpolated vertex values. Use the complement for the
other side and polygon clipping for multiple competing cuts. Aggregate
area and integral over the selected atoms before division.

For nearest nucleus, squared distance differences are affine, so the
cuts are exact on a fixed linear triangle apart from roundoff. For
radius-scaled ownership the preview linearizes the differences. Use
the refined result with its own integration interval. The existing
quadrature encloses curved boundaries using inner and outer cells from
a bound on squared-distance interpolation error. Depth 0 through 4
subdivides unresolved regions. Null intervals mean insufficient support.
The interval covers only integration on the saved linear field. It
excludes roundoff, mesh construction and electronic-model errors.

Optional benchmarking records elapsed seconds and peak Python-traced
allocations in bytes, separately for centroid ownership, the selected
fractional calculation and the entire validation and refinement call.
Those operations have different scopes. These single-run measurements
include tracing overhead and do not measure process RSS.

Centroid records, analysis keys, the numerical contract and comparison
decisions remain unchanged. Never substitute a preview for a registered
measurement. Promoting fractional ownership would require a separate
numerical contract, independently regenerated fixtures, explicit key
separation and release review. This preview performs no migration.

### Synthetic controls

The `espmap.fractional-controls/1` report preserves per-sample gaps.
The two method columns are centroid and depth-zero fractional preview.
Every scalar here is in Å. No electrostatic fields are computed.

- Phase and rotation controls repeat the symmetric body-y tests above
  on identical triangles for both methods. The target gap is zero.
- For signal recovery, sample a sphere and a spheroid of revolution
  with axial radius R = 2.4 Å and transverse radius b = 2.4 or 1.9 Å.
  The scalar x²/R + 0.001x deliberately breaks symmetry. Outer sites
  are at ±1.2 Å on the x-axis. The central site is at zero.
- Solve the continuous cap boundary by equating the weighted squared
  distances on the analytic surface. Integrate each cap independently
  over axial position with area weight proportional to
  sqrt(1 + (b²/R² − 1)(x/R)²). The nearest-nucleus sphere has exact
  means 1.0485 and 1.0515 Å. The independent target includes curvature
  and therefore tests more than integration on the sampled mesh.
- Score signed-gap RMSE, wrong signs (including ties) and shared-mean
  RMSE over 16 grid phases at each spacing. Small gap alone is not
  an accuracy criterion. These deterministic controls do not estimate
  a chemical error rate.

## Real-mesh qualification benchmark

From the checkout with ESPMap installed, run

```sh
python -m bench.real_mesh
python -m bench.real_mesh --rebuild --adaptive
```

The first command compares the fractional preview against the checked-in
[reference values](../bench/real_reference.json). The second also requires
a C++17 compiler named `c++`. It builds the [independent sampler](../bench/real_reference.cpp)
in a temporary directory and verifies every reference mean to 1e-7 kcal/mol.
Neither command writes to the fixtures or updates the reference file.

### What is compared

- **REAL-REF / ALL.** Verify the raw JSON and NPZ hashes for six meshes.
  At each depth the C++ program assigns the centroid by direct distance
  or radius-scaled distance. It recursively quarters faces and uses the
  triangle inequality to skip regions with a certain winner. Areas and
  linear potential moments accumulate by atom before reporting overlapping
  sites. Depth zero must recover the stored centroid means. Depths 4, 6
  and 8 are finite approximations on the same mesh, not exact values.
  The reference shares the input geometry, radii and face areas but
  uses no fractional clipping.
- **REAL-FAIL / CURVE.** The extended C18 C17-H scaled preview is a known
  regression against centroid. Keep it in the panel. The optional adaptive
  replay selects scaled losses and preview discrepancies above 0.005
  kcal/mol using depth 8. This is retrospective triage only. Once selected,
  the stopping rule uses only integration bounds (target 0.003, cap 3).
  The trace retains the original bound and a centered bound. Subtracting
  the estimated mean makes the estimated residual integral zero. On each
  parent face the maximum absolute vertex residual bounds the absolute
  residual anywhere on its linear field. Multiply by the uncertain area,
  sum, and divide by the estimated area minus total uncertain area. Take
  the smaller valid bound. These bounds exclude roundoff and errors in the
  mesh or electronic field. An exhausted cap stays visible.
- **REAL-RANK / MACRO.** Compare folded minus extended site contrasts by
  label within each rule. Count sign mismatches and all pair order changes,
  including ties. The pooled RMSE weights each site-rule row equally.
  The macro RMSE averages squared errors within each molecular identity,
  weights the five identities equally and takes the square root. Both
  C18 geometries belong to one identity. The report also excludes C18 or
  the overlapping acetyl group in separate sensitivity checks. Counts do
  not represent independent experiments.
- **REAL-COST.** Timings are single wall-clock observations on the local
  CPU. Preview time covers batched all-atom integration. Rebuild times
  include native file transfer and process launch, excluding compilation.
  Refinement time is per selected site and depth. For the preview only,
  faces are skipped for an atom if one competitor strictly beats it at
  all three vertices. This affine test must not prune curved cells.
- **REAL-CONTRACT.** Keep the default on hold. Require clean pin and
  conservation checks, independent native replay, lower per-mesh and
  molecule-balanced RMSE, review of every loss and rank change, and
  independent evidence on additional chemical systems before considering
  promotion. A new contract, new fixtures and separate approval are still
  required. No numerical regression result establishes chemical accuracy.

## CURVE qualification on the saved surfaces

Run `python -m bench.curve` from the checkout with ESPMap installed. This
offline diagnostic uses the REAL pins and emits JSON to stdout. It neither
regenerates fixtures nor changes the measurement contract. Means and errors
use kcal/mol, areas use square angstroms, and moments multiply those units.

### Where does the error come from?

**CURVE-PAIR and CURVE-CANCEL** sample each mixed parent triangle of the
extended C17-H site at depth 8. At the same child centroids compare the
parent centroid owner, the owner from affine interpolation of squared
scores and the direct scaled-distance owner, in that order. The diagnostic
uses zero-based fixture indices. Each transfer across the site boundary
contributes (signed moment minus direct mean times signed area) divided by
the preview area. Face residuals use the corresponding method's area.
Cancellation is one minus absolute net error divided by the sum of absolute
face errors, undefined when that sum is zero. Both decompositions must close.
These matched samples approximate the affine integral. The budget
experiment instead clips its affine polygons directly.

**CURVE-EXACT** independently integrates the two-contender case with unequal
radii. Completing the square gives a sphere whose intersection with the
face plane bounds a disk. Split oriented triangle edges at circle crossings
and sum triangle and sector areas and first moments. Take the complement
for the outside owner. The report compares these floating-point analytic
integrals with finite direct samples only on eligible faces. Multi-atom
junctions still require refinement.

### Can we prioritize refinement without the reference?

**CURVE-BIAS and CURVE-SELECT** use the identity that interpolating squared
distance overestimates it by the barycentric variance of the vertices.
For each atom multiply by its inverse squared radius. Subtract the
triangle-average bias (sum of squared edge lengths divided by twelve,
times that weight) from all three vertex scores. Rank by the absolute
change in the potential moment centered at the preview site mean after
combining all site atoms. This predicts leverage, with no guarantee of
improvement. The separately reported centered bound covers integration
on the saved linear field only.

**CURVE-BUDGET** excludes faces whose contenders all belong to the same
side of the site boundary and keeps positive uncertainty shells. This
removes internal transfers that could consume an atom-level budget.
At each budget, round up per site and compare matched parent counts
for the bias predictor, shell times maximum absolute centered potential,
and largest area. Ties follow face order. All methods share a depth-two
cache built after ranking. Counts include repeated faces across sites and
measure simulated allocation, not elapsed time. Zero-budget sites retain
their preview. Selection hashes cover ordered little-endian int64 face IDs.

**CURVE-TRANSFER** evaluates all radius-scaled reaction sites. For each
held-out identity, choose a method on the other identities by equal-weight
mean squared error. Both C18 conformers stay in one fold. A tie selects
the first method in the listed order. The budgets are fixed separately.
This is retrospective reuse of a small panel that informed development.
The paired nearest-nucleus rule is an equal-weight control in tests.

**CURVE-GATE** checks preview agreement, direct replay, analytic controls,
matched counts, balanced improvement and full-budget convergence. Every
partial-budget loss against the depth-eight reference remains visible.
The above_drift flag compares the loss with twice the absolute depth-six
to depth-eight change, a sensitivity check without statistical coverage.
The regression count is per site and budget. Keep promotion on hold pending
review of individual losses, independent replication and new chemistry.
