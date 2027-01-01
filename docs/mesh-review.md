# Exploratory surface review

These offline tools read existing results. They do not run SCF, rebuild
density surfaces, change native measurements or change the frozen diagnostic.
Keep each new output in a separate review directory. Every report has
`claims_allowed=false`. Never use it to fill missing pilot rows.

## Replay and local analysis

Use a repository checkout with its test dependencies and set
`PYTHONPATH="$PWD/src"`. Supply the SHA-256 of each **file** from a separate
trusted receipt. Use the existing JSON and NPZ for the same calculation.

```sh
python bench/mesh_review.py "$JSON" "$JSON_SHA" "$NPZ" "$NPZ_SHA" "$OUT"
sha256sum "$OUT"
python bench/mesh_pair.py "$FIRST" "$FIRST_SHA" "$SECOND" "$SECOND_SHA"
```

The first command creates an exclusive output. The second Python command
writes a comparison to stdout using two review files and their digests.
Check chemical identity, stereochemistry, label correspondence and any
symmetry mappings independently before pairing. Matching elements and
indexed bonds are necessary but cannot prove a unique atom mapping.
Use isolated private output paths. Never derive trust by hashing an
unverified file and passing the result back as its own pin.

- **Replay.** Check units, paired keys, geometry, validity, atom order and
  triangle owners. Recompute squared centroid distances independently for
  both rules. Reintegrate each triangle using the mean of its vertex values
  and its area in square angstroms. Check all atom and reaction-site areas
  and means against the JSON within 1e-8 in their respective units. Null
  means remain null. A verified digest binds the file bytes, not the
  physical correctness of a density.
- **Partition.** On one mesh split the site into shared, nearest-only and
  scaled-only triangles. Report area Jaccard and integrated potential for
  each region. If C, L, R are the respective integrals and a, b are total
  site areas under each rule, the nearest-minus-scaled mean difference is
  C(1/a − 1/b) + L/a − R/b. The paired report differences these terms
  across frames. There is no assumed triangle correspondence across meshes.
- **Hydroxyl.** For each terminal C–O–H in the recorded bonds report
  separate atom contributions plus the combined patch. With oxygen mean
  O, hydrogen mean H and hydrogen area fraction w, the combined mean is
  (1−w)O + wH. First minus second equals (1−avg(w))ΔO + avg(w)ΔH +
  Δw avg(H−O), where avg denotes the midpoint. The decomposition is
  undefined if either atom is buried. Its terms describe changing surface
  averages and areas, not a causal separation of electronic effects.
- **Direction.** Frame indices are O, H, C. At O set z along O–H, x along
  the component of O–C perpendicular to z, and y along z cross x. Bin
  combined-patch centroids by unit direction. Sector number is 4 times the
  zero-based cosine bin (edges −1, −0.5, 0, 0.5, 1), plus 2 for negative y
  and 1 for negative x. Interior edges go to the higher bin after rounding
  to 12 decimals. Empty sectors have zero area and null mean. These
  directions follow the bond. They do not describe a fixed laboratory
  frame or predict approach geometries.
- **Persistence.** Compute connected components of sublevel sets of V and
  −V on the triangle graph. Merge younger components into older ones,
  using the vertex index for equal births. Return positive-length finite
  bars in kcal/mol and surviving vertices separately. Birth and merge
  values use the original V sign. Compare lifetimes, not tied vertex IDs.
  This is discrete H0, not continuous critical points or loop persistence.
- **Invariance.** Simultaneously cycle the coordinate axes, translate and
  reverse atom, vertex and triangle indexing. Require identical reindexed
  owners, triangle values and conserved areas and angular integrals.
  Exact ownership ties may refuse. This cannot bound rotation error in
  electronic quadrature or the Cartesian density grid.

## Finite-support sensitivity

```sh
python bench/mesh_bounds.py bounds "$SCENARIO" "$SCENARIO_SHA"
```

A synthetic input with corresponding array entries is

```json
{"support":["a","b"],"weights":[0.5,0.5],"radii":[0,0.1,1],"values":{"nearest_nucleus":[2,4],"radius_scaled":[1,3]}}
```

The radius limits half the L1 distance from the stated weights on the
listed support. Move mass from the least favorable value to the most
favorable until the budget is exhausted or that extreme is attained.
An exchange from any other pair cannot yield a larger change per unit
mass. Reverse the ordering for the lower bound. The output includes
witness weights. For paired partition disagreement apply this procedure
to pointwise differences with one common weight vector. For a site-ranking
contrast supply paired site differences as the input values within each
rule. These are deterministic scenarios conditional on known fixed values.
They cannot account for unobserved basins, establish equilibrium weights
or provide confidence intervals. Do not count repeat frames as independent
basins.

## External benchmark design

`bench/studies/external_design.json` specifies candidate sources, endpoints
and a proposed 280-molecule allocation. It contains no external data.
The 24/8/8 split per stratum is a design choice, not a power calculation.
Validate a JSON array of eligibility rows before examining outcomes.

```sh
python bench/mesh_bounds.py panel "$ROWS" "$ROWS_SHA"
```

Each row supplies string fields id, parent, scaffold, source, license,
stratum and split, plus integer charge. Use curated parent and scaffold
identifiers, including explicit grouping for acyclic compounds. All
conformers inherit their molecule's split. The checker enforces counts,
unique IDs, charge lanes and cross-split group isolation. Identity,
licensing, eligibility, assay compatibility and prior exposure need
independent review before design lock. No benchmark performance is claimed.
