# Offline comparison of surface descriptors

These diagnostics apply only to the stored meshes and their linear interpolants.
They have no effect on any measurement, frozen verdict or release decision.
The output schema is `espmap.mesh-methods/1` with `claims_allowed=false`.
See [prior art](prior-art.md) for references and [endpoint analysis](mesh-attribution.md)
for role, indexing and input validation conventions.

## Replay

Use a new output outside the archive for each invocation. Run from repository root.

```sh
export PYTHONPATH="$PWD/src" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python bench/mesh_methods.py "$ARCHIVE_OUT"
python bench/mesh_methods.py "$PANEL_OUT" --panel "$INPUT" --pins "$PINS" \
  --pin "$PINS_SHA" --primary "$OXYGEN" --control "$OTHER_OXYGEN" --depth 2
```

The first command reads six named repository fixture pairs and records their
hashes. Use a trusted checkout. The second requires three independently
verified JSON/NPZ pairs in singleton, neighbor, recovery order. PINS is a
JSON object mapping those names to [JSON SHA256, NPZ SHA256]. PINS_SHA is
its separately trusted byte digest. Verify identity, stereochemistry, order,
site correspondence and the original file checksums externally. Fix both
oxygen indices before viewing results. Each method uses the same saved field.
No quantum calculation or extra potential samples are required.

## Interpret the comparison

- **HISTORICAL.** Replay the maximum of 1 minus distance divided by atomic
  radius (Multiwfn 3.7 manual §3.15) over all nuclei. Check every face
  against the radius-scaled assignment using the project's Bondi radii,
  centroid points and lowest-index tie rule. This tests formula equivalence
  under these inputs. No external executable parity is claimed.
- **KITAGAWA.** For each paired difference, multiply each atom's mean change
  by its average area fraction. Sum the products of fraction changes and
  average means as one composition term. Reconstruct the patch difference
  and cross-check against the earlier attribution code. Combine pairs using
  the reported weights. The signed margin branch is chosen separately for
  each method. Missing atom support gives null components.
- **NONSOURCE.** At the original vertices compute the bare nuclear terms
  Z/r in atomic units for the two selected nuclei and the rest. Subtract
  their sum from the saved total, then average the four fields over the
  same hard patch. The residual includes any reaction field present in the
  archive. Even with a solute-only convention it is a whole-system residual.
  Large signed terms can cancel. No atomic electron allocation, causal
  effect or interaction energy follows from these numbers. Hard components
  describe location and source columns describe an independent accounting
  of the same total. Never add the two decompositions.
- **CONDITION.** If a patch has area A and mean m, adding signed area b at
  value v shifts m by b(v−m)/(A+b) for A+b positive. The area derivative
  at zero is (v−m)/A. Report inverse area, maximum normalized face weight,
  effective count A²/sum(a²), and maximum absolute shift on deleting one
  face. Empty or non-deletable supports give null diagnostics where undefined.
- **FUZZY.** On each fixed outer patch use the O minus H distance difference
  divided by bond length. Iterate (3u−u³)/2 three times, then take (1−u)/2
  and its complement as weights. This Becke-inspired pair switch omits
  size corrections and other centers. Compare with hard attribution at
  exactly the same combined mean.
- **TOPOLOGY.** In each fixed patch take the edge-connected component of
  the highest or lowest face on its side of the patch mean, including ties.
  The first extremal face in archive order seeds the search. Seed indices
  refer to the positive-area patch subset. Report high and low means and
  their signed contrasts using the hard weights. The margin row here is
  a projection using those weights. The selected components may move
  between frames. This test still depends on the outer patch.
- **QUADRATURE.** Reuse [adaptive integration](mesh-boundary.md) with all
  atoms competing, including outside hydrogens. Refine unresolved cells
  and clip the linearized score boundaries. Depth 0–4 controls refinement.
  Report each atom, combined patch, unresolved counts, mean error bounds
  and worst directed margin. The latter is conditional on the fixed mesh
  and bounds the combined result only. Compare depths in separate outputs.
  This changes outer ownership as well as internal ownership, unlike the
  [fixed outer path](mesh-path.md).
- **TRANSFER.** For each atom compare the absolute change in hard mean
  between the two rules with the smaller effective face count. Retain all
  records and exclude missing pairs from Spearman ranks. Report pooled,
  per-record, element-specific and leave-one-record-out results. Repeated
  conformations and atoms within molecules are dependent. Treat these
  ranks as descriptive. They mix chemistries and protocols, so they cannot
  establish a universal support cutoff.

## Saved control check

On the six repository fixtures 110 of 140 atom records have both means.
All 30 missing pairs are carbon. The pooled rank correlation is about
−0.482 and stays negative leaving out any single record. Carbon alone
gives +0.207 (19 pairs), hydrogen +0.064 (81) and oxygen −0.393 (7).
Element composition and selective loss of support complicate interpretation.
The six fixtures do not provide a matched hydroxyl replication panel.
