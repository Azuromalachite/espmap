# Continuous ownership on archived surface patches

This exploratory extension to [fixed endpoint attribution](mesh-attribution.md)
uses existing triangles and vertex values only. It leaves all measurement
contracts and decisions unchanged. Every report has `claims_allowed=false`.
An oxygen term describes a partition of the total surface field. It cannot
identify which atom generated that field.

## Replay

Use the same independently verified role pairs, pin file, SHA-256 digest and
zero-based site indices as in the endpoint analysis. Check chemical identity,
atom mapping and stereochemistry externally first. Use a fresh output path
outside the input directory. Keep the site and control fixed across all runs.

```sh
export PYTHONPATH="$PWD/src" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python bench/mesh_path.py "$INPUT" "$PINS" "$PINS_SHA" "$OUT" \
  --primary "$OXYGEN" --control "$OTHER_OXYGEN" --depth 2
python -m pytest -q tests/test_mesh_path.py
```

Depth defaults to 1. A depth of 2 reports levels 0, 1 and 2. Each input
pair is checked against its pins. The original endpoint analysis validates
the three frames and their common analysis key. The script checks combined
contrasts and available level-zero endpoints against that analysis and
rejects changes in the active margin branch. Preserve any failed replay.

## What the report checks

- **ATTR-PATH.** Fix each outer patch separately using native parent centroid
  ownership. Within it, minimize distance divided by Bondi radius raised to
  a common exponent from 0 to 1. The closest hydrogen suffices because all
  hydrogens have equal radii. The heavy atom gains a face at
  `log(d_heavy/d_H) / log(r_heavy/r_H)`. Check every distinct computed
  breakpoint, both endpoints and one midpoint per open interval. At equality
  the lower atom index wins. Computation uses floating point and rejects
  indistinguishable interval midpoints. No grid spacing parameter is needed.
- **ATTR-CERT.** For each pair use the difference of heavy means times
  the average heavy area fraction. Combine pairs using the signed weights
  from the endpoint decomposition. Inspect primary, recovery, between,
  within and the active margin branch separately. A positive or negative
  path range must clear zero by 1e-10 kcal/mol throughout. The aggregate
  range includes both outer rules and every requested level. Missing heavy
  or hydrogen support in any relevant frame gives unavailable. A range
  touching zero is unresolved. This is a discrete centroid test.
- **ATTR-BOUND.** Allow any subset of the band to join the heavy core
  independently in each frame. For the minimum mean, every optional face
  below the optimal mean must be included and every face above it excluded.
  Thus sorted prefixes, including the empty prefix, give sharp mean limits.
  Reverse the order for the maximum. Multiply the difference interval by
  the positive midpoint fraction interval and sum signed pair intervals.
  These last bounds are conservative because areas, means and repeated
  frame terms are coupled. An interval straddling zero alone gives no witness.
- **ATTR-WITNESS.** For a strict opposite sign relative to the native inner
  rule for this outer patch, minimize changed active face count on the shared
  path. Prefer interval midpoints at equal cost. This is a count minimum
  within that family, with no area or arbitrary-subset optimality claim.
  Changed faces are grouped by zero-based role position and listed as
  [original face index, child index]. Replay by toggling those heavy/H
  labels from native. Travel from nearest to scaled adds heavy faces.
  Travel in reverse removes them. A null witness includes native near-zero
  cases. Check the range separately.
- **ATTR-CORE / ATTR-SUPPORT.** Compare the always-heavy core, disputed band,
  fixed H and whole patch by area in square angstroms, integral, mean, count
  and effective face count (squared total area divided by sum of squared
  areas). Core mean contrasts omit midpoint weighting. Small core area
  makes attribution sensitive to individual faces. Subdivision increases
  face counts without adding independent observations.
- **ATTR-REFINE.** Split each selected parent into four equal-area children
  per level using linear interpolation of saved values. Child order follows
  `mesh_boundary.children` with the latest split as most significant base-4
  digit. Check total area and integral at each level. The outer mask stays
  fixed. This is a sensitivity check separate from [outer boundary
  integration](mesh-boundary.md). Finite depth does not establish convergence.
- **ATTR-CONTROL.** Apply identical checks to the second hydroxyl. The saved
  extended/folded C18 C2-H test separately exercises the same path on carbon
  index 5 and hydrogens 27 and 28. Under scaled outer ownership both native
  endpoint choices give positive carbon terms, yet an interior negative term
  occurs on the original triangles. Both subdivision levels remove that
  reversal. Under nearest outer ownership the core lacks support. Treat this
  as a numerical control only. Do not transfer its signs to oxygen.
