# Fixed-mesh boundary sensitivity

This exploratory analysis reads existing JSON and NPZ pairs. It leaves
the native centroid result and any previously frozen endpoint in place.
All output has `claims_allowed=false`. Use fresh private paths, a trusted
external digest for every file and a clean checkout with test dependencies.
Never replace the input or regenerate a failed calculation in this analysis.

## Replay

From the repository root use a single CPU thread. For each of the three
frames select the same ordered, zero-based site atom indices. For example,
the following selects indices 0 and 1. Use the actual verified indices for
your case. The output path must be new. Record the printed SHA-256 before
comparison. Run at depth 2 and then 4 with separate output paths.

```sh
export PYTHONPATH="$PWD/src" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python bench/mesh_boundary.py "$JSON" "$JSON_SHA" "$NPZ" "$NPZ_SHA" "$OUT" --atoms 0 1 --depth 2
python bench/mesh_margin.py "$S" "$S_SHA" "$N" "$N_SHA" "$R" "$R_SHA" --epsilon 0
```

S, N, R are boundary reports for singleton, neighbor and recovery, in
that order. Independently verify source labels, pins, atom correspondence,
stereochemistry and the original means before interpreting output. Matching
indexed bonds and elements alone cannot verify these assignments. Require
consistent depths within a comparison. The per-frame tool reuses the
[offline mesh checks](mesh-review.md). Unresolved data or a nonpositive
lower area bound preclude certification. A refusal is not a negative result.

## Geometry and integration

The object being integrated is the existing planar triangulation with
linear interpolation of the saved potential at the vertices. Areas are in
square angstroms, potentials in kcal/mol. This makes no statement about
errors in the mesh, electronic calculation or field between sampled points.

**VORONOI.** On a face the difference of two squared distances to nuclei is
affine. Clip the reference triangle in barycentric coordinates against each
competitor and triangulate the surviving polygon. Each subtriangle's
integral is its area times its mean vertex potential. This is exact for
the stated model in real arithmetic. Equal scores on a whole face use the
lower atom index. Floating-point roundoff is outside the bound.

**SCALED.** Let b_i be inverse squared radius. At a barycentric point with
weights λ and vertices p, the true score difference i minus j equals the
linear interpolant of its three vertex differences plus (b_j − b_i) E,
where E = Σ_{k<l} λ_k λ_l ‖p_k − p_l‖². Thus 0 ≤ E ≤ longest_edge²/3.
Shift each affine inequality by the maximum and minimum possible correction
to get an inner and outer polygon for each atom. Both the nominal polygon and
the true curved cell lie between them. This includes cases where all three
vertex owners agree but a second cell exists inside. For a union of atoms
sum outer-minus-inner areas conservatively, including internal boundaries.

**SUBDIVIDE.** Use the same inequality bounds to discard cells with proven
membership. Split the rest into four equal-area children to a depth of 0–6.
At every level report a separate centroid quadrature estimate. At the final
level clip unresolved cells. A small change between levels alone supplies
no certificate. If H is the summed shell area, J the sum of each shell area
times the largest absolute vertex potential on its child, A the nominal
area and m the nominal mean, then |error in m| ≤ (J + |m| H)/(A − H) for
A > H. The nearest rule has zero curvature allowance.

**BOUNDARY.** For each original face save its contribution to the mean
shift, (change in integral − old mean × change in area) / new area.
Contributions below 1e-13 in magnitude are accounted for in a separate
absolute remainder. Face IDs are local to each input mesh. Never equate IDs
across conformers.

## Decision sensitivity

**MARGIN.** Fix the direction d from the original nearest-nucleus primary
contrast. With S, N and R the three site means, the directed slack is

    d(S − N) − |S − R| = min{d(2S − N − R), d(R − N)}.

Both rules must preserve that same original direction and have positive
slack. This conservative check differs from rerunning the frozen endpoint
if both primary signs reverse. The output also gives the original absolute
margin. The identity holds across changes in ordering. Face attribution
uses the originally active branch, then adds the reported branch switch.

**CORRELATED.** Supply an additional nonnegative per-frame box radius
using `--epsilon`. Each optional `--mode s n r` gives a signed error pattern
in kcal/mol times a scalar in [−1,1]. Modes vary independently. For example
`--mode .01 .01 .01` is a common shift and cancels. These are deterministic
stress scenarios, not inferred covariances or confidence intervals.

**CERTIFY.** For each branch gradient g, subtract the sum of |g_i| times
the per-frame integration allowances plus epsilon, and subtract |g·mode|
for every mode. The smaller branch slack gives the exact worst case over
this error set, which can overestimate physically attainable integration
errors. A witness shift realizes it. The extra uniform radius to tie is
measured after integration allowances and modes, before epsilon. Strict
pass requires worst slack above 1e-12 under each rule. Otherwise inspect
the nominal margins and bounds separately. No production decision follows.

**CANCELLATION.** For each atom split the change of weight times mean into
midpoint area fraction times change in mean and midpoint mean times change
in area fraction. Combine the two paired decompositions using the refined
active branch. Their sum equals its directed slack. A buried atom makes
this breakdown unavailable. For faces and atom terms report 1 − |sum| /
sum of absolute magnitudes, undefined at zero gross change. The terms
describe the arithmetic of a changing patch, not independent physical causes.
