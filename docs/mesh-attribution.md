# Hydroxyl attribution on saved meshes

This is a post hoc sensitivity analysis. It reads three existing, independently
verified JSON/NPZ pairs and uses centroid ownership on the original triangles.
It never starts a solver. The [boundary analysis](mesh-boundary.md) addresses
a different question about integration across a fixed ownership boundary.
Keep the original endpoint, inputs, and any prior reports intact. This output
has `claims_allowed=false`.

## Run

Use a clean checkout from the repository root. In a fresh review directory
prepare a JSON object with keys `singleton`, `neighbor`, `recovery`. For each
key supply a two-element array of SHA-256 strings in JSON, NPZ order, copied
from the original trusted checksums. Record the digest of this manifest
separately. Files in INPUT are named by role, for example `neighbor.json`
and `neighbor.npz`. OUT is a new file outside INPUT.

```sh
export PYTHONPATH="$PWD/src" OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python bench/mesh_attribution.py "$INPUT" "$PINS" "$PINS_SHA" "$OUT" \
    --primary "$OXYGEN" --control "$OTHER_OXYGEN"
```

Specify zero-based oxygen indices verified in the original atom order.
Omit the control flag when a second terminal C–O–H is unavailable. Verify
roles, chemical identity, stereochemistry and atom correspondence externally.
The program checks file pins, replays each pair, and requires three distinct
geometry identifiers with identical analysis key, ordered symbols, indexed
bonds and local anchor choices. These checks cannot resolve a chemically
ambiguous permutation. Refuse an ambiguous panel. Preserve failures.

## Reading the report

**ORTHOGONAL.** In role order S, N, R, the primary contrast is S−N and the
recovery contrast is S−R. The exploratory between contrast is (S+R)/2−N.
The within contrast is R−S. Their coefficient vectors have dot product zero.
This does not establish stochastic independence, replicate variance, or
equilibrium weights. The margin is |S−N|−|S−R|. For each rule use its own
primary sign and active linear branch from the boundary analysis. Inspect
`common_primary_direction` separately. Positive margins alone cannot
establish that primary signs agree.

**OFFSET.** The O and H mean terms use midpoint area fractions. Sum the
two signed area terms before computing cancellation. This gives an
offset-invariant area-mix term because the fractions sum to one within
each frame. Decompose a three-frame contrast into its two paired
differences against S, then combine their signed terms. Cancellation is
1 minus the absolute net divided by the sum of absolute contributions.
Zero gross change gives null. In `mesh_margin.py`, the primary
`refined_atoms.cancellation` now uses grouped terms. The earlier split
calculation is retained as `offset_sensitive_split`. The underlying
per-atom numbers, original contrasts and endpoint are unchanged.

**INTERNAL.** For each outer partition, freeze its entire O+H surface and
reassign only its triangles between O and H by either raw or radius-scaled
centroid distance. The union, its integrated potential and its area must
remain fixed. The matching internal and outer rule replays the native split.
An atom with zero area cannot supply an atom mean. Such contrasts are
unavailable, never zero-filled.

**ATTRIBUTION and IDENTIFY.** Within one outer patch definition,
`common_range` uses a single internal rule throughout. `independent_range`
enumerates all eight choices of the two internal rules over three frames,
including the two common choices. The latter is an adversarial stress test.
Sign checks distinguish the combined mean contrast, native atomic
attribution under the two outer rules, and all 16 outer/internal scenarios.
Intervals are exact extrema over this finite family only. An interval must
lie above 1e-10 or below −1e-10 to get a directional label. Missing values
propagate. No confidence level or continuous range of ownership rules is
implied. A stable combined contrast need not have a stable atomic explanation.

**FRAME and SECTOR.** Use the [16 angular bins](mesh-review.md) in two
right-handed frames. The bond frame has origin O, z toward H and x toward
the projection of C. The scaffold frame retains O as origin, points z toward
C, and uses the lowest-index other heavy neighbor of C to set x. Check this
choice across frames. It follows the local scaffold, not a global alignment.
A collinear anchor is refused. For each sector subtract the common reference
(the mean of the three site means for this rule) times sector area from
its integral, divide by that frame's total site area and apply contrast
weights. The sectors sum to the site contrast even with empty sectors.
This centering convention is offset invariant. Individual contributions
can differ from uncentered reports or a different frame. Sector numbers
alone do not identify the same physical patch across frames.

**CONTROL.** Apply the same workflow to a specified second hydroxyl and
report primary-site minus control-site contrasts under each rule. This is
an internal comparison. A second site can respond to the same geometry
change and must not be assumed to have zero effect. Do not substitute
the control for a failed primary site.
