# Frozen five-geometry diagnostic protocol v1

This protocol covers one neutral closed-shell stereoisomer, five fixed MMFF94s
geometries and one single-point calculation per geometry. The separately
pinned selection specifies the ligand, atom index and each report, seed and
zero-based draw. Record the exact commit and selection SHA-256 together
before seeing any electronic results. A new selection or method is a new
protocol. Keep input files, structures, logs and results outside the checkout.

## Roles and question

Does the sampled hydroxyl rotamer change the local surface potential more
than an independent recovery of that rotamer does? Use the terminal oxygen
and its attached hydrogen as one default reaction site in file order.

| Role | Frozen selection rule |
| --- | --- |
| singleton | Retained one-draw representative present in the second capture |
| neighbor | Nearest retained all-atom match in the first capture, same heavy scaffold |
| donor | Original representative of the basin losing one draw in the substitution |
| recovery | First independently recovered representative in the specified alternate seed |
| reference | Lowest absolute MMFF94s energy across the first host's sampled seeds, ties by seed then draw |

Verify the roles from the matched scan, raw substitution and rescue receipts
independently of the preparation script. The reference is a sampled minimum.
Do not replace a missing frame, select by rank or interpret a quarantined
report as a corrected archive. Use its pinned coordinates only for this
separate diagnostic. Keep the input tautomer, hydrogens, atom order and
orientation. Extract pre-alignment minima. Freeze XYZ at the reader's six
decimal places in angstrom and check the exact coordinates reaching the solver.

## Endpoints and interpretation

Primary endpoint under each of nearest-nucleus and radius-scaled partitioning
is the signed singleton minus neighbor difference in area-weighted mean
site ESP (kcal/mol). Report both values, both areas, and both signs. Compare
its magnitude with the absolute singleton minus recovery difference under
the same rule. Call the contrast directionally consistent and larger than
the recovery difference only when both primary signs agree, both are nonzero,
and both magnitudes strictly exceed their respective recovery differences.
Otherwise report mixed or unresolved. This is descriptive. A single recovery
cannot estimate sampling variance or isolate grid orientation effects.

Report singleton minus donor and singleton minus reference separately.
For the one-draw transfer among 100 retained draws, one hundredth of the
donor contrast is a conditional reweighting scenario only if all other
label values stay fixed. Report the signed difference between the two
partition-specific primary contrasts. No substitution of a global extremum
for a missing site, statistical significance, population estimate, causal
attribution to one bond or automatic expansion follows from this pilot.

## Preparation and independent review

Use a clean LF checkout at the frozen revision on a single Linux host.
Use Python 3.12, RDKit 2026.09.3 and PySCF 2.15.1 with default configuration.
Save package versions, CPU, environment, git revision, input byte hashes
and the verification receipts. Use a fresh absolute OUT directory that
does not yet exist. PLAN is a pinned JSON object containing ligand, oxygen,
spec (byte digest), inventory (canonical digest from the coordinate reports),
reports (linux and windows byte digests) and roles (each a host, seed, draw
triple). The host-specific coordinate reports must already have passed
independent lineage review. Use the plan digest from the handoff.

Run from the repository root. Use a dedicated process per calculation.
The preparation and preflight commands do not perform SCF.

```sh
set -eu
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
P=bench/five_pilot.py
PIN=$(python "$P" prepare "$PLAN" "$PLAN_SHA256" "$SPEC" "$LINUX" "$WINDOWS" "$OUT")
printf '%s\n' "$PIN"
python "$P" preflight "$OUT" "$PIN" "$SPEC"
```

Independently verify all five XYZ byte hashes against the manifest and
the original source minima, including the oxygen and hydrogen indices.
Require distinct frames, the intended stereoisomer, unchanged charge and
spin, and no coordinate regeneration. Retain the manifest digest outside
OUT before starting. Stop on any failed check.

## Five authorized single points only

CPU RKS, B3LYP with VWN-RPA (explicit PySCF b3lypg), def2-SVP, density
fitting with the pinned PySCF defaults, vacuum, grid level 3, SCF tolerance
1e-9. Strict density isosurface 0.002 e/bohr³, spacing 0.26 bohr, margin
5 bohr. Expected analysis key is a3da0bd7b50960df6a87d64d3e51eb09188538d7.
No optimization, force, GPU, solvent, extra conformers or convergence retries.
Run the following block once only after preflight and separate execution
authorization. The exclusive start directory prevents a second launch in
the same output directory. Preserve all logs even on failure.

```sh
set -eu
mkdir "$OUT/started"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
for role in reference singleton neighbor donor recovery; do
    f="$OUT/$role"
    python esp_map.py --file "$f.xyz" --geometry-origin mmff94s --require-stereo \
        --charge 0 --spin 0 --xc b3lypg --basis def2-svp --density-fit \
        --solvent vacuum --iso 0.002 --spacing 0.26 --margin 5 \
        --out "$f.png" --npz "$f.npz" --json "$f.json" >"$f.log" 2>&1
    python "$P" check "$OUT" "$PIN" "$role"
done
python "$P" audit "$OUT" "$PIN" >"$OUT/contrasts.json"
(cd "$OUT" && sha256sum *.xyz *.npz *.json *.png *.log >SHA256SUMS)
```

Stop at the first failure. Preserve partial output without reruns. Require
five converged records, matching analysis keys and coordinates, valid input,
electronic, surface and site flags, strict closed surfaces without reported
problems and positive mapped site areas under both rules. Inspect logs for
warnings, geometry changes and electronic problems. Return the five energies,
site means and areas, signed contrasts, recovery comparison, partition
sensitivity, timing, diagnostics and hashes. With fewer than five accepted
records report incomplete only. All outputs remain diagnostic and private.
Full production, additional panels and archive replacement remain on hold.
