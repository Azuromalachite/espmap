# Offline study replay

Run from a checkout with Python 3.10 or newer. The script reads completed
measurements with the standard library. It never launches an electronic
structure calculation. The installed console command stays unchanged.

## Replay the public controls

```sh
python -IBS bench/study.py replay bench/studies/records.json \
  fixtures/records/Z3Z13-18OAc_extended.json \
  fixtures/records/Z3Z13-18OAc_folded.json > records-report.json
python -IBS bench/study.py replay bench/studies/partition.json \
  bench/site_partition.jsonl > partition-report.json
python -IBS -m unittest discover -s tests -p test_study.py
```

Check exit status before consuming stdout. Use fresh output paths. The committed
manifests pin the original bytes in order. To register another study, run
`python -IBS bench/study.py freeze records FIRST SECOND > plan.json` and retain
the plan independently. Supply the same ordered files to replay. Freeze records
input identity only. Replay checks the data. Never re-freeze a changed dataset
to make it pass an existing plan.

The `espmap.study/1` manifest contains kind and ordered SHA-256 digests.
The `espmap.study-report/1` envelope carries the manifest, its canonical JSON
digest, the executing script and shared record validator digests, units, limitations and the evidence level.
Hashes detect changes relative to a trusted plan. They cannot establish who
generated a record or validate its physics. The report deliberately disables
claim promotion in every mode.

## Same-ligand records

The records mode requires at least two verified native records of one mapped
ligand with a shared atom order, graph, electronic state, build and analysis
protocol. It recomputes native geometry and analysis keys, saves a full-precision
coordinate digest, and matches explicitly mapped reaction-site labels and
atom sets. Reordering site rows is fine. A renamed site, changed atom membership
or repeated geometry fails. A site without surface in either partition is
excluded across all members with its zero-based input position and rule.
All four validity flags must be true. The replay checks the reported chemical
and mapped identities, heavy-atom map census, atom ordering, and consistency of
map numbers across records. The same incorrectly annotated map on every record
can still require an independent structural review. Each site area and ESP
mean must agree with its constituent atomic rows within 1e-10 absolute or
relative tolerance in the recorded units. A missing exposed site is an error.

The offline reader checks shared settings against the analysis fields, including
the functional, normalized basis, solvent convention, density fitting, grid
and isovalue. Use the canonical functional spelling. The reader cannot resolve
libxc aliases or independently reconstruct a geometry's declared history.
It also requires matching solver settings across records.

Use the native `espmap compare` correspondence and convergence checks for
different molecules. This mode cannot establish homology, convergence or
completeness of a supplied conformer selection.

For each site, compute the range of area-weighted mean ESP across conformers
separately for each partition. Compare the smaller range with the maximum
absolute paired difference between rules over conformers. The strict inequality
is a descriptive sensitivity check. These ranges depend on the selected
conformers and do not provide confidence intervals.

## Legacy partition calibration

The partition mode targets the archived prototype panel. The 22 heavy-atom
sites with attached hydrogens use the original local labels. Keep them separate
from the 21 mapped reaction sites in the two native example records. The report
lists unused rows and missing provenance. Never pool the two sources.

| C18 panel | Median range, nearest nucleus | Median range, radius scaled | Median maximum partition shift | Range exceeds shift under both rules |
| --- | ---: | ---: | ---: | ---: |
| All ten | 5.098 | 4.690 | 0.886 | 21/22 |
| Eight with genus zero | 2.691 | 2.238 | 0.837 | 20/22 |

Values are in kcal/mol. On all ten, C1 (ester carbonyl carbon in this local
ordering) fails the check. On the genus-zero subset, C1 and O2 fail. The subset
changes both topology composition and sample size, so it cannot isolate a
causal effect of folding.

For each grid control, hold the stored coordinates and protocol fixed, then
compare 0.20 and 0.16 bohr against 0.26 under each partition. The largest
absolute nearest-nucleus change at 0.16 is 0.149 kcal/mol. Average signed
fine-minus-coarse changes over sites within each molecule at 0.16 under the
nearest-nucleus rule. Enumerate all 16 sign assignments of those four means
and count absolute sums at least as large as observed, including ties.
The tail fraction is 0.25. This is a diagnostic conditional on independent
sign exchangeability. The four selected molecules give very coarse resolution.
Sites and conformers never contribute independent votes.

## External basin inventory

```sh
python -IBS bench/study.py freeze basins summary.tsv basins.tsv > plan.json
python -IBS bench/study.py replay plan.json summary.tsv basins.tsv > inventory.json
```

Both tab-separated files use `ligand_id` and `seed`. Extra columns are allowed.

- Summary needs `inchi_key`, `microstate`, `formal_charge`, `rdkit_version`,
  `n_embedded`, `n_unique_within_3kcal`, `n_eq_basins_3kcal` and `n_ax_basins_3kcal`.
- Detail needs `basin_rank` (one-based within group), `rel_energy_kcal_mol`,
  `embedding_count`, `B_ring_state` (axial or equatorial) and `evidence_tier`.

Provide `n_mmff_failed`, `n_cip_failed` and `n_unique_allatom_0.25A` together
to reconcile disjoint sequential failures and basins excluded by the 3 kcal/mol
window. Without these fields the unrepresented count stays unresolved.
The generator version must be uniform. If supplied, the equatorial embedding
fraction must match to three decimals. An optional signed torsion column
`state_angle_deg` (also accepted as `C4_C3_C2_C1p_deg`) uses a 140 degree
absolute threshold. Values rounded to the boundary are ambiguous.

The cutoff report uses inclusive thresholds of 1, 2 and 3 kcal/mol on the
reported energies within each seed. It reports the equatorial fraction under
equal basin weights and under observed embedding counts. Neither weighting
estimates equilibrium populations. The archive cannot test larger windows.
Rank has no cross-seed meaning. These data stay at `inventory_only`.

## Optional coordinate replay

The separate RDKit script supports one explicit protocol. It needs the recorded
RDKit version, complete attrition fields and zero minimization or stereo failures.
Keep input tables, spec, manifest and output together outside the repository.
Use a new output path. The standard-library replay above has no RDKit dependency.

```sh
python bench/basin_coords.py plan.json summary.tsv basins.tsv spec.json coordinates.json
python -m unittest discover -s tests -p test_basin_coords.py
```

For example, the following spec describes a small test alcohol. Each ligand
key must match its inventory ID. Use zero-based heavy-atom indices in the
reparsed canonical isomeric SMILES. The caller must check these indices and
retain the spec digest independently.

```json
{"draws":1,"ligands":{"L":{"smiles":"CC[C@H](C)O","center":2,"cip":"S",
 "methylene":1,"anchor":2,"optional_oh":4,"dihedral":[0,1,2,3]}}}
```

This mode assumes one specified tetrahedral centre and an explicit methylene
after hydrogen addition. The anchor must have one hydroxyl oxygen at the given
index or no oxygen neighbour when `optional_oh` is null. For each conformer,
replace each methylene hydrogen separately with deuterium in a copy and
reassign CIP from 3D. Require one R and one S result. Store those hydrogen
indices per conformer. Never transfer them by rank or across molecules.

Replay uses 1–100 single-thread ETKDGv3 draws per seed, MMFF94s minimization
with 500 iterations, energy-ordered all-atom best-RMS clustering below 0.25 Å
and an inclusive 3 kcal/mol window on unrounded energies. Retain the full
coordinates and SHA-256 per representative. Check total and retained counts,
then compare regenerated ranks on energy rounded to three decimals, embedding
count, state and, when supplied, signed angle rounded to one decimal.

A mismatch writes diagnostic coordinates tagged `quarantined` and exits 2.
Stop there. Other invalid inputs can abort before output. Even a
`summary_consistent` result only reproduces summaries. Without original
coordinate hashes, regenerated coordinates cannot establish byte identity.
No mode supports claims about metal coordination or reaction outcomes.

## Diagnose a replay discrepancy offline

Quarantine still stops downstream use. The following diagnostics can inspect a
quarantined file without changing its status. Keep inputs, outputs and their
independently recorded digests outside version control. Each command writes a
new file exclusively and prints its SHA-256. Digests detect changes but cannot
authenticate the process that made a file.

Set A and B to Python executables with distinct RDKit binaries. Use the same
checkout, thread settings and atom order throughout. Run from the repository
root with paths adjusted to your scratch directory. L is the example above.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
"$A" bench/basin_audit.py capture spec.json L 42 a.json
"$B" bench/basin_audit.py capture spec.json L 42 b.json
"$A" bench/basin_audit.py row a.json b.json left.json
"$B" bench/basin_audit.py row a.json b.json right.json
"$A" bench/basin_audit.py square a.json b.json left.json right.json square-a.json
"$B" bench/basin_audit.py square a.json b.json left.json right.json square-b.json
"$A" bench/basin_audit.py capture spec.json L 43 donor.json
"$A" bench/basin_audit.py rescue a.json donor.json 0 rescue.json
"$A" bench/basin_audit.py union coordinates.json "$REPORT_SHA256" spec.json L inventory.json "$INVENTORY_SHA256" union.json
"$A" bench/basin_audit.py scan a.json b.json scan.json
"$A" bench/basin_audit.py risk scan.json "$SCAN_SHA256" bench/studies/partition.json bench/site_partition.jsonl unmatched.json
"$A" bench/basin_audit.py risk union.json "$UNION_SHA256" bench/studies/partition.json bench/site_partition.jsonl omissions.json
"$A" bench/basin_audit.py jackknife bench/studies/partition.json bench/site_partition.jsonl shifts.json
"$A" -m unittest discover -s tests -p 'test_basin*.py'
```

Capture stores pre-minimization draws and fingerprints source, runtime and
native libraries. Each row minimizes both inputs. Compare the two rows at
fixed input for raw coordinates, minimized coordinates, energies, assignments
and retention. If only changing the input changes the count, the starting
coordinates suffice to explain that contrast. Historical attribution still
requires the original draws or equivalent evidence.

Union needs at least two distinct seeds for one ligand and the independently
pinned byte digest of the coordinates report. It matches retained structures
by symmetry-aware RMSD below 0.25 Å, separately with and without hydrogens.
Ambiguous or non-transitive matches stop the analysis. Labels are local to
the report. Inspect signed donor torsions modulo 360 degrees when several
all-atom basins share one heavy-atom label.

For a basin retained in h of n seeds, the empirical probability of missing it
in n bootstrap seed draws is ((n-h)/n)^n. Zero does not establish exhaustive
sampling. Inspect leave-one-seed-out coverage and single-basin deletion
effects under equal and draw weights. These counts describe windowed sampling,
not thermodynamic populations. The separate jackknife measures changes in
equal-weight site means on archived controls only. It cannot estimate site
values for an unmeasured conformer.

### Reconstructing and challenging a replay

Regenerate coordinate reports in a fresh directory with this checkout.
Version 2 stores every minimized draw and its absolute energy before
alignment. Keep version 1 receipts for comparison. Union requires version 2
and a separately pinned inventory from study replay. Set INVENTORY_SHA256
and REPORT_SHA256 to independently recorded SHA-256 values for the exact
file bytes. Run union on the originating build. It reconstructs groups,
retained weights, discrepancy lists and quarantine from all minima and the
ordered inventory. Square also rebuilds assignments and retention locally.
A disagreement near a numerical boundary requires investigation. These
checks cannot certify the physical origin of supplied coordinates or energies.

Scan uses one local minimizer for both captures. In each direction, it
reclusters after exchanging each same-index minimum individually, holding
the other draws fixed. It confirms the first count-changing index per
direction by swapping the raw coordinates and repeating minimization.
Indices start at zero. An unchanged count can hide different membership.
The 0.20 to 0.30 Å sweep is descriptive. The protocol still uses strict
all-atom RMSD below 0.25 Å. Each incoming representative has separate
nearest all-atom and heavy-atom matches. Hydroxyl differences use the
all-atom alignment permutation for that pair and wrap to [-180, 180)
degrees. Equivalent symmetry mappings can tie.

Regenerate scans and unions with this checkout. Set SCAN_SHA256 and
UNION_SHA256 from the respective producing commands, recorded separately
before review. Risk now requires that extra positional argument. It checks
both directional censuses and reciprocal source lists for a scan, and
recomputes coverage, omissions and pairwise variation for a union. These
checks cannot establish provenance if the input and its pin are both replaced.

Risk accepts a verified union or a scan. Scan scenarios omit one unmatched
incoming basin at a time from its own retained ensemble. Singletons with
no remaining ensemble have no defined omission mean. If the omitted site
value and the remaining weighted mean differ by at most R, removing mass
w and renormalizing shifts the mean by at most w times R. For illustration
use the archived control range at each site under each partition separately.
These are conditional stress tests. Control site labels belong to the
control molecule. No transfer of site identity, guaranteed range, measured
potential for the new geometry or bound on changes within a matched basin is implied.


### Energy, chirality and draw lineage

Before alignment, restore every minimum and recalculate its MMFF94s energy.
Reject absolute discrepancies above 1e-6 kcal/mol. This is a numerical
replay tolerance for saved coordinates. Do not apply it to differences
between separate optimizations. Clear stereo tags and reassign the specified
centre from each 3D frame. A reflected minimum can preserve the energy.

Union regenerates each seed from the pinned specification on the original
RDKit build and compares the entire reconstructed group. Square checks
energies, chirality and clustering for both rows. It also repeats minimization
from each raw frame for rows matching the local binary fingerprint, requiring
exact coordinates and energies. Run square on **both** hosts against the
same four files and require matching outputs. One host alone cannot attest
the other optimizer's lineage. Retain any refusal and keep discrepant results
quarantined.

### Transfers, independent seeds and conditional bounds

For each raw confirmation, match the original and hybrid representatives
jointly at the fixed all-atom cutoff. Inspect both representative IDs,
counts and signed changes. A representative can change while the basin
persists. Rescue uses a different seed from the same ligand and draw
contract. The last numeric argument selects the zero-based target draw.
It substitutes each unmatched donor representative's raw input separately,
reoptimizes and records the nearest geometry, hydroxyl shifts and transfers.
An empty trial list means no unmatched donor was available. This tests
whether a geometry is accessible from another seed. It cannot identify
the original host that generated a draw.

For each seed pair, union first aggregates counts within labels at each
resolution. Draw weights divide by retained totals separately for each seed.
Equal weights divide by the number of occupied labels at that resolution.
Missing labels receive zero mass. Total variation (TV) is half the sum of
absolute changes in normalized mass. Labels have meaning only inside the
same geometric matching. Heavy-atom matching can hide hydroxyl differences.

Risk reports a conditional bound for each seed pair, resolution, weighting,
control site and partition. If every label has one fixed value shared by
both seeds and the span is at most R, the absolute change in the mean is at
most R times TV. Subtract the common minimum and sum the positive weight
changes, whose total equals TV. Reversing the seeds bounds the other sign.
Using the archived site's range for R is a sensitivity scenario. It does
not cover changes in label values, excluded draws or uncertainty in R.

For the separate five-frame diagnostic, see the [frozen pilot protocol](five-pilot.md).
