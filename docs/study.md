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
digest, the executing script digest, units, limitations and the evidence level.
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

The importer reconciles group and state counts and reports embeddings outside
the retained inventory. It cannot infer why they are absent. Rank has no
cross-seed meaning. The result remains `inventory_only`. Coordinates, atom
correspondence, spin and completed ESP measurements require separate evidence.
No mode supports claims about metal coordination or reaction outcomes.
