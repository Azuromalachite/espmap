# Uncertainty report preview

Use `espmap uncertainty` on saved records to see how a mapped site's
area-weighted ESP mean changes across a declared set of perturbations.
The unit for potentials and shifts is kcal/mol. Areas are in Å². Reports
are descriptive and keep the existing `espmap compare` decision unchanged.
No new conformer, electron density or ESP evaluation is required.

## Reproduce a public example

From a checkout with the package installed, choose a new output path.

```sh
D=fixtures/records
espmap uncertainty "$D/Z3Z13-18OAc_extended.json" "$D/Z3Z13-18OAc_folded.json" \
  --site C1-H --mesh "$D/Z3Z13-18OAc_extended.npz" --depth 1 --out site.json
espmap uncertainty --archive bench --out controls.json
```

Omit `--out` for JSON on stdout. Existing outputs are refused. The first
record is the reference for every variant and the optional mesh. Additional
positional records are distinct conformers. Use the exact reaction-site
label from the records. In this example the two conformer ranges are
2.113419 and 1.996390, in nearest-nucleus and radius-scaled order. The
signed scaled-minus-nearest differences are +1.788186 and +1.671157.
The reference boundary shifts at depth 1 are −0.028662 and −0.011607.
These quantities answer different questions and must stay separate.

## Evidence contract

The [JSON Schema](uncertainty-schema.json) defines `espmap.uncertainty/1`.
It has two disjoint report kinds. Both prohibit claim promotion. Records
and sidecars must come from trusted sources. Output hashes of inputs
enable later comparison against an independent manifest. Internal checks
cannot authenticate the source or establish chemical correspondence alone.

A site report includes protocol, reference-first inputs, atom indices,
site label, component status and a list of unmeasured axes. Only verified
mapped sites with matching indexed graphs, chemistry, atom maps, charge,
spin and identified build are supported. Both caller and default mapped
labels are accepted. The older study command still requires caller maps.
Check the atom correspondence yourself before analysis. Missing surface
is null, with no substitution of a zero potential or deletion of a frame.

| Component | Observed value | Required evidence |
|---|---|---|
| conformational | Maximum minus minimum by rule | At least two distinct supported conformers at one protocol |
| partition | Radius-scaled minus nearest for each input in order | Both rules on every positional input |
| method | Variant minus reference by rule | Changed functional only |
| basis | Same signed contrast | Changed normalized basis only |
| solvent | Same signed contrast | Changed solvent or ESP convention, reported together |
| geometry_source | Same signed contrast | Changed geometry method and coordinates, optimization flag may differ |
| grid | Same signed contrast | Changed spacing only |
| boundary | Refined mean minus reference centroid mean and conditional bound | Matching closed NPZ, both rules supported |

Supply a variant with `--variant basis variant.json`, for example. Repeat
the option for different axes. Only one variant per axis is supported.
Every non-geometry variant must retain the exact saved coordinates and
`geometry_method` (the `optimize` flag may differ so fixed-geometry
variants can be computed from an `--optimize`d reference).
Multiple changed axes, different builds, invalid support metadata and
conflicting identity or analysis keys fail closed. The validator maps
canonical PySCF functional spellings (`b3lypg`, `m06-2x`, `cam-b3lyp`)
and rejects unknown aliases. A geometry-source contrast can include a
change of basin. Solvent rows report both settings so that a change in the
reaction-field convention remains visible.

A single geometry leaves conformational spread unmeasured. The optional
reference mesh must match the record's geometry, analysis, atom maps,
validity, extrema, ownership and integrated atomic values. `--depth` selects
0–4 subdivision levels (default 1). The [quadrature bound](mesh-boundary.md)
covers ownership integration on the stored linear mesh only. Zero estimated
boundary error cannot establish electronic or grid accuracy. A null mean
or bound yields an unmeasured component with diagnostic detail.

The archive report reads four byte-pinned JSONL files. It returns signed
second-minus-first shifts with source hashes and row settings. The 88
pairs include 3 functional, 2 basis, 8 solvent, 10 geometry-source and
65 grid contrasts. The chlorobenzene error-budget baseline is idealised
B3LYP/def2-TZVP at 0.26 bohr. The solvent series reports both the
polarised-solute-only convention and the counter-evidence with the PCM
reaction field included. Anion extrema compare MMFF and DFT geometries
within a medium, excluding electronically unbound gas-phase rows
(`homo_eV > 0`). Grid site means use legacy labels and compare 0.20 and
0.16 with 0.26 bohr, retaining only supported pairs. See [study replay](study.md)
for the full panel context. These historical rows have limited provenance
and cannot supply missing components for another molecule.

No combined error bar, independent-sample interpretation, uncertainty
threshold or release decision is inferred. A new measurement or comparison
rule requires its own review. Existing record schemas, native comparison
thresholds and measurement-contract lookup are unchanged.

## Installed release provenance

A wheel installed outside Git can report an unknown commit. This reader
accepts the literal `unknown` only when the declared version is a registered
release and its installed distribution version agrees exactly. The
contract comes from this package's release registry. The reader keeps
the original build field visible. It refuses dirty, mismatched, unregistered
and mixed build identities. The isolated study replay still requires an
identified commit. Version metadata cannot authenticate a record.

## Paired sensitivity preview

For a descriptive B-minus-A contrast on two saved geometries, see the
[0.4.0 draft guide and notebook cell](release-040.md). The existing
single-site and archive commands remain available without migration.
