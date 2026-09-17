# Fraction metadata in mzTab

`workflow_multifile_sdrf_fractions.sh` is a copy of the mzML multifile prototype
with an additional consensus metadata step. The original workflow is unchanged.

Run from the repository root in the existing SILAC environment:

```bash
bash workflow_multifile_sdrf_fractions.sh \
  data/PXD003327/mzml \
  db/ecoli_k12_uniprot_reviewed.fasta \
  metadata/PXD003327/PXD003327_synthetic_fractions.sdrf.tsv
```

Outputs are isolated from the original workflow:

- `work/<experiment_id>/fractions/`
- `metadata/<experiment_id>/fractions/`
- `results/<experiment_id>/fractions/`

Repeated runs of this copied workflow reuse these paths.

## Why the step is needed

ProteinQuantifier reads the external design when computing quantities, but its
mzTab export reconstructs the experiment from the consensus map. Without header
annotations, it treats fractional runs as independent experiments. The CSV can
therefore be correct while mzTab attaches combined quantities to incorrect assays.
`FileMerger -annotate_file_origin` does not supply fraction-group relationships.

The added helper uses `quantification_design.tsv`, whose labels already match
the local FFM channels. It matches each consensus header by its unique mzML
basename and `channel_id + 1`, then copies:

| Design field | Consensus header metadata |
| --- | --- |
| Fraction | fraction |
| Fraction_Group | fraction_group |
| Sample | sample_name |

Both fraction files keep the same sample identity for a given label. A separate
triplex experiment keeps its own fraction group and sample identities. The helper
does not infer chemistry or parse SDRF again.

The workflow retains `experiment.consensusXML`, writes
`experiment.annotated.consensusXML`, and passes the annotated file to
ProteinQuantifier with the same design and quantification settings.

The adapter validates all matches before writing. Missing or duplicate channels,
ambiguous basenames, inconsistent samples across fractions, and conflicting
existing metadata fail with an error. Use the local-channel quantification design,
not the global-label experimental design. Matching preserves filename case and
extension; RAW filenames must already have been adapted to mzML when applicable.
XML serialization may change formatting; features and identifications are retained.

## Validate existing intermediates without rerunning identification

Write to a fresh output directory, using a design that describes exactly the files
in the consensus map:

```bash
python3 python_scripts/annotate_consensus_design.py \
  /path/to/experiment.consensusXML \
  /path/to/quantification_design.tsv \
  /path/to/new/experiment.annotated.consensusXML
```

Run ProteinQuantifier on that output with the matching protein groups and design.
Check unchanged CSV quantities, correct mzTab assay/run references, and the absence
of the unfractionated warning. The warning disappearing alone is not sufficient.

Contract tests:

```bash
python3 -m unittest discover -s tests -v
bash -n workflow_multifile_sdrf_fractions.sh
```

Integration checks on OpenMS 3.6.0-pre-nightly-2026-09-01 used existing PXD003327
intermediates and temporary outputs. The two-file duplex fixture produced two
assays; the expanded fixture produced five assays (fractionated duplex plus
separate triplex). CSVs were unchanged. All 298/745 protein-channel values and
2,146/2,674 feature-channel values matched, respectively. The mixed test merged
the triplex first to exercise independence from consensus column order.

These checks exercised the new adapter and final merge/quantification stages,
not a complete rerun of identification and feature detection. No formal mzTab
standards validation was performed. mzTab peptide rows remain feature-level,
whereas peptide CSV rows are aggregated. Full condition/replicate propagation
and descriptive study-variable metadata remain outside this adapter's scope.
