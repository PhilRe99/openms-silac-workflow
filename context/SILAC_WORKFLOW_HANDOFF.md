# SILAC workflow: review update and next-step planning

Review date: 2026-09-11

## Project context

The immediate objective is a reliable OpenMS DDA-SILAC Bash workflow, followed by multifile Bash processing. Integration into quantms/Nextflow comes later. Do not jump directly to a Nextflow rewrite.

The active single-file workflow is `workflow_singlefile_sdrf.sh`, supported by `resolve_silac_config.py`. The exact filename `workflow_single_file.sh` exists under `legacy/`. There is also an older `workflow_multifile_prototype.sh`.

The review was read-only. This handoff records findings; it does not mean the proposed fixes have been implemented. Re-read the files before making changes because the user is actively editing them.

## Current status

The single-file workflow produces peptide CSV, protein CSV, and mzTab outputs for all three supplied E. coli benchmark runs. The earlier Bash/Python wiring errors and the original quantification-design label mismatch have been fixed for these inputs.

Verified during the review:

- Both active Bash scripts pass `bash -n`.
- The Python scripts parse successfully.
- Regenerating each run's quantification design in memory reproduces its saved design.
- Final `ProteinQuantifier` commands, including mzTab export, succeed for all three runs when outputs are directed to `/dev/null`.
- The benchmark script runs in the existing `silac` Conda environment.

The complete upstream workflow was not rerun during this review. Existing outputs were examined, and targeted checks were performed. Successful execution is established for the final quantification stage; general input support and quantitative validation are not yet complete.

## Highest-priority issue: numeric labels do not uniquely identify chemistry

`resolve_silac_config.py` assumes:

```python
LABEL_ASSIGNMENTS = {"1": "light", "2": "medium", "3": "heavy"}
```

The installed SDRF converter instead chooses numbering according to the complete SDRF:

| SDRF contents | Converter numbering |
| --- | --- |
| Light/heavy only | Light = 1, heavy = 2 |
| Contains medium | Light = 1, medium = 2, heavy = 3 |

This was reproduced by calling the installed converter's label-mapping method in memory:

```text
Pure light/heavy SDRF
  -> numeric labels [1, 2]
  -> current resolver produces [][Lys4,Arg6]
  -> medium chemistry is selected instead of heavy chemistry
```

The current `PXD003327.sdrf.tsv` contains a triplex, so its duplex rows use labels `1,3`. This masks the bug.

**Required direction:** obtain channel identity from named SDRF labels and resolve supported chemistry explicitly. Keep channel identity/chemistry separate from the numeric channel identifiers needed by quantification. A numeric label of `2` alone cannot distinguish medium from heavy.

Keep the role of `build_ffm_labels()`: it generates chemistry and channel order. Fix the assumptions supplying its input rather than changing correct heavy chemistry into medium chemistry to satisfy quantification numbering. Validate the supported labeling scheme; named light/medium/heavy channels should not silently imply support for every possible SILAC chemistry.

Earlier assistant advice missed this converter-dependent numbering assumption. Do not preserve it simply because it was recommended earlier in the conversation.

## Search settings need a deliberate decision

Generated configurations currently specify fragment tolerance `0.8 Da`. The Bash script also passes `-instrument high_res` and `-force` to CometAdapter.

CometAdapter converts that tolerance into a `1.6 Da` fragment bin. Its high-resolution compatibility check rejects such a large bin unless `-force` is supplied. Thus the current workflow bypasses a meaningful parameter check.

Establish suitable fragment binning/instrument settings from the actual MS2 acquisition before freezing the baseline. Do not assume successful execution validates these settings, or blindly replace the tolerance with a particular smaller value.

This has **not** been established as the cause of the quantitative deviations below.

Reference: [OpenMS CometAdapter implementation](https://github.com/OpenMS/OpenMS/blob/develop/src/topp/CometAdapter.cpp). The linked development source can change; the installed build is recorded below.

## Quantitative benchmark results

Existing output sizes:

| Run | Peptide rows | Protein/group rows |
| --- | ---: | ---: |
| Chris_Ecoli_4-1 | 392 | 104 |
| Chris_Ecoli_1-1 | 574 | 141 |
| Chris_Ecoli_1-2-4 | 164 | 76 |

The following are median ratios from `benchmark_silac_ratios.py`, compared with the expectations configured in that script. K and R subsets contain exactly one corresponding labelable residue and none of the other residue.

| Run | Peptides | Ratio | Expected | Observed | Peptide rows used |
| --- | --- | --- | ---: | ---: | ---: |
| 4-1 | K | H/L | 0.250 | 0.275 | 138 |
| 4-1 | R | H/L | 4.000 | 3.977 | 210 |
| 1-1 | K | H/L | 1.000 | 0.992 | 187 |
| 1-1 | R | H/L | 1.000 | 1.018 | 281 |
| 1-2-4 | K | M/L | 2.000 | 1.552 | 44 |
| 1-2-4 | K | H/L | 4.000 | 3.567 | 44 |
| 1-2-4 | K | H/M | 2.000 | 2.251 | 44 |
| 1-2-4 | R | M/L | 0.500 | 0.516 | 102 |
| 1-2-4 | R | H/L | 0.250 | 0.289 | 102 |
| 1-2-4 | R | H/M | 0.500 | 0.566 | 102 |

The duplex results are encouraging. Triplex K M/L is approximately 22.4% below expectation. Several other triplex ratios differ by approximately 11–16%. Investigate these differences and define accuracy/coverage acceptance criteria before using the outputs as a validated reference.

Do not treat these mixtures as having a single expected protein-wide fold change: the configured K and R expectations differ.

The benchmark currently assumes abundance-column order identifies channel chemistry, accepts only two or three abundance columns, and prints summaries without enforcing acceptance thresholds. It needs explicit run/channel mapping and coverage checks before evaluating combined multifile output.

## Other input-handling issues

### Empty variable-modification lists

`build_comet_binary_modifications()` splits an empty string into `[""]`, while creating no matching generic binary-group entry. An empty field and trailing commas were tested in memory and produce unequal modification/group list lengths. The Bash consistency check then stops the workflow.

Normalize the modification list once, remove empty entries, and build both arrays from the same normalized entries.

### Multiple fixed modifications

The workflow passes the complete `FixedModifications` field as one quoted argument. A comma-separated list of multiple modifications needs to become separate arguments, as is already done for variable modifications. The current benchmark has only one fixed modification and avoids this issue.

### SDRF path handling

The workflow validates the supplied SDRF path but later changes into `metadata/` and opens only its basename. An SDRF outside that directory can fail, or a same-named file in `metadata/` can be selected instead.

### Inconsistent input-file matching

The resolver's initial readers compare the input basename directly against `URI` and `Spectra_Filepath`. The new quantification-design writer compares basenames instead. Metadata containing paths or URIs can fail before reaching the writer. Define one consistent file identity/matching rule and reject ambiguous matches.

## Fraction handling for multifile processing

The current writer remaps **Fraction_Group**, not **Fraction**. It also selects only the current file's rows and corresponding sample metadata.

Mapping a standalone file's sole group to `1` is appropriate for its isolated quantification design. Independently doing this for every file and then combining the designs would destroy the experimental grouping.

| Field | Multifile requirement |
| --- | --- |
| Fraction_Group | Preserve which files belong together; renumber once across the selected dataset if necessary |
| Fraction | Preserve the actual fraction identifier |
| Label | Match each file's consensus-channel numbering |
| Sample | Preserve biological sample identity across fractions |
| Spectra_Filepath | Match the corresponding analysis file |

Simply disabling group remapping is not sufficient for every dataset subset. OpenMS requires consecutive fraction-group identifiers starting at `1`. Selecting original groups `2,3` therefore requires one shared mapping `2 -> 1, 3 -> 2`, rather than mapping both independently to `1`.

For all three current runs, a combined design should retain distinct groups for `4-1`, `1-1`, and `1-2-4`; all currently have `Fraction=1`. Their quantification labels would be `1,2`, `1,2`, and `1,2,3`, respectively. Label `2` consequently has different chemistry in duplex and triplex runs; downstream interpretation must include file/group identity.

Retain per-file search/feature configurations and generate a separate dataset-level quantification design with the combined file and sample tables. Do not concatenate complete two-table TSVs mechanically.

Reference: [OpenMS experimental-design validation](https://github.com/OpenMS/OpenMS/blob/develop/src/openms/source/METADATA/ExperimentalDesign.cpp).

## Existing multifile prototype is not ready to run as the next baseline

`workflow_multifile_prototype.sh` is useful as an architectural reference, but has these issues:

- It expects `A_f1.mzML`, `B_f1.mzML`, and `C_f1.mzML` under `data/centroided/`, which does not match the current inputs.
- It assigns triplex chemistry to every file, whereas the current dataset mixes duplex and triplex runs.
- `PeptideIndexer -reindex false` is unsupported by the installed version. A targeted invocation confirmed an unknown-option error, exit code 6.
- It sets Percolator's main score to PEP, then applies `IDFilter -score:psm 0.01`. This filters PEP, unlike the single-file workflow's q-value filtering. The two thresholds are not interchangeable. It also changes the Percolator FDR level through `-peptide_level_fdrs`.
- Its merge approach cannot simply combine differing duplex/triplex search settings. A targeted `IDMerger` invocation using the existing indexed results failed with “Search settings are not matching across IdentificationRuns.”
- It omits the explicit `PSMFeatureExtractor` step present in the current single-file script.
- It enables QPX export, which is intentionally disabled in the single-file script and has not been validated for this pipeline.

The single-file and prototype also differ in protein-inference inputs: the single-file script uses PSM-filtered q-values, while the prototype uses the pooled, unfiltered Percolator result with PEP scoring. Decide the intended inference/FDR policy explicitly before comparing outputs or building joint analysis. The review did not establish that the current protein FDR is invalid, and per-file filtering should not simply be described as a validated dataset-level FDR procedure.

Build the multifile workflow from the corrected single-file stages rather than treating the old prototype as an already validated implementation.

## Bash structure to prepare for eventual Nextflow integration

Recommended structure:

1. Parse and validate dataset metadata once; build a manifest with stable file, group, fraction, sample, and channel identities.
2. Generate the target-decoy database once.
3. Process each file with explicit inputs, outputs, and chemistry configuration.
4. Perform deliberate dataset-level inference and quantification using the combined design.
5. Add and validate alignment/linking as a separate extension.

Avoid shared mutable paths between per-file jobs. Current repeated invocations overwrite `metadata/openms.tsv`, `metadata/experimental_design.tsv`, and the shared target-decoy database path. This is especially problematic for concurrent execution.

Document the working environment and record tool versions, effective settings, and per-run logs. The repository README currently contains only “Empty”; the review found no saved workflow logs. Nextflow task isolation and resource settings will be easier to introduce if the Bash stages already have explicit file dependencies and configurable thread counts.

## Specific observations from the local quantms checkout

These observations apply to the neighbouring `../quantms` checkout inspected during the review, not necessarily every upstream release.

- `subworkflows/local/create_input_channel/main.nf` rejects SILAC as an unsupported quantification type. SILAC needs explicit input routing and workflow support.
- `modules/local/openms/percolator/main.nf` performs per-file processing, uses PEP as its main score, and emits `idparquet`. The Bash workflow uses `idXML`. Plan compatible interfaces rather than assuming direct reuse.
- The inspected quantms SDRF module references `sdrf-pipelines:0.0.33`, unlike the local development converter used here. Converter behaviour must be checked in the eventual container.
- Quantms has QPX conversion interfaces that consume a consensusXML and SDRF. The current saved `multiplex_resolved.consensusXML` precedes protein inference and is not a final inference-annotated export artifact.

In the existing triplex consensus, the 205 protein hits still have zero scores and an empty protein score type. The final protein q-values are instead in the separate `protein_groups.idXML`. Current CSV/mzTab quantification receives that separate file, but passing the earlier consensus directly to a consensus-only exporter would not provide those final inference results.

All three tested mzTab exports also report:

```text
No fractions annotated in consensusXML. Assuming unfractionated.
```

That assumption is compatible with the present inputs. It must be addressed and verified for fractionated exports; supplying a correct TSV alone should not be assumed to populate every required export annotation.

Do not re-enable QPX or promise full quantms export compatibility without testing the actual final artifact and its sample/channel/protein annotations.

## Environment observed

- OpenMS: `3.6.0-pre-nightly-2026-09-01`, revision `cddd1e8`.
- SDRF pipelines in the `silac` Conda environment: `0.1.7.dev43`.
- Working benchmark Python: `/home/philipp/miniconda3/envs/silac/bin/python`.
- The default shell's Python lacked NumPy; the existing `silac` environment successfully ran the benchmark.
- Comet and Percolator executable paths are currently hardcoded under `/usr/share/OpenMS/THIRDPARTY/`.

Pin and document the tested toolchain before relying on behaviour across environments.

## Recommended next steps

1. Fix named-label-to-chemistry resolution, including a pure light/heavy SDRF case. Retain separate quantification channel numbering.
2. Resolve the Comet acquisition/binning settings and the small modification/path-handling bugs.
3. Investigate the triplex ratio deviations and define explicit accuracy and coverage criteria for the single-file baseline.
4. Implement serial multifile Bash processing for two duplex runs, using a manifest and one combined design. Validate common inference, file provenance, and channel/sample assignments.
5. Add a genuinely fractionated example. The current three files all have `Fraction=1` and cannot validate fraction aggregation.
6. Test mixed duplex/triplex inputs, supported missing-channel cases, and dataset subsets with global group renumbering.
7. Introduce and validate alignment/linking separately, with clear rules for equivalent fractions and preservation of SILAC subelements.
8. Once the Bash workflow and export contracts are stable, map the stages into quantms/Nextflow with appropriate routing, formats, containers, resource controls, and regression tests.

Do not regard the single-file workflow as fully finished merely because it now prints `done`. It is a working benchmark implementation with a confirmed chemistry bug on another valid SDRF layout and unresolved validation questions.
