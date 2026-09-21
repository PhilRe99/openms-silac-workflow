# DDA-SILAC workflow review and development guide

Date: 2026-09-21

Target: [workflow_multifile_sdrf_current.sh](../workflow_multifile_sdrf_current.sh)

This document records the review of the current, single-loop, v4 and v6 workflows and recommends an implementation sequence. It is a development plan; the proposed changes have not been applied to the workflows.

## 1. Recommended direction

Strengthen `workflow_multifile_sdrf_current.sh` as the scientific reference, then evaluate replacing its manual quantification stage with the `MS1LabeledWorkflow` approach from v4. Move the validated contracts into Nextflow and reuse quantms identification, metadata and reporting infrastructure.

Do not copy v6's linking block into `current` in its present form. It has demonstrated identification-assignment and consensus-type problems. Its separation of file-local processing from grouped operations remains useful for understanding the dataflow.

The sequence should be:

```text
Preserve the current reference
    → fix metadata, output identity and failure handling
    → make scientific settings explicit
    → validate duplex, triplex and real fractions
    → compare v4 against the reference under documented settings
    → select the quantification implementation
    → test a small containerized Nextflow route
    → integrate that route into quantms
```

The Bash prototype is a scientific specification and comparison tool. Avoid extending it into a permanent orchestration framework or maintaining two production quantification backends without a demonstrated need.

## 2. What exists and what to reuse

At this review, the repository is on `main`, with HEAD `5268356`. Several tracked files have local modifications, and `current`, v4 and v6 are untracked. HEAD alone therefore does not reproduce the reviewed state. Preserve the relevant local changes and fixtures in a reviewed commit before using it as a reproducible benchmark.

`workflow_multifile_sdrf_current.sh` is currently identical to `workflow_multifile_sdrf_single_loop_fractions.sh`. In particular, it already calls `annotate_consensus_design.py` before ProteinQuantifier. Its comments still name an older script and its output directories still use `fractions`.

| Source | Contribution | Recommended use |
| --- | --- | --- |
| [Single-loop workflow](../workflow_multifile_sdrf_single_loop.sh) | Per-file search, rescoring and multiplex resolution; experiment-wide protein inference; appended consensus maps | Historical scientific reference |
| [Current workflow](../workflow_multifile_sdrf_current.sh) / [fractions version](../workflow_multifile_sdrf_single_loop_fractions.sh) | Adds fraction/sample header annotation for mzTab | Starting point; retain this metadata protection |
| [v4](../workflow_multifile_sdrf_ms1labeled_v4_perfile.sh) | Delegates quantification to MS1LabeledWorkflow; adapts labels and fraction groups per chemistry cohort; exports ratios | Leading candidate for the future quantification route |
| [v6](../workflow_multifile_sdrf_grouped_v6_perfile.sh) | Explicit alignment/linking across runs sharing a fraction number | Diagnostic reference; repair before quantitative use |
| [RAW prototype](../workflow_multifile_sdrf_single_loop_raw.sh) | RAW discovery/conversion path | Reference for input preparation; eventually reuse quantms conversion |
| [Consensus annotation helper](../python_scripts/annotate_consensus_design.py) | Validated mapping of local channels to fraction/sample metadata | Preserve its validation contract |
| [Quantification design helper](../python_scripts/build_quantification_design.py) | Global-to-local channel numbering; preserves the sample table | Reuse the behavior, eventually deriving it from canonical metadata |

All these workflows rescore each file independently. Per-file Percolator is not an improvement introduced by v4/v6 over the single-loop baseline. Pooled rescoring is a separate scientific choice, not a prerequisite for multi-file support.

Appending maps can support design-based fraction summation without linking corresponding features across runs. These are different operations. Adding alignment/linking does not by itself make a workflow fraction-correct.

## 3. Findings and strength of evidence

The preceding review checked installed OpenMS `3.6.0-pre-nightly-2026-09-18`, revision `3f80b00`. Findings involving executable defaults are specific to that build and must be rechecked in the selected container.

| Priority | Finding | Evidence and consequence |
| --- | --- | --- |
| High | V6 links conflicting peptide IDs before selecting a winner | A temporary synthetic test using v6's linker/resolver settings merged two duplex features assigned to different peptides, retained four channel intensities, then retained only one peptide identification. Those intensities can be attributed incorrectly. |
| High | V6's linker changes the experiment type | The same test produced `experiment_type="label-free"` from `labeled_MS1` inputs, despite `-keep_subelements`. V6 does not restore or validate the SILAC type. |
| High | V6 omits fraction/sample consensus annotation | Code inspection and the available v6 run log show `No fractions annotated in consensusXML. Assuming unfractionated.` Current already contains the relevant adapter. |
| High | Label semantics and chemistry are still inferred from numeric IDs | The resolver assumes global `{1,2}` means light/heavy and `{1,2,3}` means light/medium/heavy; medium/heavy chemistry is hardcoded. Other valid experiments can be misinterpreted. |
| High | V6 groups only by `Fraction` | Unfractionated runs all enter fraction 1, including different chemistry schemes or incompatible acquisition setups. Fraction number alone does not establish linking compatibility. |
| Medium | Empty generic variable modifications break the resolver contract | A direct helper check produced an empty-string variable modification with no corresponding binary-group entry. The Bash array-length check then rejects the configuration. |
| Medium | File and execution identity are too weak | Basename matching can conflate distinct design paths. Reusing the same output directories can overwrite earlier results. Current and the fractions script share output locations. |
| Medium | Some subprocess failures are not propagated | Python/jq inside process substitution can fail without causing the receiving `readarray`/`mapfile` command to fail. `set -euo pipefail` alone does not fix this. |
| Medium | Search and centroiding assumptions remain implicit | Global FileInfo text checks do not fully specify mixed MS-level handling. Hardcoded instrument/tolerance combinations and `-force` require review. |

The available `logs/PXD003327_manual_perfile.log` reaches `COMPLETE`, but also reports missing `map_index` metadata 2,826 times and the missing-fraction warning. Successful completion does not resolve the concerns above. The `map_index` warnings require checking identification-to-run/channel provenance; do not merely suppress them.

At inspection, the v4 log had not reached a completion marker. This observation does not establish failure: it may be a partial log. Older output directories are not sufficient evidence that the exact reviewed v4 script completed with the current settings.

Both new scripts passed Bash syntax checks in the preceding review. Eight existing metadata tests passed, but those tests exercise the consensus annotation helper, not the new grouping or complete workflows. No complete v4/v6 execution was launched by the reviewer.

The [existing fraction adapter report](fraction_metadata_adapter.md) describes earlier intermediate-file validation. Treat it as evidence about the adapter and final quantification stages, not proof of end-to-end biological correctness on real fractionated data.

## 4. Scientific differences to control before comparing outputs

V4 and v6 are not equivalent implementations under their current defaults.

| Decision | Current / v6 | V4 |
| --- | --- | --- |
| Percolator primary score | q-value; implicit in current, explicit in v6 | PEP |
| Final per-file PSM filtering | IDFilter on q-value | PercolatorAdapter post-filter on q-value |
| Protein-inference input | Unfiltered Percolator output | PSM-filtered IDs passed to the integrated tool |
| Protein-inference scope | Whole experiment | Each cohort sharing one label scheme |
| Protein abundance defaults in inspected build | Top 3 peptides, median | All peptides, sum |
| Explicit channel ratios | No equivalent dedicated stage | Raw ratios plus optional median-normalized ratios |

`-top:include_all` means include proteins with fewer than N peptides; it does not select all peptides. `top:N=0` selects all peptides in the inspected interfaces.

V4's `-score_type pep -score:fdr 0.01` is a valid separation of score representation and filtering: the main score is PEP, while the post-filter uses q-value. Do not replace that with a primary-score cutoff of 0.01 on PEP and describe it as equivalent. See the [OpenMS PercolatorAdapter documentation](https://openms.org/documentation/html/TOPP_PercolatorAdapter.html).

The standalone linker defaults to identification matching off, 0.3 Da m/z tolerance and 100 s RT tolerance. The inspected MS1LabeledWorkflow defaults to identification-aware linking and a 10 ppm m/z tolerance. These settings help explain why copying the manual tool sequence does not reproduce the integrated workflow. See the [standalone linker parameters](https://openms.org/documentation/html/TOPP_FeatureLinkerUnlabeledQT.html).

V4's ratio normalization assumes most peptide ratios should be centered near one. The inspected tool also retains raw ratios. Use raw ratios when assessing experiments with intentionally unequal mixtures; normalized ratios answer a different question.

## 5. Step-by-step development of `workflow_multifile_sdrf_current.sh`

Each step should be a small reviewable change with its own evidence. Keep the scientific behavior unchanged during structural cleanup; introduce scientific changes separately.

### Step 1 — Preserve a reproducible baseline and isolate outputs

**Change:** Keep current's manual chain and fraction annotation. Correct its usage comments. Give each workflow execution its own output root, separate from the reference fractions workflow. Use a validated execution identifier beneath the experiment directory, and fail on an existing destination unless an explicit, validated reuse policy exists.

Record script/configuration checksums, SDRF and FASTA identity, input identities, commands, tool versions, and the actual sdrf-pipelines installation provenance. The previously recorded pin is `6de11d3ba1bff4c52ac2656692c6d42b620d5a74`; verify the installed version rather than assuming it remains unchanged. Do not update the dependency during baseline capture.

**Acceptance:** Running current cannot overwrite the fractions reference. The baseline's configuration and outputs can be traced to a specific checkout and environment. Correctness comparisons use fresh destinations.

### Step 2 — Move input and metadata validation ahead of expensive tools

**Change:** Validate all files and generated designs before DecoyDatabase, centroiding or search. Resolve helper paths relative to the script location so execution does not depend on the working directory. Check required executables and, where used, the actual Comet/Percolator executable paths.

Replace unchecked process substitutions for critical metadata with explicitly checked commands writing validated intermediate files. Reject an empty run list, missing fields, duplicate run identities, ambiguous basenames and missing input files.

Create one run manifest connecting original SDRF identity, input path, prepared mzML path, canonical configuration and downstream output identity. Match biological metadata through this manifest rather than reconstructing it from filenames.

**Acceptance:** A missing file, broken parser, malformed JSON or duplicate basename stops before scientific analysis. Every SDRF run maps to exactly one physical input and one unique output namespace.

### Step 3 — Make the canonical configuration chemistry-aware

**Change:** Refactor the shared resolver into testable parsing, validation and tool-configuration functions. Reuse generic convert-openms metadata. Where that conversion does not retain SILAC chemistry, read the relevant SDRF information once in this metadata layer and reconcile it with the converted design.

Replace integer-based chemistry inference with validated channel annotations and explicit chemistry. A label such as `heavy` is insufficient by itself. Initially support only documented, tested duplex/triplex chemistries and reject others with actionable errors.

The internal contract should describe:

| Scope | Required information |
| --- | --- |
| Experiment | Schema version, provenance, supported acquisition mode |
| Run | Stable identity, original/prepared paths, fraction, fraction group, search settings |
| Channel within a run | Original label ID, local channel position, semantic name, chemical modifications, sample identity |
| Sample/channel metadata | Condition, biological replicate and technical replicate where available; explicit missingness |
| Search | Fixed modifications, generic variable modifications, SILAC modifications and corresponding binary groups |
| Quantification | Ordered label chemistry and derived FFM label expression |

Retain one authoritative channel order; derive both the local design and tool arguments from it. Do not independently sort or reinterpret labels in each consumer. Preserve source values for error messages and provenance.

**Acceptance:** Fixtures cover pure duplex, triplex, mixed duplex/triplex, reordered numeric IDs, unsupported chemistry, conflicting annotations, missing metadata and label swaps. Reordering input rows does not change semantic mappings or stable run identities.

### Step 4 — Repair modification arrays and expose scientific settings

**Change:** Fix the empty-variable-modification case. Parse fixed and variable modifications into arrays; remove empty tokens and validate entries. Keep generic modifications separate from SILAC modifications and prevent duplicate addition when upstream metadata already contains label modifications.

Generate variable modifications and binary groups together, with a checked one-to-one correspondence. Inspect the effective Comet configuration, including cases where Comet merges modification entries; array lengths alone do not demonstrate correct label-state modeling.

Make PSM/protein thresholds, missed cleavages, quantification settings, mapping tolerances and thread limits explicit. Initially preserve current's documented scientific settings for comparison. Review the hardcoded `high_res` setting against actual acquisition metadata and the observed 0.8 Da fragment tolerance warning before changing either.

For tryptic SILAC, the inspected `max_nr_labelled_aas` parameter denotes the maximum number of labeled residues minus one, so the missed-cleavage setting is a useful corresponding value. Do not generalize that relationship automatically to other enzymes. See [FeatureFinderMultiplex documentation](https://openms.org/documentation/html/TOPP_FeatureFinderMultiplex.html).

**Acceptance:** Empty generic modifications work. Multiple fixed modifications remain separate arguments. Duplex/triplex label groups match the effective search settings. Search-parameter changes are evaluated independently of orchestration changes.

### Step 5 — Specify input preparation and score contracts

**Change:** Determine profile/centroid status by relevant MS level and explicitly decide which data search and quantification receive. The inspected FFM/MS1LabeledWorkflow interfaces accept profile and centroid MS1 data, so SILAC alone is not a reason to centroid everything. Preserve original and prepared file identities and avoid repeat peak picking.

For the manual reference, make Percolator's q-value primary score explicit and retain the existing PSM filter and protein-inference input population. Record score type and score direction at each boundary.

For the later v4 comparison, provide PEP-primary IDs filtered by q-value through the verified adapter interface. Treat that input contract as distinct from the manual inference input. Avoid changing the manual reference's protein-inference population silently while preparing v4-compatible IDs.

**Acceptance:** Tests cover centroided input and a supported mixed/profile input. IDs remain paired with their spectra. The filtering check inspects actual q-values and score metadata, not only output filenames. PSM, peptide and protein FDR policies are separately documented.

### Step 6 — Preserve fraction correctness without introducing linking

**Change:** Keep the current merge → local design → consensus annotation → ProteinQuantifier path. Move structural design validation earlier and retain final header validation after merging.

Validate unique `(run, local channel)` mappings and consistent `(fraction group, channel) → sample` relationships across fractions. Verify `labeled_MS1`, channel IDs, fraction, fraction group and sample metadata. Inspect identification run references and map indices as well as map headers.

Make protein summarization explicit. Initially use the baseline's top-3/median settings so that a future switch to all-peptide/sum quantification is measurable. Do not combine biological replicates by condition or mistake separate technical acquisitions for fractions.

**Acceptance:** CSV and mzTab assay identities agree. Fraction quantities combine within the intended fraction group; unrelated groups remain separate. Permuting file/column order preserves biological mappings and quantities within justified numerical tolerances.

### Step 7 — Establish the reference validation matrix

**Change:** Add small fixtures and representative integration checks. Use existing intermediates for metadata/export checks when appropriate; reserve full executions for changes to scientific processing.

| Test case | Required evidence |
| --- | --- |
| One duplex run | Two correctly mapped channels; identification and raw ratio checks |
| One triplex run | Three correctly mapped channels; label-state/search agreement |
| Several independent runs | Unique outputs; sample and replicate identities preserved |
| Two fractions within one group | Correct aggregation and assay/run references |
| Two groups with the same fraction numbers | Groups remain distinct during quantification |
| Mixed duplex/triplex | Local channels map back to original semantics; no invented channel |
| Label swap | Chemistry/reference channel stays distinct from biological condition |
| Missing channel/empty quantitative result | Explicit handling; missing abundance is not silently treated as measured zero |
| Invalid metadata or duplicate identities | Failure before expensive processing |

PXD003327 is useful for documented peptide-ratio checks, including separate Lys/Arg strata where the experiment requires them. Cite the dataset/publication before encoding numerical expectations. Do not infer ground truth from filenames or assume one protein ratio is meaningful when peptide classes have different intended ratios.

Synthetic fractions test data structures, not real chromatographic fractionation. Include a genuinely fractionated dataset. Use MSV000079761 or another dataset for metadata/file-layout questions only where its annotation supports the test; do not assume it has quantitative ground truth.

**Acceptance:** Store an interpretable comparison report covering identification counts, resolved features, channel missingness, raw peptide ratios, protein quantities and sample identities. Define tolerances from reference variability and experimental expectations before accepting changed results.

### Step 8 — Extract and validate v4's design adaptation

**Change:** Move v4's embedded Python design/cohort construction into a small tested helper consuming canonical metadata. Reuse its local label remapping, sample-table preservation, fraction-group mapping and rejection of a fraction group split across chemistry schemes.

Call the resulting groups chemistry or quantification cohorts, not physical plexes: several physical mixtures can share a chemistry scheme. Establish compatibility for shared processing, including fractionation/chromatography where relevant. Do not guess compatibility from filenames.

Keep three decisions separate:

| Decision | Governing information |
| --- | --- |
| Which runs may share a quantification call? | Compatible label scheme and processing configuration |
| Which runs may be aligned/linked? | Corresponding fractions within a validated chromatographic/fractionation context |
| Which measurements are summed? | SDRF fraction-group/channel/sample relationships |

The helper must preserve ordered `(run, mzML, ID)` records and all original-to-local mappings. Validate duplicates, missing records and consistent sample identities, beyond merely counting channels.

**Acceptance:** Deterministic cohort manifests and tool designs pass duplex/triplex, fraction, label-swap and reordered-input tests. Every output channel can be traced to its original run and sample.

### Step 9 — Compare MS1LabeledWorkflow against the strengthened reference

**Change:** Use the same input preparation, database and search results where their contracts allow reuse. Run v4's quantification approach into a separate destination. Pin the executable/container and save its effective parameters.

First compare per-run outputs to limit differences caused by inference scope. Then compare multiple compatible runs and real fractions. Explicitly control protein summarization, inference population/scope, mapping and linking tolerances, missing-channel behavior and normalization.

Record remaining algorithm differences rather than requiring false numerical equivalence. Compare raw peptide ratios before normalized ratios or protein summaries. Keep match-between-runs disabled initially, matching the inspected integrated-tool default; validate any later identification transfer separately.

**Acceptance:** Quantitative differences have identified causes; no unexplained channel swaps, incompatible matches or assay errors remain. The candidate completes with the chosen container, and export contents are checked rather than just file existence.

**Decision:** If this passes, replace current's manual quantification stage with the integrated call, retaining the original manual reference in version control. Choose one maintained route before implementing the production Nextflow branch.

### Step 10 — Repair manual linking only if a concrete requirement remains

This is conditional work, not a prerequisite for adopting a validated v4 route. Reasons might include measured resource limitations or a scientifically necessary operation unavailable in the integrated tool.

If pursuing the manual route, address all of the following together:

1. Build validated linking groups instead of using `Fraction` alone.
2. Normalize only the relevant isotope-label state for matching; preserve other modifications, original labeled sequences and channel provenance.
3. Enable identification-aware matching and select justified m/z/RT tolerances.
4. Verify remapping of identification run references, `map_index`, subelements and channels.
5. Restore and validate `labeled_MS1` semantics after checking that the map contents satisfy that contract. Changing the XML attribute alone is insufficient.
6. Preserve fraction/sample metadata through the final merge/export.
7. Reproduce the conflicting-peptide fixture and prove that intensities cannot migrate to the winning peptide.
8. Check equivalent peptides identified in different SILAC channels, mixed-plex compatibility, ambiguous features and missing channels.

Use separate evidence for alignment quality and linking correctness. Successful RT alignment does not guarantee valid feature matching.

## 6. Preparing for Nextflow

### Step 11 — Freeze narrow contracts and select the process boundaries

Begin this after the core metadata and quantitative behavior are testable; do not wait to build an elaborate Bash scheduler. A small Nextflow proof can live alongside the quantms development branch and reuse its modules from the start.

For the recommended integrated route, the process boundaries are approximately:

```text
SDRF → validation / canonical SILAC metadata
RAW or mzML → shared input preparation
per-run prepared spectra → shared identification / rescoring
paired spectra + IDs + cohort design → MS1LabeledWorkflow
consensus + original metadata/mapping → validated quantms exports / QC
```

An MS1LabeledWorkflow task intentionally contains multiple scientific operations. This follows the existing quantms high-level LFQ pattern. Its coarser task caching and memory requirements should be measured, not assumed acceptable or unacceptable.

The proposed metadata shape is conceptual, not a frozen schema:

```groovy
tuple(meta, mzml)
tuple(meta, ids)
// Join using a stable run identity; reject missing or duplicate matches.
// Group paired records by an explicit cohort key.
// Sort each group's records once, then derive mzML and ID lists together.
```

`meta` must retain the channel-to-sample mapping; a SILAC run contains multiple samples/channels and cannot always be represented by one scalar sample or condition. Keep fraction group, fraction, replicates and chemistry identity available through aggregation.

**Acceptance:** No filename parsing supplies biology, and no independent collection/positional zip determines spectra-to-ID pairing. Expected group membership is checked before a grouped task runs.

### Step 12 — Run containerized workflow contract tests

Use explicit inputs/outputs, metadata-rich tuples, process resource labels and `task.cpus`. Stage all dependencies through Nextflow inputs. Avoid repository-relative runtime paths, global Bash arrays and hardcoded `/usr/share/OpenMS` locations.

Pin a tested OpenMS container or digest that actually contains the required tools and parameters. Verify the intended identification format: the inspected quantms checkout emits `idparquet`, while these prototypes use `idXML`. Avoid adding conversion steps without checking native tool support.

Test one run, multiple out-of-order runs, a fraction group and mixed chemistry cohorts. Test failed/missing inputs, unique published outputs, restart/resume behavior and resource limits. Compare against the established Bash reference using stable biological keys.

**Acceptance:** Containerized execution reproduces the validated scientific behavior and can resume without incorrect reuse or output collisions. The workflow is ready to be wired into quantms without redesigning its metadata model.

## 7. Integration into quantms

### Step 13 — Extend the actual quantms branch points

The local quantms checkout inspected during this review is `f6605d71`; inspect it again before implementation. These are existing paths in that checkout, not a guarantee about future upstream versions:

| Existing quantms location | Integration task |
| --- | --- |
| `subworkflows/local/create_input_channel/main.nf` | Accept SILAC, validate metadata and retain chemistry plus channel/sample relationships; currently rejects this labeling mode |
| `workflows/quantms.nf` | Add SILAC routing alongside LFQ/isobaric routes |
| `subworkflows/local/id/main.nf` | Reuse shared identification/rescoring; verify SILAC compatibility of enabled optional steps |
| `modules/local/openms/comet/main.nf` | Supply validated SILAC modification/binary-group settings without rewriting generic search plumbing |
| `modules/local/openms/percolator/main.nf` | Reuse PEP output and q-value filtering with the intended FDR policy |
| `workflows/lfq.nf` | Follow the existing shared-ID → high-level quantification pattern for the new SILAC workflow |
| `modules/bigbio/qpx/openmsconsensus/main.nf` | Assess SILAC mapping/ratio support in the shared reporting route |

The existing LFQ workflow already calls `ID` followed by `PROTEOMICSLFQ`. This is why a SILAC workflow using `ID` followed by `MS1LabeledWorkflow` is the preferred initial design. Do not add a second external protein-inference stage merely because the Bash reference has one when the chosen integrated tool already performs it.

For the first integration, restrict identification to validated search-engine configurations. If only Comet has a validated SILAC modification model, reject unsupported engine selections clearly rather than silently running them.

**Acceptance:** A supported SILAC SDRF enters through normal quantms input handling. Existing LFQ/isobaric input behavior and default settings remain covered by regression tests.

### Step 14 — Complete inference, output and QC policy

Decide explicitly whether inference is cohort-wide or experiment-wide. V4 naturally produces separate inference results for different chemistry cohorts. Publish their scopes clearly; independently inferred protein-group IDs are not stable keys for concatenating results into a single experiment-wide matrix.

If experiment-wide inference across mixed chemistry is a requirement, investigate a supported OpenMS interface or upstream extension. Do not assume passing precomputed protein groups to MS1LabeledWorkflow is currently supported.

Use quantms output conventions and the shared QPX conversion route where it supports the required SILAC fields. V4's direct OpenMS QPX output is not automatically interchangeable with the QPX dataset/MuData contract used in the inspected quantms checkout. Validate original/local label and sample mappings across exports, especially after cohort-local fraction-group renumbering.

Add focused QC for channel missingness, resolved/unresolved patterns, peptide and protein raw ratios, identification coverage, fraction coverage and run consistency. Keep raw intensities/ratios available when reporting normalized values. Do not route SILAC through LFQ/isobaric statistical models without checking paired-channel and replicate semantics.

**Acceptance:** Users can trace reported quantities to runs, fractions and biological samples; exported values and QC agree. Normalization assumptions, protein grouping scope and unsupported cases are documented.

### Step 15 — Prepare an upstream contribution

Follow the current quantms contribution policy and module conventions. Add schema entries only for genuine user-facing parameters; infer experimental structure and chemistry from validated metadata. Include tested containers, resource configuration, versions, documentation, small fixtures and supported biological validation.

Split contributions into reviewable units: metadata support, shared-search parameterization, quantification routing, reporting/QC, and expanded integration validation. Recheck upstream module availability before adding new processes. Run the required quantms tests plus representative LFQ and isobaric regressions.

**Acceptance:** The contribution is explainable as a native DDA-SILAC route using shared quantms infrastructure. It does not require a second hand-maintained label design or manual workflow edits for duplex/triplex inputs.

## 8. Immediate action checklist

Recommended next commits, in order:

- [ ] Preserve the reviewed baseline and isolate current's output paths.
- [ ] Add checked preflight/manifest generation before expensive tools.
- [ ] Fix empty modification arrays and implement explicit chemistry validation.
- [ ] Make score, centroiding and protein-summarization contracts explicit.
- [ ] Retain and extend consensus fraction/sample/provenance validation.
- [ ] Add the duplex/triplex/fraction/label-swap regression fixtures.
- [ ] Extract v4's cohort/design helper and compare its outputs against the reference.
- [ ] Select the validated quantification route and test it in a pinned container.
- [ ] Implement the small Nextflow route using quantms modules, then add native input routing and reporting.

Existing lightweight checks, runnable from the repository root:

```bash
bash -n workflow_multifile_sdrf_current.sh
bash -n workflow_multifile_sdrf_ms1labeled_v4_perfile.sh
bash -n workflow_multifile_sdrf_grouped_v6_perfile.sh
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest discover -s tests -v
```

These commands do not validate the proposed future steps or establish biological correctness. Each acceptance criterion above requires its corresponding evidence before the next scientific change is accepted.
