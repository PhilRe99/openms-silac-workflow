# SILAC Development — AI Agent Project Context

> **Purpose:** Repository-level context for AI coding/research agents working on the DDA-SILAC development project.
>
> **Last context refresh:** 2026-09-14
>
> This file is a project handoff, architectural guardrail, and source index. It is intentionally more opinionated than a normal README. Read it before making workflow, metadata, OpenMS, Nextflow, or quantms changes.

---

## 0. Agent instructions: read this first

Before changing code:

1. Inspect the **current branch and current files**. This project is actively edited; this document records important decisions and review findings, but a finding may already have been fixed.
2. Run `git status` and do not overwrite unrelated user changes.
3. Prefer small, testable changes over large rewrites.
4. Distinguish:
   - **scientific correctness**
   - **metadata semantics**
   - **workflow engineering**
   - **quantms integration**
5. Do **not** jump directly from the Bash prototype to a large quantms rewrite.
6. When current upstream behavior matters, inspect the **latest quantms, OpenMS, sdrf-pipelines, and QPX code/docs** rather than relying on remembered behavior.
7. Preserve regression coverage for previously discovered bugs even if the bug appears fixed in the current branch.
8. A workflow finishing successfully is **not** sufficient validation. SILAC ratio recovery and channel semantics matter.
9. Do not silently change scientific parameters such as fragment tolerance, isotope error handling, enzyme settings, or SILAC chemistry without evidence.
10. Reuse existing quantms/bigbio/nf-core modules when appropriate instead of cloning logic into new modules.

The intended development sequence is:

```text
Bash/OpenMS prototype
        ↓
scientific validation
        ↓
generalized multi-run model
        ↓
standalone Nextflow DSL2 implementation
        ↓
quantms integration
        ↓
production QC / QPX / documentation / CI
```

---

# 1. Project goal

The project is adding a **DDA-SILAC quantitative proteomics workflow** that should eventually become a first-class SILAC route in:

- **bigbio/quantms**
- alongside the existing DDA label-free and DDA isobaric workflows
- while reusing shared DDA infrastructure wherever scientifically and technically valid

The current prototype is intentionally being built and validated outside quantms first.

The central question is no longer:

> Can OpenMS tools be chained into a working SILAC workflow?

That has been demonstrated.

The important questions now are:

1. Is the search configuration scientifically justified?
2. Does the workflow reproduce known SILAC ratios?
3. Does metadata/channel logic generalize beyond the current benchmark dataset?
4. How should duplex, triplex, fractions, replicates, and mixed designs be modeled?
5. Which steps are per-run and which belong at dataset/project level?
6. How should the validated behavior be represented in Nextflow?
7. How should it integrate into modern quantms without duplicating infrastructure?
8. Can final SILAC results be represented correctly in QPX and QC outputs?

---

# 2. Current prototype architecture

The active conceptual workflow is:

```text
SDRF
  ↓
parse_sdrf validate-sdrf
  ↓
parse_sdrf convert-openms
  ├── openms.tsv
  └── experimental_design.tsv
          ↓
profile/centroid inspection
          ↓
PeakPickerHiRes if required
          ↓
SILAC resolver / adapter
  ├── per-run SILAC configuration
  └── per-run quantification design when local channel numbering is required
          ↓
DecoyDatabase
          ↓
CometAdapter
          ↓
PeptideIndexer
          ↓
PSMFeatureExtractor
          ↓
PercolatorAdapter
          ↓
IDFilter                    # PSM-level filtering
          ↓
FeatureFinderMultiplex      # SILAC MS1 feature/multiplet detection
          ↓
IDMapper
          ↓
IDConflictResolver
          ↓
MultiplexResolver
          ↓
ProteinInference
          ↓
IDFilter                    # protein-level filtering
          ↓
ProteinQuantifier
          ↓
validated quantitative outputs
          ↓
future: QPX + pmultiqc + downstream statistical interface
```

Identification and SILAC MS1 feature detection are conceptually separable branches that meet when identifications are mapped onto detected SILAC multiplets.

---

# 3. Important repository files

The filenames below describe the latest reviewed prototype. **Check the live repository before assuming they are unchanged.**

### Active / important

```text
workflow_singlefile_sdrf.sh
resolve_silac_config.py
benchmark_silac_ratios.py
metadata/
results/
work/
logs/
data/
db/
```

### Historical / reference

```text
workflow_multifile_prototype.sh
legacy/workflow_single_file.sh
```

The old multifile prototype is useful as an architectural reference only. Do **not** treat it as a validated implementation or simply extend it without reconciling it with the corrected single-file path.

---

# 4. Metadata architecture

## 4.1 SDRF is authoritative

Do not build a second general SDRF parser inside this project.

The intended ownership is:

```text
SDRF
  ↓
sdrf-pipelines
  ├── validation
  ├── generic OpenMS-compatible metadata
  └── global experimental design
          ↓
our SILAC-specific adapter/resolver
          ↓
tool/workflow-specific SILAC configuration
```

In other words:

- **sdrf-pipelines** should own generic SDRF interpretation.
- The project should own only SILAC/OpenMS/quantms-specific translation not already handled upstream.

For values already provided by the OpenMS conversion output, prefer the converted values rather than reparsing the same metadata from the SDRF independently.

Typical `openms.tsv` fields used by the prototype include:

```text
FixedModifications
VariableModifications
PrecursorMassTolerance
PrecursorMassToleranceUnit
FragmentMassTolerance
FragmentMassToleranceUnit
DissociationMethod
Enzyme
AcquisitionMethod
Label
```

---

# 5. Critical concept: global SILAC identity vs local quantification position

This is one of the most important architectural discoveries in the project.

Never conflate:

```text
GLOBAL BIOLOGICAL CHANNEL IDENTITY
```

with:

```text
LOCAL FeatureFinderMultiplex / consensus map position
```

For a project that contains light, medium, and heavy channels globally:

```text
global:
1 = light
2 = medium
3 = heavy
```

A particular duplex run may contain only:

```text
light + heavy
```

`FeatureFinderMultiplex` sees only the channels present in that run, so its local order becomes:

```text
local:
1 = light
2 = heavy
```

Thus a valid mapping can be:

```text
global 1 light  → local 1
global 3 heavy  → local 2
```

For a triplex run:

```text
global 1 light  → local 1
global 2 medium → local 2
global 3 heavy  → local 3
```

### Rule

**Never globally renumber biological channel identity merely to satisfy one downstream OpenMS tool.**

The global design and the local quantification representation have different purposes.

The prototype therefore uses a derived per-run quantification design where necessary rather than mutating the authoritative project design.

This distinction must survive the move to Nextflow.

---

# 6. A second channel-numbering trap: numeric IDs do not always identify chemistry

A previous review found a dangerous assumption equivalent to:

```python
1 -> light
2 -> medium
3 -> heavy
```

This is not universally valid.

The sdrf-pipelines SILAC logic associated with PR #348 uses dataset-aware numbering. In a pure light/heavy SDRF, channels can be:

```text
1 = light
2 = heavy
```

while a dataset containing medium can use:

```text
1 = light
2 = medium
3 = heavy
```

Therefore:

> **Channel chemistry must be resolved from named/semantic SILAC labels, not inferred from a numeric channel identifier alone.**

Treat this as a required regression case even if current code already fixes it.

At minimum test:

```text
pure light/heavy SDRF
mixed project with duplex + triplex runs
triplex light/medium/heavy SDRF
row order permutations
missing medium in one run while medium exists elsewhere
```

---

# 7. Current canonical SILAC chemistry used by the benchmark

The PXD003327 prototype currently assumes canonical K/R SILAC chemistry:

```text
light:
  no isotopic Lys/Arg modification

medium:
  Lys4
  Arg6

heavy:
  Lys8
  Arg10
```

OpenMS/Comet-style modification mapping used in the prototype:

```text
Lys4  -> Label:2H(4) (K)
Arg6  -> Label:13C(6) (R)
Lys8  -> Label:13C(6)15N(2) (K)
Arg10 -> Label:13C(6)15N(4) (R)
```

Typical FeatureFinderMultiplex label strings:

```text
light/heavy duplex:
[][Lys8,Arg10]

light/medium/heavy triplex:
[][Lys4,Arg6][Lys8,Arg10]
```

This chemistry is sufficient for the benchmark, **not a claim that all SILAC experiments use these labels**.

A production implementation needs an explicit supported-chemistry model:

```text
SDRF label term
  → biological channel identity
  → isotope chemistry
  → OpenMS modification
  → Comet search modification
  → FeatureFinderMultiplex token
```

Unsupported chemistry should fail clearly.

---

# 8. Comet SILAC search-space handling

SILAC label modifications are currently represented as variable modifications with binary groups.

Conceptually:

```text
ordinary variable modifications -> binary group 0
medium K4/R6                  -> binary group 1
heavy K8/R10                  -> binary group 2
```

Example triplex positional group vector:

```text
0 0 0 0 1 1 2 2
```

The arrays of:

```text
variable_modifications[]
binary_modifications[]
```

are positional and must remain exactly aligned.

### Required input robustness

The project review identified cases that must remain covered:

- empty variable-modification list
- trailing separators / empty entries
- multiple fixed modifications
- modification/group length mismatch
- unsupported modification names

Normalize modification lists once, then generate all positional arrays from the same normalized representation.

---

# 9. Centroiding and file identity

Centroiding is a **data preprocessing concern**, not an SDRF chemistry concern.

Current conceptual logic:

```text
FileInfo
   ↓
profile data?
   ├── yes -> PeakPickerHiRes
   └── no  -> use input
```

A previously discovered failure came from changing the logical run name during centroiding, e.g.:

```text
Chris_Ecoli_4-1.mzML
→ Chris_Ecoli_4-1.centroided.mzML
```

Downstream metadata matching then treated it as a different run.

Preferred pattern:

```text
input:
data/mzml/Chris_Ecoli_4-1.mzML

working centroided file:
work/centroided/Chris_Ecoli_4-1.mzML
```

Preserve the basename/logical run identity across preprocessing.

This maps naturally to isolated Nextflow work directories.

---

# 10. Benchmark dataset: PXD003327

Primary development dataset:

**PXD003327 — E. coli SILAC benchmark used in the PyQuant publication**

Current relevant runs:

```text
Chris_Ecoli_4-1.mzML      duplex light/heavy
Chris_Ecoli_1-1.mzML      duplex light/heavy
Chris_Ecoli_1-2-4.mzML    triplex light/medium/heavy
```

The project is useful precisely because the dataset exposes mixed plex widths within one SDRF/project.

All currently examined files have:

```text
Fraction = 1
```

Therefore this dataset **does not validate genuine fraction aggregation**.

A separate fractionated test case is required before claiming fraction support.

---

# 11. Current quantitative benchmark snapshot

The September 11 review found usable peptide/protein outputs for all three supplied benchmark runs and evaluated median SILAC ratios with `benchmark_silac_ratios.py`.

| Run | Peptide subset | Ratio | Expected | Observed | Rows |
|---|---|---:|---:|---:|---:|
| `4-1` | K | H/L | 0.250 | 0.275 | 138 |
| `4-1` | R | H/L | 4.000 | 3.977 | 210 |
| `1-1` | K | H/L | 1.000 | 0.992 | 187 |
| `1-1` | R | H/L | 1.000 | 1.018 | 281 |
| `1-2-4` | K | M/L | 2.000 | 1.552 | 44 |
| `1-2-4` | K | H/L | 4.000 | 3.567 | 44 |
| `1-2-4` | K | H/M | 2.000 | 2.251 | 44 |
| `1-2-4` | R | M/L | 0.500 | 0.516 | 102 |
| `1-2-4` | R | H/L | 0.250 | 0.289 | 102 |
| `1-2-4` | R | H/M | 0.500 | 0.566 | 102 |

Interpretation:

- Duplex performance is encouraging.
- Some triplex ratios still deviate materially from expected values.
- In particular, the triplex K M/L median was about 22% below expectation in that snapshot.
- K- and R-containing peptide subsets can have different expected ratios in this benchmark. Do not collapse them into one assumed protein-wide fold change without understanding the experimental mixture.
- These values are a **diagnostic baseline**, not a finalized acceptance specification.

A production benchmark should report at least:

```text
expected ratio
observed peptide ratio
observed protein ratio
log2 ratio error
median absolute error
ratio distribution
quantified peptide count
quantified protein count
missing-channel rate
feature-to-ID mapping rate
```

and should define explicit pass/fail or tolerance criteria.

---

# 12. Current scientific questions / risk areas

## 12.1 Fragment tolerance vs `high_res`

The PXD003327 OpenMS conversion has provided:

```text
FragmentMassTolerance = 0.8 Da
```

while the prototype has used Comet's:

```text
-instrument high_res
```

OpenMS/CometAdapter has warned because a `0.8 Da` fragment tolerance corresponds to a very large fragment bin for a high-resolution configuration.

The workflow has used `-force` to pass this compatibility check.

### Rule

Do **not** treat `-force` as scientific validation.

Before freezing the pipeline:

- inspect the original acquisition/search configuration
- inspect the actual MS2 data/instrument behavior
- understand Comet/OpenMS fragment binning
- compare justified settings empirically
- evaluate both ID yield and quantitative ratio recovery

Do not silently replace `0.8 Da` with an arbitrary "modern-looking" number.

---

## 12.2 `isotope_error`

The prototype has used:

```text
0/1/2/3
```

This is a precursor monoisotopic-peak correction setting, not SILAC channel chemistry.

It should be benchmarked rather than assumed correct.

Compare at least a justified configuration against `off` and measure:

```text
PSMs at target FDR
unique peptides
protein IDs
FFM mapping rate
ratio accuracy
runtime
```

---

## 12.3 FeatureFinderMultiplex behavior

Validate:

```text
pair/triplet sensitivity
missing partners
singlets
mass/RT tolerances
max_nr_labelled_aas
mapping of PSMs to features
conflicting assignments
channel completion by MultiplexResolver
```

A warning involving `faims_merge_features` was seen in the prototype environment despite non-FAIMS data. Determine whether this is a harmless version/wrapper mismatch or a packaging issue before production.

---

## 12.4 Protein inference / FDR policy

Do not accidentally change score semantics.

Historical prototype branches differed in whether they used:

- Percolator q-values
- PEP scores
- per-file filtered IDs
- pooled IDs
- differing protein-inference inputs

`IDFilter -score:psm 0.01` means different things depending on the active score type.

Define the intended PSM/protein FDR and inference policy explicitly before implementing project-level merging.

---

# 13. Multifile architecture requirements

The next generalized design must not be "run the single-file script repeatedly and concatenate outputs."

Build around stable dataset/run metadata.

Recommended structure:

```text
1. Parse and validate metadata once
2. Build a project manifest
3. Generate shared database/decoys once where appropriate
4. Process each spectra file with explicit per-run chemistry/config
5. Build one deliberate dataset-level experimental/quantification design
6. Perform project-level inference/quantification where scientifically appropriate
7. Add alignment/linking only as a separately validated extension
```

The manifest should preserve at least:

```text
run/file identity
source data file
analysis mzML
fraction group
fraction
technical replicate
biological sample
global SILAC channel identity
local run channel position
channel chemistry
experimental condition
```

### Fraction semantics

Do not confuse:

```text
Fraction_Group
Fraction
technical replicate
biological replicate
run
channel
sample
```

For dataset subsets, fraction-group IDs may need to be renumbered **once at the dataset level** so they remain consecutive for OpenMS.

Do not independently map every single file's fraction group to `1` and later concatenate the resulting designs.

---

# 14. Mixed duplex/triplex datasets

PXD003327 proves that the project must not assume one plex width for the entire dataset.

Each run needs its own:

```text
present channels
chemistry
FFM label string
global -> local channel map
Comet binary groups
```

while the project still needs consistent biological/global channel semantics.

A numeric local channel such as `2` is meaningless without its run/group context because it can correspond to:

```text
heavy in a light/heavy duplex
medium in a light/medium/heavy triplex
```

---

# 15. Existing multifile prototype: do not use as the baseline without repair

The historical `workflow_multifile_prototype.sh` was found to have multiple incompatibilities with the corrected single-file path, including examples such as:

- hardcoded expected input names
- triplex chemistry applied to all files
- unsupported `PeptideIndexer -reindex false` in the tested OpenMS build
- different Percolator/IDFilter score semantics
- missing explicit `PSMFeatureExtractor`
- naive merge behavior incompatible with differing duplex/triplex search settings
- premature QPX enablement
- shared mutable output paths

The correct direction is:

> Rebuild multifile processing from the validated single-file stages and explicit metadata model.

Do not "fix around" the old prototype until its assumptions have been reconciled.

---

# 16. Shared mutable state must disappear

Repeated Bash execution has historically reused paths such as:

```text
metadata/openms.tsv
metadata/experimental_design.tsv
shared target-decoy database paths
common work filenames
```

This is unsafe for concurrency.

The generalized Bash stage should already move toward:

```text
explicit inputs
explicit outputs
per-run work paths
immutable metadata inputs
dataset-level artifacts created once
configurable threads/resources
saved logs and tool versions
```

This will make the later Nextflow translation far easier.

---

# 17. Modern quantms context

As of this context refresh, modern `bigbio/quantms`:

- is a **Nextflow DSL2** pipeline
- uses SDRF as the authoritative input
- supports the main DDA routes:
  - DDA label-free
  - DDA isobaric
- has moved DIA work to `bigbio/quantmsdiann`
- removed internal MSstats post-processing in 2026
- publishes QPX as the main DDA quantification output
- uses shared/community modules increasingly heavily

Important current changelog milestones:

```text
1.8.0:
  SDRF-only input direction
  SDRF-derived parameter cleanup
  Nextflow 26 strict-syntax work
  MSstats post-processing removed
  DIA-NN workflow removed from quantms

1.9.0:
  QPX became the primary DDA quantification output
  mzTab ceased to be the published DDA quantification artifact

1.10.0:
  additional module cleanup / shared pmultiqc migration
  HCD SDRF recognition fix
```

### Integration principle

A future SILAC route should reuse the shared DDA stack wherever interfaces and score semantics are compatible.

Likely conceptual routing:

```text
SDRF
  ↓
quantms input / metadata layer
  ↓
DDA?
  ↓
label type?
  ├── label-free -> existing LFQ branch
  ├── isobaric   -> existing ISO branch
  └── SILAC      -> new SILAC branch
```

Do not assume a Bash `idXML` interface can drop directly into an existing quantms process that currently emits another format such as idParquet. Inspect current module contracts.

---

# 18. Likely Bash -> Nextflow responsibility split

This is a planning aid, not a fixed design:

| Prototype stage | Likely future treatment |
|---|---|
| SDRF validation/conversion | reuse quantms/sdrf infrastructure |
| raw conversion | reuse existing infrastructure |
| profile detection / peak picking | reuse existing OpenMS module/process |
| SILAC metadata resolution | new metadata transformation / SILAC resolver |
| DecoyDatabase | reuse |
| Comet search | reuse/extend existing DDA search infrastructure |
| PeptideIndexer | reuse |
| PSMFeatureExtractor | reuse |
| Percolator | reuse |
| PSM FDR filtering | reuse |
| FeatureFinderMultiplex | SILAC-specific process/module |
| IDMapper | reuse or shared OpenMS module |
| IDConflictResolver | reuse/new module depending on current module availability |
| MultiplexResolver | SILAC-specific process/module |
| ProteinInference | reuse shared DDA infrastructure if semantics fit |
| ProteinQuantifier | reuse with SILAC-compatible local design/interface |
| QPX conversion | reuse current QPX stack only after SILAC semantics are validated |
| pmultiqc | extend with meaningful SILAC QC |

Always inspect the current quantms/bigbio module inventories before creating new processes.

---

# 19. Suggested future Nextflow metadata model

The Bash JSON file is a prototype interface. Do not assume it should survive as a physical artifact.

Most run-level metadata can likely live in Nextflow `meta`, for example:

```text
run_id
filename
source_file
analysis_file
acquisition_method
labelling_type
global_channel_ids
local_channel_ids
channel_names
channel_chemistry
global_to_local_channel_mapping
fixed_modifications
variable_modifications
binary_modifications
ffm_labels
precursor_tolerance
precursor_tolerance_unit
fragment_tolerance
fragment_tolerance_unit
enzyme
fraction
fraction_group
technical_replicate
sample identities
```

Only generate files where downstream tools genuinely require files, e.g. an OpenMS experimental design TSV if ProteinQuantifier still requires one.

---

# 20. QPX and output semantics

Modern quantms is QPX-oriented.

Do not enable QPX merely because OpenMS or quantms exposes a QPX-related option.

Questions that must be answered:

1. Which consensusXML is the correct final SILAC export artifact?
2. Are protein inference results actually attached to/exported with it?
3. Are channel identities preserved unambiguously?
4. Are fractions represented correctly?
5. Are sample and condition mappings preserved?
6. Does the QPX output distinguish global biological channel identity from local map position?
7. Are SILAC ratios derivable without relying on undocumented column ordering?
8. Which QC metrics should be reported through pmultiqc?

A historical review found the available resolved consensusXML preceded final protein inference, while protein q-values lived in a separate inference file. Therefore do not assume an intermediate consensusXML is automatically a complete final QPX source.

---

# 21. Statistics and normalization

Do not bake a speculative statistical model into core quantms just because SILAC commonly uses paired/channel-aware comparisons.

Modern quantms removed its internal MSstats post-processing.

The core workflow should first produce:

```text
correct quantitative measurements
correct sample/channel metadata
robust QC
interoperable QPX/statistics-ready output
```

Then determine the correct external interface for:

```text
ratio normalization
reference-channel choices
missing-channel handling
peptide -> protein aggregation
paired modeling
differential abundance
```

---

# 22. Test strategy

Every important bug found during prototype development should become a regression test.

## Metadata/unit tests

At minimum:

```text
pure light/heavy SDRF
light/medium/heavy triplex
mixed duplex + triplex project
plain and structured label terms
row-order permutations
missing medium in one run
unsupported SILAC chemistry
duplicate channels
ambiguous input-file matching
multiple fixed modifications
empty variable-modification list
global -> local channel mapping
fraction-group renumbering for subsets
```

## Workflow/integration tests

At minimum:

```text
already-centroided mzML
profile mzML requiring PeakPickerHiRes
duplex run
triplex run
multiple runs
mixed duplex/triplex dataset
genuinely fractionated dataset
technical replicates
second independent SILAC dataset
```

## Scientific regression tests

Do not only assert exit code 0.

Track:

```text
PSM count at target FDR
peptide IDs
protein IDs
FFM feature count
ID-to-feature mapping rate
quantified peptide count
quantified protein count
missing-channel rate
known ratio recovery
ratio error distribution
```

---

# 23. Current recommended development priorities

Use the current live repository state to verify which of these are already completed.

### Priority 1 — lock down channel semantics

Ensure named SILAC labels determine chemistry and keep global biological identity separate from local FFM numbering.

### Priority 2 — justify search parameters

Resolve the fragment-tolerance / `high_res` issue and benchmark provisional settings such as `isotope_error`.

### Priority 3 — strengthen quantitative validation

Turn the existing PXD003327 ratio script into a reproducible regression benchmark with explicit channel mapping and acceptance criteria.

### Priority 4 — complete robust serial multifile processing

Start with the two duplex runs, then mixed duplex/triplex, while preserving a single project-level metadata model.

### Priority 5 — add a genuinely fractionated dataset

PXD003327 cannot validate fraction aggregation because the current files all use `Fraction=1`.

### Priority 6 — test a second independent SILAC project

PXD02237 has previously been considered as a candidate. Re-evaluate whether it is appropriate before adopting it.

### Priority 7 — stabilize output contracts

Decide exactly which artifacts represent:

```text
validated IDs
resolved SILAC features
protein inference
peptide quantification
protein quantification
QPX export input
QC
```

### Priority 8 — only then migrate proven behavior to Nextflow

Implement a standalone SILAC DSL2 proof of concept before broad quantms integration.

---

# 24. Toolchain snapshot from the September 11 review

This is historical environment information, not a permanent dependency specification:

```text
OpenMS:
3.6.0-pre-nightly-2026-09-01
revision cddd1e8

sdrf-pipelines:
0.1.7.dev43

Python used successfully for benchmark:
<conda env>/envs/silac/bin/python
```

Comet and Percolator executables were locally referenced under the OpenMS third-party installation path.

### Production rule

Pin and record the actually tested versions in the workflow/container/test environment. Do not rely on local system paths in the eventual Nextflow/quantms implementation.

---

# 25. Important upstream dependency: sdrf-pipelines PR #348

As of **2026-09-14**, PR #348 is still open:

**"Fix OpenMS SILAC designs and add multi-channel regression tests"**

It is highly relevant because it addresses:

- SILAC label normalization
- correct per-file channel mapping
- duplex/triplex channel numbering
- shared-reference/fraction-group behavior
- labeled `Sample` columns
- invalid mixed/duplicate metadata
- regression tests that load generated designs with OpenMS

The PR describes rules including:

```text
light/heavy:
  1/2

when medium exists:
  light/medium/heavy = 1/2/3

missing medium in another file must not renumber heavy incorrectly
```

### Agent rule

Before relying on this behavior:

1. check whether PR #348 has merged
2. identify the released `sdrf-pipelines` version containing it
3. check which version quantms pins
4. remove/localize temporary workarounds when upstream behavior is available
5. preserve regression tests during that transition

---

# 26. Known file/path matching risks

Historical code used inconsistent matching between:

```text
URI
Spectra_Filepath
comment[data file]
basename
stem
full path
```

Define one explicit identity rule.

Recommended conceptual distinction:

```text
source URI/path      = provenance
logical run filename = metadata identity
analysis path        = current working artifact
run_id               = stable workflow identity
```

Reject ambiguous matches rather than selecting the first basename collision.

Also avoid changing into a metadata directory and reopening only an SDRF basename; preserve the exact input path.

---

# 27. Working definitions

### Run / spectra file

One LC-MS acquisition represented by one raw/mzML input.

### SILAC channel

One isotopic labeling state present in a run, e.g. light, medium, heavy.

### Plex width

Number of SILAC channels in a particular run, e.g. duplex or triplex.

### Fraction

One physical fraction from a fractionated sample/mixture.

### Fraction group

OpenMS grouping used to associate fractions belonging to the same sample/run group.

### Technical replicate

Repeated analytical measurement of the same biological material/design.

### Biological sample

The experimental biological entity represented in the channel/design.

### Global channel identity

Dataset-level biological/chemical channel meaning.

### Local channel position

Run-specific order used by FFM/consensus maps after considering only channels present in that run.

---

# 28. Things agents must not do

Do not:

- rewrite the full project into Nextflow before the scientific prototype is validated
- create a second general SDRF parser
- infer SILAC chemistry from numeric channel ID alone
- overwrite the global experimental design to satisfy FFM-local numbering
- assume one plex width for the entire dataset
- assume local channel `2` always means medium or always means heavy
- treat successful execution as quantitative validation
- optimize only PSM counts while ignoring ratio accuracy
- silently change fragment tolerance or isotope settings
- use `-force` as evidence that a Comet configuration is scientifically correct
- concatenate independently renumbered per-file experimental designs
- assume PXD003327 validates fraction handling
- re-enable QPX without validating channel/sample/protein semantics
- use old multifile prototype behavior as authoritative
- hardcode local Comet/Percolator binary paths in production
- duplicate an existing quantms/bigbio/nf-core module without checking first
- assume old quantms architecture still exists
- assume an open upstream PR is already present in released dependencies

---

# 29. Things agents should preserve

Preserve these architectural rules unless new evidence explicitly justifies changing them:

1. SDRF is the project-level metadata source of truth.
2. sdrf-pipelines owns generic SDRF/OpenMS conversion.
3. SILAC-specific translation is a separate downstream concern.
4. Global biological channel identity and local FFM channel position are separate concepts.
5. Centroiding is separate from metadata interpretation.
6. Logical mzML/run identity must survive preprocessing.
7. Bash JSON is a prototype interface, not necessarily a final artifact.
8. Nextflow `meta` should carry metadata when a file is not required.
9. Existing quantms/bigbio/nf-core infrastructure should be reused where interfaces fit.
10. Scientific correctness comes before architectural optimization.
11. Known-ratio recovery is a primary validation target.
12. Mixed duplex/triplex support is a core requirement, not an edge case.
13. Fractions/replicates must be modeled explicitly.
14. QPX/output semantics must be validated, not assumed.

---

# 30. Relevant upstream links

## quantms

- Repository: https://github.com/bigbio/quantms
- README: https://github.com/bigbio/quantms/blob/master/README.md
- Changelog: https://github.com/bigbio/quantms/blob/master/CHANGELOG.md
- Schema: https://github.com/bigbio/quantms/blob/master/nextflow_schema.json
- Contributing guide: https://github.com/bigbio/quantms/blob/master/.github/CONTRIBUTING.md
- Issues: https://github.com/bigbio/quantms/issues
- Releases: https://github.com/bigbio/quantms/releases

## SDRF ecosystem

- sdrf-pipelines: https://github.com/bigbio/sdrf-pipelines
- SILAC/OpenMS PR #348: https://github.com/bigbio/sdrf-pipelines/pull/348
- SDRF Proteomics metadata specification repository: https://github.com/bigbio/proteomics-sample-metadata
- Annotated SDRFs: https://github.com/bigbio/sdrf-annotated-datasets
- PXD003327 annotated SDRF directory: https://github.com/bigbio/sdrf-annotated-datasets/tree/main/datasets/PXD003327
- SDRF templates: https://github.com/bigbio/sdrf-templates

## OpenMS

- Main project: https://github.com/OpenMS/OpenMS
- TOPP documentation: https://openms.de/doxygen/nightly/html/TOPP_documentation.html
- FeatureFinderMultiplex: https://openms.de/documentation/html/TOPP_FeatureFinderMultiplex.html
- MultiplexResolver: https://openms.de/documentation/html/TOPP_MultiplexResolver.html
- ProteinQuantifier: https://openms.de/documentation/html/TOPP_ProteinQuantifier.html
- CometAdapter source: https://github.com/OpenMS/OpenMS/blob/develop/src/topp/CometAdapter.cpp
- ExperimentalDesign validation source: https://github.com/OpenMS/OpenMS/blob/develop/src/openms/source/METADATA/ExperimentalDesign.cpp

Useful TOPP tools to inspect by name in current OpenMS docs:

```text
PeakPickerHiRes
DecoyDatabase
CometAdapter
PeptideIndexer
PSMFeatureExtractor
PercolatorAdapter
IDFilter
FeatureFinderMultiplex
IDMapper
IDConflictResolver
MultiplexResolver
ProteinInference
ProteinQuantifier
```

## Benchmark / scientific references

- PRIDE PXD003327: https://www.ebi.ac.uk/pride/archive/projects/PXD003327
- PyQuant paper (open access): https://pmc.ncbi.nlm.nih.gov/articles/PMC4974355/

## QPX / output ecosystem

- QPX repository: https://github.com/bigbio/qpx
- quantms-utils: https://github.com/bigbio/quantms-utils
- quantms DIA sibling project: https://github.com/bigbio/quantmsdiann

## Related workflow reference

- nf-core/mhcquant: https://github.com/nf-core/mhcquant

Use related workflows for engineering ideas, not as proof that their grouping or quantification semantics are correct for this SILAC implementation.

---

# 31. Suggested reading order for a new AI agent

For an agent entering the project cold:

```text
1. This file
2. git status / git log / current README
3. current workflow_singlefile_sdrf.sh
4. current resolve_silac_config.py
5. current benchmark_silac_ratios.py
6. current generated config/design examples
7. latest saved logs / quantitative outputs
8. sdrf-pipelines PR #348 status
9. current quantms CHANGELOG + relevant workflow/module code
10. current OpenMS docs for each tool being changed
```

If implementing multifile support, additionally inspect:

```text
current global experimental design
fraction/sample tables
all run-specific channel mappings
historical workflow_multifile_prototype.sh only as a non-authoritative reference
```

If implementing quantms integration, inspect:

```text
main.nf
workflows/
subworkflows/
modules/
nextflow_schema.json
tests/
conf/
current DDA LFQ/ISO routing
QPX conversion modules
pmultiqc inputs
container versions
```

---

# 32. Definition of "done" for the major milestones

## A. Single-run scientific baseline

Done only when:

```text
duplex and triplex complete
channel chemistry is correct
search parameters are justified
known ratios are reproduced within defined tolerances
outputs are understood
regression tests exist
```

## B. General multifile SILAC baseline

Done only when:

```text
multiple runs are processed from one project design
mixed plex widths work
fractions/replicates are modeled correctly
global/local channel identity is preserved
project-level inference policy is defined
no shared mutable per-run state exists
quantitative benchmark still passes
```

## C. Standalone Nextflow implementation

Done only when:

```text
scientific behavior matches validated Bash baseline
process interfaces are explicit
containers/versions are pinned
metadata model is clear
nf-test/integration coverage exists
run isolation/concurrency works
```

## D. quantms integration

Done only when:

```text
SILAC is routed as a proper DDA quantification type
shared DDA infrastructure is reused appropriately
SDRF-only input works
QPX output preserves SILAC semantics
QC is meaningful
schema/docs/tests are included
backward compatibility is maintained
maintainer expectations are met
```

---

# 33. Final project principle

The project should not optimize for "the shortest path to a green workflow."

It should optimize for:

```text
scientifically defensible SILAC quantification
+
correct experimental metadata semantics
+
reproducible workflow engineering
+
clean integration into the current quantms architecture
```

When those goals conflict, stop and make the assumption explicit rather than hiding it in hardcoded configuration.
