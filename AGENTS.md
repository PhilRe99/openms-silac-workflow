# AGENTS.md — quantms DDA-SILAC Development

## 1. Project Mission

This repository is part of a project to add **native DDA-SILAC support to `bigbio/quantms`**.

The final deliverable is **not** a standalone Bash pipeline. The existing Bash/OpenMS workflow is a **scientific prototype and reference implementation** used to understand the required OpenMS operations, metadata, label handling, inputs/outputs, and biological validation before integrating the functionality into the Nextflow-based quantms codebase.

The intended end state is a new **DDA-SILAC quantification route** in quantms alongside the existing DDA-LFQ and DDA-isobaric routes, while reusing as much of the existing quantms infrastructure as possible.

Primary upstream project:

- quantms: https://github.com/bigbio/quantms
- sdrf-pipelines: https://github.com/bigbio/sdrf-pipelines
- OpenMS: https://github.com/OpenMS/OpenMS
- OpenMS TOPP documentation: https://openms.de/documentation/
- nf-core / Nextflow conventions should be followed where quantms already follows them.

---

## 2. Project Scope

### In scope

The project includes:

1. **SDRF-driven DDA-SILAC metadata interpretation**
   - Detect SILAC experiments from SDRF metadata.
   - Extract the generic OpenMS/quantms parameters already represented by `sdrf-pipelines`.
   - Derive the additional SILAC-specific information that generic `convert-openms` does not fully expose.
   - Determine SILAC plex/channel structure from metadata rather than hardcoding it.
   - Map semantic labels such as light / medium / heavy to the concrete OpenMS modification chemistry needed by search and quantification tools.
   - Keep file-to-channel relationships explicit and stable.

2. **DDA peptide identification**
   - Reuse quantms identification infrastructure where possible.
   - Support the modifications and search constraints required by SILAC.
   - Preserve correct PSM rescoring and FDR control.

3. **MS1 SILAC feature detection and multiplex resolution**
   - Detect SILAC isotopic feature patterns in MS1.
   - Map peptide identifications to MS1 features.
   - Resolve competing identifications/features.
   - Resolve the multiplex into light/medium/heavy channels.

4. **Protein inference and protein-level SILAC quantification**
   - Aggregate identified and resolved peptide features.
   - Produce interpretable protein-level quantitative outputs.

5. **Multi-file / multi-run / fraction-aware execution**
   - The final workflow must not be limited to one mzML file.
   - Nextflow should scatter file-level work naturally and combine results only where scientifically appropriate.
   - Fractions, technical replicates, biological replicates, samples, and runs must remain distinguishable.

6. **Nextflow / quantms integration**
   - Implement SILAC as a native workflow branch or subworkflow in quantms.
   - Reuse existing quantms modules/processes for shared steps.
   - Add only the SILAC-specific processes or parameterization that are actually required.
   - Follow quantms/nf-core conventions for processes, channels, containers, resources, schema, tests, and documentation.

7. **Testing and biological validation**
   - Validate metadata transformations.
   - Validate process wiring and file contracts.
   - Validate duplex and triplex behavior.
   - Validate multi-file behavior.
   - Compare quantitative output against datasets with known or expected SILAC ratios where possible.

8. **QC and downstream quantitative interpretation**
   - Expose useful SILAC-specific QC.
   - Preserve a path toward normalization and differential abundance/statistical analysis.
   - Keep downstream statistics compatible with quantms conventions rather than building an unrelated analysis framework.

---

## 3. Explicit Non-Goals

Unless the task explicitly changes the project scope, do **not** expand the project into:

- DIA-SILAC or plexDIA support.
- Reimplementation of the entire quantms identification workflow.
- Rewriting existing quantms LFQ or isobaric workflows.
- A permanent standalone Bash pipeline.
- A new general-purpose proteomics metadata standard.
- Custom handling of every conceivable metabolic-labeling chemistry before the core SILAC path works.
- Premature support for arbitrary N-plex experiments when duplex/triplex SILAC is not yet validated.
- Large-scale statistical framework development before the core identification/quantification path is correct.
- GUI development.

The goal is a focused, maintainable **DDA-SILAC extension to quantms**.

---

## 4. Current Development Strategy

The project is intentionally being developed in layers.

### Layer A — OpenMS/Bash scientific prototype

The local prototype repository has been used to validate the scientific sequence of OpenMS tools and determine the metadata required by each step.

This layer is useful for:

- understanding OpenMS behavior;
- checking command-line parameters;
- testing individual files quickly;
- checking whether duplex/triplex mappings are scientifically correct;
- producing transparent intermediate files;
- debugging metadata before Nextflow adds orchestration complexity.

It is **not** the final architecture.

### Layer B — SDRF → canonical SILAC configuration

Metadata should increasingly be derived from SDRF rather than from manually maintained label TSVs or hardcoded Bash values.

The current architecture is conceptually:

```text
SDRF
  │
  ├── validate-sdrf
  │
  ├── convert-openms
  │      ├── openms.tsv
  │      └── experiment design
  │
  └── SILAC-specific metadata resolution
         └── canonical SILAC config
                ├── plex
                ├── label channels
                ├── label chemistry
                ├── search modifications
                ├── binary modification groups where required
                └── file/channel mapping
```

A temporary compatibility shim has been used during development to emit an explicit mapping with fields conceptually equivalent to:

```text
Spectra_Filepath
Label
Label_Name
```

This makes label semantics explicit before the SILAC resolver builds stable `label_channels`.

Treat this shim as a **transitional interface**, not something that must necessarily survive in the final quantms implementation.

### Layer C — Multi-file prototype

The prototype is moving from single-file correctness toward multi-file SDRF-driven execution.

Important rule:

> Multi-file support is not just "run the single-file script in a loop."

The workflow must retain experimental structure and know when files are:

- separate LC-MS runs;
- fractions from a larger sample/run grouping;
- technical replicates;
- biological replicates;
- different samples or conditions.

### Layer D — Nextflow implementation

Once the metadata contracts and scientific steps are stable enough, move the implementation into Nextflow.

The Nextflow implementation should:

- accept channels containing metadata + files;
- scatter file-local work;
- preserve metadata tuples;
- join/combine only at scientifically valid boundaries;
- use explicit process input/output contracts;
- avoid global mutable state;
- make intermediate metadata inspectable;
- use containers rather than relying on a manually configured local Conda environment.

### Layer E — quantms integration

The final phase is integration into quantms rather than maintaining a parallel workflow.

The guiding principle is:

> Reuse generic quantms functionality; add SILAC-specific behavior only where SILAC actually diverges.

---

## 5. Current Metadata Decisions

### SDRF is the source of truth

Long term, users should not have to provide:

- a hand-written SILAC label TSV;
- a separately maintained quantification design;
- hardcoded duplex/triplex flags;
- hardcoded Comet modifications;
- hardcoded channel numbering.

These should be derived from the SDRF and normalized into a canonical internal representation.

### Generic OpenMS conversion vs SILAC-specific resolution

`sdrf-pipelines convert-openms` is useful because it provides generic OpenMS-compatible metadata such as:

- filenames / URIs;
- experimental design;
- fixed modifications;
- variable modifications;
- acquisition method;
- enzyme;
- precursor tolerance;
- fragment tolerance;
- labeling information at the generic level.

However, the SILAC workflow also needs a richer representation of **channel semantics and label chemistry**.

Do not assume that the generic `Label=SILAC` field alone is enough to run the workflow.

### Canonical internal configuration

The prototype has been moving toward a JSON configuration as a stable interface between metadata parsing and workflow execution.

The exact schema may evolve, but conceptually it should provide information like:

```json
{
  "plex": 3,
  "label_channels": [
    {
      "label": 1,
      "name": "light"
    },
    {
      "label": 2,
      "name": "medium"
    },
    {
      "label": 3,
      "name": "heavy"
    }
  ],
  "fixed_modifications": [],
  "variable_modifications": [],
  "binary_modifications": [],
  "file_channel_mapping": []
}
```

Do **not** treat this example as a frozen schema. Inspect the current repository before editing.

The important architectural idea is:

```text
raw SDRF vocabulary
        ↓
validated normalized metadata
        ↓
one explicit SILAC configuration contract
        ↓
workflow processes
```

Avoid making every downstream tool parse SDRF independently.

---

## 6. Current `sdrf-pipelines` Development Context

During local development, `sdrf-pipelines` has been installed from a pinned Git commit associated with the recent OpenMS conversion work.

The local environment previously showed:

```text
sdrf-pipelines @ git+https://github.com/bigbio/sdrf-pipelines.git@6de11d3ba1bff4c52ac2656692c6d42b620d5a74
```

Relevant development discussion has centered around:

- `validate-sdrf`
- `convert-openms`
- recent changes around OpenMS output
- regression coverage for OpenMS conversion behavior

Do not silently replace a pinned development version with the latest PyPI release when reproducing prototype behavior.

Before changing the dependency:

1. inspect the currently pinned commit;
2. determine whether the required upstream changes have been merged/released;
3. run the metadata regression tests;
4. only then update the pin.

---

## 7. Scientific Workflow Reference

The Bash prototype has explored a workflow approximately equivalent to:

```text
SDRF + RAW/mzML + FASTA
        │
        ▼
Metadata validation / parsing
        │
        ▼
RAW → mzML if required
        │
        ▼
Centroiding if required
        │
        ├───────────────────────────────┐
        ▼                               ▼
Peptide identification           MS1 SILAC feature detection
        │                               │
        ▼                               │
PeptideIndexer                         │
        │                               │
        ▼                               │
PSMFeatureExtractor                    │
        │                               │
        ▼                               │
PercolatorAdapter                      │
        │                               │
        ▼                               │
PSM FDR filtering                      │
        │                               │
        └──────────────┬────────────────┘
                       ▼
                    IDMapper
                       │
                       ▼
                IDConflictResolver
                       │
                       ▼
                 MultiplexResolver
                       │
                       ▼
                 ProteinInference
                       │
                       ▼
                 ProteinQuantifier
                       │
                       ▼
              SILAC QC / ratio outputs
                       │
                       ▼
          normalization / statistics
```

This is a **scientific reference DAG**, not a command to reproduce each box as a new quantms process.

Before implementing a process, check whether quantms already performs the equivalent step.

---

## 8. Important OpenMS Components

The prototype has specifically investigated the following tools.

### CometAdapter

Role:

- DDA database search.
- Produces peptide-spectrum matches.

SILAC concerns:

- label chemistry must be translated into valid Comet/OpenMS modifications;
- fixed vs variable labeling must reflect the experiment;
- binary modification groups may be needed to model mutually constrained label states correctly;
- do not invent label modifications from the words `light`, `medium`, or `heavy` without chemistry-aware mapping.

### PeptideIndexer

Role:

- maps identified peptide sequences back to proteins;
- establishes peptide/protein relationships required downstream.

### PSMFeatureExtractor

Role:

- adds PSM features used for rescoring.

### PercolatorAdapter

Role:

- statistical PSM rescoring and target/decoy error estimation.

### IDFilter

Role:

- filters identifications according to score/FDR criteria.

The prototype may use `IDFilter` at more than one logical boundary. Do not remove a filtering step merely because the same executable appears twice; first determine whether the two calls operate on different objects/stages.

### FeatureFinderMultiplex

Role:

- finds related MS1 feature patterns corresponding to multiplexed isotope-labeled peptides.

This is one of the central SILAC-specific quantification steps.

### IDMapper

Role:

- maps peptide identifications to detected MS1 features.

### IDConflictResolver

Role:

- resolves conflicting peptide assignments.

### MultiplexResolver

Role:

- resolves multiplex features into interpretable labeled channels.

### ProteinInference

Role:

- infers protein-level relationships from peptide identifications.

### ProteinQuantifier

Role:

- aggregates peptide/feature quantitative information to proteins.

---

## 9. Search and Quantification Are Distinct

Do not conflate:

1. **the modification model needed to identify labeled peptide spectra**, and
2. **the MS1 mass-spacing model used to quantify SILAC partners**.

Both depend on label chemistry, but they are not the same computation.

The metadata layer should therefore expose enough normalized information to configure both sides consistently.

---

## 10. SILAC Label Semantics

### Never assume channel meaning from an integer alone

A label ID such as:

```text
1
2
3
```

is only useful when connected to semantic and chemical meaning.

Maintain explicit mappings such as:

```text
1 → light
2 → medium
3 → heavy
```

or the equivalent structure derived from the SDRF.

### Do not hardcode duplex/triplex globally

The earlier prototype distinguished duplex and triplex dynamically.

Preserve that behavior.

Expected behavior:

```text
SDRF
  ↓
determine labels actually present
  ↓
derive plex
  ↓
derive channel map
  ↓
configure search + FeatureFinderMultiplex consistently
```

### Chemistry must be explicit

For example, different SILAC experiments may use different heavy amino-acid isotopologues.

Therefore:

- `heavy` is a semantic role;
- the actual Lys/Arg isotope modifications define the chemistry.

Do not silently assume a particular Lys/Arg pair unless it is guaranteed by validated metadata.

---

## 11. Runs vs Fractions

Agents must keep these concepts distinct.

### Run

A run is an LC-MS/MS acquisition represented by a raw/mzML data file.

### Fraction

A fraction is a separated portion of a larger sample that is measured in its own acquisition.

Thus a fraction is usually represented by its own file/run, but multiple fractional runs can belong to the same higher-level sample or fraction group.

### Consequence for workflow design

Do not treat all mzML files as independent biological samples.

Carry metadata such as:

- filename/run identity;
- fraction;
- fraction group;
- sample;
- technical replicate;
- biological replicate;
- condition;
- label channel.

through the Nextflow channels so later aggregation can happen correctly.

---

## 12. Centroiding

Centroiding must be handled deliberately.

Rules:

- Do not centroid a file simply because the workflow is SILAC.
- Do not assume all mzML files are already centroided.
- Do not blindly re-centroid already centroided spectra.
- Determine which OpenMS steps require centroided MS1 and/or MS2 data.
- Reuse quantms conversion/peak-picking logic where possible.
- Make the condition explicit and test both RAW-derived and pre-existing mzML input paths.

Feature detection is particularly sensitive to appropriate MS1 peak representation.

---

## 13. Relationship to Existing quantms

As of the current project work, quantms already provides major shared infrastructure for DDA workflows, including:

- RAW conversion;
- peptide identification;
- PSM rescoring;
- FDR control;
- protein inference;
- QC/reporting;
- Nextflow orchestration;
- containers;
- nf-core-style process/resource conventions;
- SDRF-driven input handling.

The SILAC implementation should **reuse these layers** rather than duplicate them.

Conceptually:

```text
                         ┌── DDA-LFQ branch
shared DDA upstream ─────┼── DDA-Isobaric branch
                         └── DDA-SILAC branch   ← this project
```

The exact branch point must be determined from the current quantms code, not guessed from an old diagram.

---

## 14. Nextflow Design Principles

When moving prototype logic into Nextflow:

### Prefer metadata-rich tuples

For example, prefer values conceptually like:

```groovy
tuple(meta, mzml)
```

over disconnected channels that must later be zipped by filename.

### Preserve file-local parallelism

Typical file-local operations should run independently per run when scientifically valid.

### Group explicitly

When a downstream process needs multiple runs/fractions together, group using real metadata keys rather than filename conventions.

### Do not parse filenames to infer biology

A filename may be convenient for debugging but is not the authoritative source of:

- condition;
- replicate;
- fraction;
- SILAC channel;
- sample identity.

Use SDRF-derived metadata.

### Avoid Bash-global state

Do not port constructs such as global arrays or temporary shell variables directly into Nextflow architecture.

Represent configuration as:

- params;
- metadata maps;
- tuples;
- structured files;
- value channels.

### Use native quantms conventions

Before adding a new module:

1. inspect existing local modules;
2. inspect existing nf-core/bigbio modules;
3. reuse an existing module if its interface is adequate;
4. create a SILAC-specific module only when necessary.

---

## 15. Do Not Translate the Bash Workflow Literally

A direct conversion like:

```text
one Bash command
      ↓
one new Nextflow process
```

is **not** the default strategy.

Some prototype steps may already exist inside:

- quantms modules;
- quantms subworkflows;
- OpenMS wrapper modules;
- generic database-search or inference components.

The prototype is a scientific specification.

The quantms codebase determines the implementation architecture.

---

## 16. Expected Final User Experience

The target user experience should be close to normal quantms usage.

Conceptually:

```bash
nextflow run bigbio/quantms \
  --input project.sdrf.tsv \
  --database proteins.fasta \
  --outdir results \
  -profile <container-profile>
```

For a correctly annotated DDA-SILAC SDRF, the workflow should be able to:

1. validate the input;
2. recognize the relevant acquisition/labeling mode;
3. construct the experimental design;
4. derive SILAC channel chemistry;
5. run the appropriate shared DDA identification steps;
6. run the SILAC-specific MS1 feature/multiplex steps;
7. perform protein inference/quantification;
8. produce useful quantitative output and QC;

without the user manually writing a second SILAC metadata file.

Exact CLI behavior should follow quantms conventions.

---

## 17. Development Datasets

### PXD003327

This has been an important prototype/benchmark dataset.

It has been used to investigate:

- SDRF parsing;
- SILAC modification metadata;
- duplex/triplex behavior;
- fractions/runs;
- expected quantitative ratios;
- comparison with PyQuant-related benchmark material.

Use it as a biological validation dataset where the relevant ground truth/expected ratios are known.

Do not claim a ratio is ground truth unless it is documented by the dataset/publication.

### MSV000079761

This SDRF/data combination has recently been used while moving the prototype toward multi-file SDRF execution.

It is useful for testing metadata/file matching and multi-file workflow behavior.

Do not automatically treat it as a quantitative ground-truth benchmark unless the experiment establishes such a truth.

### Other SDRFs

Other datasets such as PXD02237 have been considered during metadata testing.

Treat datasets according to the question they can answer:

- metadata regression test;
- file-layout test;
- duplex/triplex test;
- fraction test;
- biological ratio benchmark.

One dataset does not need to satisfy every role.

---

## 18. Validation Strategy

Use multiple layers of validation.

### 18.1 Metadata unit tests

Given a small SDRF fixture, assert:

- detected labeling mode;
- plex;
- channel names;
- channel order;
- file/channel mapping;
- fixed modifications;
- variable modifications;
- SILAC-specific modifications;
- tolerances;
- enzyme.

Metadata bugs should be caught before running mass-spectrometry tools.

### 18.2 Interface/contract tests

For every process, verify:

- expected file type enters;
- expected file type exits;
- metadata tuple is preserved;
- basename/run identity is preserved;
- optional files are handled intentionally.

### 18.3 Scientific tool tests

Test representative commands on small data and verify:

- non-empty output;
- expected identification fields;
- expected feature counts where meaningful;
- label channels are present;
- FDR thresholds are applied to the intended score;
- resolved features map to identifications.

### 18.4 Duplex/triplex tests

At minimum, verify:

- duplex configuration;
- triplex configuration;
- correct number of channels;
- stable channel semantics;
- appropriate tool configuration for both cases.

### 18.5 Multi-file tests

Verify:

- multiple mzML files do not overwrite each other's results;
- files are paired with correct SDRF records;
- fractions remain grouped correctly;
- technical/biological replicate metadata survives;
- aggregation occurs at the intended stage.

### 18.6 Biological validation

Where expected ratios are known, compare:

- peptide ratios;
- protein ratios;
- direction of fold change;
- ratio error/distribution;
- missingness by channel;
- reproducibility across runs/fractions.

A workflow that exits successfully is not automatically scientifically correct.

---

## 19. Definition of Done for the Core Project

The core DDA-SILAC integration is successful when all of the following are true:

- [ ] quantms accepts a valid SILAC SDRF through its normal input path.
- [ ] the metadata path derives the required SILAC configuration automatically.
- [ ] duplex and triplex experiments are handled without editing workflow code.
- [ ] multiple files/runs are handled correctly.
- [ ] fractions are represented correctly.
- [ ] existing quantms DDA identification logic is reused where appropriate.
- [ ] SILAC-specific MS1 feature detection and multiplex resolution run correctly.
- [ ] protein-level quantitative outputs are produced.
- [ ] output filenames cannot silently overwrite one another across runs.
- [ ] representative data passes biological ratio checks.
- [ ] test fixtures exist for metadata and workflow behavior.
- [ ] parameters are represented in the quantms schema where user-facing configuration is needed.
- [ ] containerized execution works.
- [ ] documentation explains supported SILAC assumptions and outputs.
- [ ] existing LFQ/isobaric workflows are not broken.

---

## 20. Phased Milestones

### Milestone 1 — Metadata contract

Goal:

> One SDRF can deterministically produce the complete normalized configuration required by the SILAC workflow.

Deliverables:

- validated SDRF;
- OpenMS conversion output;
- explicit SILAC channel mapping;
- canonical config;
- metadata tests.

### Milestone 2 — Single-file scientific correctness

Goal:

> One file can run end-to-end with no manually hardcoded SILAC settings.

Validate:

- search;
- rescoring/FDR;
- FeatureFinderMultiplex;
- mapping/resolution;
- protein quantification;
- expected ratios where available.

### Milestone 3 — Multi-file correctness

Goal:

> Multiple files, runs, and fractions execute without losing experimental structure.

Validate:

- correct scatter/gather behavior;
- no overwrites;
- correct grouping;
- correct protein-level aggregation.

### Milestone 4 — Nextflow prototype

Goal:

> Express the validated dataflow in Nextflow with explicit channels and process contracts.

Do not optimize prematurely.

### Milestone 5 — quantms-native integration

Goal:

> Replace prototype duplication with quantms modules/subworkflows and add the DDA-SILAC branch.

Tasks include:

- branch selection;
- modules/subworkflows;
- schema;
- config/resources;
- containers;
- tests;
- docs;
- QC integration.

### Milestone 6 — Robust validation and upstream-ready contribution

Goal:

> Demonstrate scientific correctness and software maintainability strongly enough for upstream review.

---

## 21. Coding-Agent Operating Rules

When an AI agent works in this repository, follow these rules.

### Before modifying anything

Always inspect:

```bash
git status
git branch --show-current
git log --oneline -n 10
find . -maxdepth 2 -type f | sort
```

Then inspect the specific workflow/scripts/modules involved.

Do not assume an older chat snapshot is identical to the current checkout.

### Preserve working states

Do not delete or rewrite a known-working prototype merely because a cleaner architecture is possible.

Prefer:

- new commits;
- small patches;
- reversible refactors;
- tests before cleanup.

### Do not overwrite scientific results

Every run/file must have unique output paths.

Never introduce output names that can collide across:

- runs;
- fractions;
- samples;
- plexes.

### Make assumptions visible

If a step depends on an assumption such as:

- `Label 1 == light`;
- all files are centroided;
- every run is triplex;
- Lys/Arg label chemistry is fixed;
- one file corresponds to one biological sample;

stop and verify the assumption from metadata or code.

### Do not silently weaken validation

If metadata is ambiguous, fail with a useful message rather than guessing a label chemistry.

### Prefer deterministic transformations

The same validated SDRF should produce the same normalized SILAC configuration.

### Keep interfaces narrow

Prefer:

```text
SDRF parser → canonical config → workflow
```

over:

```text
SDRF parser A → shell variable
SDRF parser B → tool-specific file
SDRF parser C → another mapping
...
```

---

## 22. Bash Prototype Conventions

The prototype has used Bash for transparent scientific debugging.

When editing prototype scripts:

- use `set -euo pipefail`;
- quote paths;
- use arrays for argument lists;
- avoid `eval`;
- keep outputs under predictable `work/` and `results/` structures;
- derive basenames safely;
- print the major processing stage;
- fail early on missing inputs;
- validate generated JSON/TSV before expensive tools run.

`jq` is acceptable and has been preferred for clean JSON extraction in the prototype.

For example, structured arrays should be read as arrays rather than flattened into a shell string.

However:

> Do not introduce `jq` into the final Nextflow architecture when native Nextflow/Groovy structured data is cleaner.

---

## 23. Python Metadata-Code Conventions

Metadata/resolver scripts should:

- use clear dataclasses/dicts rather than opaque positional lists;
- validate required fields;
- normalize whitespace/case only where semantically safe;
- preserve original values when useful for error reporting;
- emit deterministic ordering;
- distinguish parsing from scientific interpretation;
- contain pure helper functions that can be unit-tested without running OpenMS;
- provide actionable errors.

Avoid huge monolithic scripts that:

1. parse SDRF,
2. infer chemistry,
3. execute tools,
4. write results,

all in one function.

---

## 24. Modification Handling Rules

OpenMS/Comet modification configuration is scientifically important.

Always distinguish:

- fixed modifications;
- generic variable modifications;
- SILAC label modifications;
- terminal modifications;
- binary/mutually constrained modification groups.

Do not convert all SDRF modifications into one generic variable-mod list.

Examples previously encountered in the project include:

- Carbamidomethyl (C)
- Oxidation (M)
- Deamidated (N)
- Deamidated (Q)
- Acetyl (Protein N-term)

These are **not automatically SILAC labels**.

The SILAC chemistry must be handled separately from unrelated sample/search modifications.

---

## 25. FDR and Score Handling

Agents must not alter FDR filtering casually.

When changing Percolator/IDFilter behavior, verify:

- what score is the primary score;
- whether lower or higher is better;
- whether the value is PEP, q-value, or another score;
- whether filtering is at PSM, peptide, or protein level;
- whether an existing quantms process already performs equivalent filtering.

A parameter value of `0.01` is not meaningful without knowing the score semantics.

---

## 26. Quantification Integrity

A SILAC workflow should preserve paired-channel relationships.

Important questions at each aggregation step:

- Which light/medium/heavy features belong to the same peptide pattern?
- Which peptide feature maps to which identification?
- Are missing channels represented explicitly?
- Are intensities comparable across channels?
- Are fractions combined before or after ratio calculation?
- At what level are ratios aggregated to proteins?
- Is normalization applied before or after protein summarization?
- How are shared peptides treated?

Do not implement aggregation merely by joining tables on peptide sequence unless that is scientifically justified.

---

## 27. Downstream Statistics

The long-term scientific workflow may include:

```text
SILAC quantification
    ↓
SILAC-specific QC
    ↓
ratio normalization
    ↓
replicate-aware / paired statistical modeling
    ↓
differential protein abundance
```

But the integration should proceed in layers.

First guarantee correct:

1. metadata;
2. identification;
3. channel resolution;
4. protein quantification.

Then integrate normalization/statistics through the most compatible quantms mechanism.

Avoid building a large bespoke statistics subsystem before the quantitative core is validated.

---

## 28. Output Expectations

The exact quantms output layout should follow upstream conventions, but useful SILAC outputs will likely need to represent:

- run-level identified peptides/PSMs;
- multiplex features;
- resolved label-channel features;
- peptide-level intensities/ratios;
- protein-level intensities/ratios;
- metadata/channel mapping;
- QC summaries;
- software versions and pipeline provenance.

Intermediate files should be publishable only when useful; Nextflow work directories already preserve process intermediates during development.

---

## 29. Debugging Order

When the workflow fails, debug in this order:

1. **Input existence**
2. **SDRF validity**
3. **SDRF ↔ file matching**
4. **normalized metadata/config**
5. **plex/channel mapping**
6. **search modifications**
7. **individual OpenMS process**
8. **file-format compatibility**
9. **Nextflow channel wiring**
10. **cross-run grouping**
11. **protein aggregation/statistics**

Do not start by changing scientific parameters when the failure is actually a metadata or file-path problem.

---

## 30. Useful Questions for Agents to Ask of the Code

Before implementing any change, answer:

1. Is this behavior generic DDA behavior or SILAC-specific?
2. Does quantms already have a process for it?
3. Does the information already exist in the SDRF?
4. Is the value experimental metadata or a workflow parameter?
5. Should it be one value per project, sample, run, or channel?
6. Does the operation run per file or across a group of files?
7. At what point are fractions combined?
8. Is the output identification-level, feature-level, peptide-level, or protein-level?
9. Does the step require label chemistry or only semantic channel names?
10. Can the behavior be tested on a tiny fixture before using full raw data?

---

## 31. Documentation Rules

When adding a new user-facing parameter or behavior:

- update the Nextflow schema;
- provide help text;
- document defaults;
- explain what is inferred from SDRF;
- explain what can be overridden;
- document supported label assumptions;
- document outputs;
- add/update tests.

Do not create hidden scientific defaults with no documentation.

---

## 32. Upstream Contribution Expectations

For quantms-facing code:

- follow the current branch/contribution policy in the upstream repository;
- inspect `CONTRIBUTING.md`;
- follow process/resource labels used by the current codebase;
- add schema entries for new user-facing parameters;
- add automated tests;
- keep changes reviewable;
- avoid mixing unrelated cleanup into the SILAC feature PR.

The eventual PR should be explainable as:

> "Adds a DDA-SILAC quantification path using existing quantms DDA identification infrastructure plus SILAC-specific metadata resolution and OpenMS multiplex feature quantification."

---

## 33. Important Architectural Principle

The most important project rule is:

> **Metadata interpretation, scientific analysis, and workflow orchestration are separate concerns.**

Keep the layers conceptually separate:

```text
SDRF / experimental metadata
        ↓
metadata normalization + SILAC interpretation
        ↓
scientific process configuration
        ↓
Nextflow orchestration
        ↓
OpenMS/search/statistics tools
```

This makes the implementation testable and prevents SILAC logic from becoming scattered across shell commands and Nextflow processes.

---

## 34. Second Important Architectural Principle

> **The final implementation should be data-driven, not branch-heavy.**

Bad:

```bash
if triplex:
    run command A with hardcoded mods
elif duplex:
    run command B with different hardcoded mods
```

Better:

```text
SDRF
  ↓
normalized channel list + chemistry
  ↓
build tool arguments from structured configuration
```

Duplex/triplex differences should emerge from the data whenever possible.

---

## 35. Third Important Architectural Principle

> **Do not duplicate what quantms already solves.**

The project adds a quantification mode.

It is not an excuse to replace:

- generic raw conversion;
- generic DDA search plumbing;
- generic rescoring;
- generic FDR control;
- generic provenance;
- generic resource handling;
- generic reporting infrastructure.

Reuse those components and focus development effort on the missing SILAC semantics and MS1 multiplex quantification path.

---

## 36. Current Working Mental Model

A useful simplified view of the final architecture is:

```text
                           SDRF
                            │
                  validation / normalization
                            │
              ┌─────────────┴─────────────┐
              │                           │
       generic DDA metadata          SILAC metadata
              │                           │
              └─────────────┬─────────────┘
                            │
                       input runs
                            │
                 shared DDA identification
                            │
                 PSM rescoring + FDR
                            │
              ┌─────────────┴─────────────┐
              │                           │
       peptide identifications     MS1 multiplex features
              │                           │
              └─────────────┬─────────────┘
                            │
                   mapping / resolving
                            │
                    protein inference
                            │
                  SILAC quantification
                            │
                    QC / statistics
```

Use this as the high-level design unless current code inspection reveals a better quantms-native decomposition.

---

## 37. When Context Is Unclear

If this file conflicts with current repository code:

1. preserve current user work;
2. inspect recent Git history;
3. identify whether the code reflects a newer project decision;
4. prefer the newer explicit implementation decision;
5. update this `AGENTS.md` when the architecture changes materially.

This file is intended to evolve with the project.

---

## 38. Short Agent Summary

If an agent only reads one section, read this:

> We are extending `bigbio/quantms` with **DDA-SILAC** support.  
> The Bash/OpenMS scripts are a **prototype**, not the final architecture.  
> **SDRF is the source of truth.** Convert generic metadata with `sdrf-pipelines`, then derive the extra SILAC channel/chemistry information into one canonical configuration.  
> Reuse quantms for generic DDA identification/rescoring/FDR/infrastructure. Add the missing **SILAC MS1 FeatureFinderMultiplex → identification mapping → multiplex resolution → protein quantification** path.  
> Support duplex/triplex dynamically, preserve runs/fractions/replicates, and validate on both small metadata fixtures and real SILAC ratio datasets.  
> The final workflow must be **Nextflow-native, multi-file, containerized, tested, documented, and suitable for upstream quantms contribution**.
