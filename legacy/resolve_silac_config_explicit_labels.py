"""Single-file resolver copy with explicit SILAC identities from a two-table design.

USAGE (the same six arguments as resolve_silac_config_single.py):
    python3 resolve_silac_config_explicit_labels.py \
        metadata/openms.tsv metadata/experimental_design.tsv \
        data/mzml/Chris_Ecoli_4-1.mzML \
        metadata/silac_config_explicit_Chris_Ecoli_4-1.json \
        work/centroided/Chris_Ecoli_4-1.mzML \
        metadata/quantification_design_explicit_Chris_Ecoli_4-1.tsv

Workflow integration: replace the resolver name in the existing Python command
and keep its existing six arguments (no SDRF argument). Continue passing the
generated quantification design to ProteinQuantifier. This copy does not modify
either Bash workflow. Use separate output paths when comparing resolvers.

EXPLICIT LABELLING CHANGE:
Read light/medium/heavy from the sample table MSstats_Condition, never from a fixed numeric
label-to-chemistry dictionary. The existing chemistry preset is retained:
light = unlabelled, medium = Lys4/Arg6, heavy = Lys8/Arg10. Other isotope schemes
need a different validated preset; generic SILAC names alone do not specify it.

The experimental design must have two tables separated by a blank line. Join
file-table Sample to sample-table Sample, then parse that sample's condition:
    Sample=2 -> NT=SILAC heavy;AC=PRIDE:0000325 -> heavy -> Lys8/Arg10
This works for heavy numbered 2 or 3, regardless of row order. The original
Sample values and metadata are preserved. Chemistry and quantification labels
use one explicit light/medium/heavy ordering. The JSON channels list records
this join; source names are not inferred because this design does not carry them.

This approach requires conditions that explicitly identify SILAC channels, as in
your benchmark. Conditions such as "control" or "treated" are rejected; numeric
labels are never used as a fallback. Other datasets need explicit channel
metadata (or the original SDRF) before this resolver can support them.

This remains a SINGLE-FILE resolver: Fraction_Group is still locally renumbered.
Changes to channel handling are marked 'EXPLICIT LABELLING CHANGE' below.
"""

#AI generated script

import csv
import json
import sys
from pathlib import Path

# EXPLICIT LABELLING CHANGE: identities/order, not numeric design labels.
CHANNEL_ORDER = ("light", "medium", "heavy")

LABEL_ACCESSIONS = {
    "PRIDE:0000326": "light",
    "PRIDE:0000327": "medium",
    "PRIDE:0000325": "heavy",
}

CHANNEL_CHEMISTRY = {
    "light": [],
    "medium": ["Lys4", "Arg6"],
    "heavy": ["Lys8", "Arg10"]
}

#variable modification format required for comet
LABEL_MODIFICATIONS = {
    "Lys4": "Label:2H(4) (K)",
    "Arg6": "Label:13C(6) (R)",
    "Lys8": "Label:13C(6)15N(2) (K)",
    "Arg10": "Label:13C(6)15N(4) (R)",
}


# EXPLICIT LABELLING CHANGE: parse named labels and validate the design join.
def parse_silac_label(value):
    fields = {}
    for part in value.split(";"):
        if "=" in part:
            key, content = part.split("=", 1)
            fields[key.strip().upper()] = content.strip()
    name = fields.get("NT", value).strip().lower()
    by_name = {f"silac {channel}": channel for channel in CHANNEL_ORDER}.get(name)
    accession = fields.get("AC", "").upper()
    by_accession = LABEL_ACCESSIONS.get(accession)
    if "NT" in fields and by_name is None:
        raise ValueError(f"Unsupported SILAC label name: {value!r}")
    if accession and by_accession is None:
        raise ValueError(f"Unsupported SILAC label accession: {value!r}")
    if by_name and by_accession and by_name != by_accession:
        raise ValueError(f"Conflicting SILAC label name/accession: {value!r}")
    channel = by_name or by_accession
    if channel is None:
        raise ValueError(f"Unsupported SILAC label: {value!r}")
    return channel


def resolve_explicit_channels(experimental_design_file, raw_data_file):
    # EXPLICIT LABELLING CHANGE: join the two tables by Sample. Numeric Label
    # values only identify original file-table rows; they never select chemistry.
    with open(experimental_design_file, newline="") as f:
        lines = list(f)
    separator = next((i for i, line in enumerate(lines) if not line.strip()), None)
    if separator is None:
        raise ValueError("Expected a two-table experimental design separated by a blank line")
    file_table = csv.DictReader(lines[:separator], delimiter="\t")
    sample_lines = lines[separator + 1:]
    while sample_lines and not sample_lines[0].strip():
        sample_lines = sample_lines[1:]
    sample_table = csv.DictReader(sample_lines, delimiter="\t")
    required_file = {"Spectra_Filepath", "Label", "Sample"}
    required_sample = {"Sample", "MSstats_Condition"}
    if not required_file.issubset(file_table.fieldnames or []):
        raise ValueError(f"File table must contain {sorted(required_file)}")
    if not required_sample.issubset(sample_table.fieldnames or []):
        raise ValueError(f"Sample table must contain {sorted(required_sample)}")

    samples = {}
    for row in sample_table:
        sample = row["Sample"]
        if not sample or not sample.strip():
            raise ValueError("Empty Sample identifier in sample table")
        if sample in samples:
            raise ValueError(f"Duplicate Sample identifier in sample table: {sample}")
        samples[sample] = row

    filename = Path(raw_data_file).name
    rows = [row for row in file_table
            if Path(row["Spectra_Filepath"]).name == filename]
    if not rows:
        raise ValueError(f"No experimental-design rows for {filename}")
    if len({row["Spectra_Filepath"] for row in rows}) != 1:
        raise ValueError(f"Ambiguous experimental-design paths for {filename}")

    selected = {}
    original_labels = set()
    for row in rows:
        sample = row["Sample"]
        if sample not in samples:
            raise ValueError(f"Sample {sample!r} for {filename} is missing from the sample table")
        condition = samples[sample]["MSstats_Condition"] or ""
        try:
            channel = parse_silac_label(condition)
        except ValueError as error:
            raise ValueError(
                f"Sample {sample!r}: MSstats_Condition must explicitly identify "
                f"SILAC light, medium or heavy; got {condition!r}. "
                f"Cannot infer chemistry from numeric Label. {error}"
            ) from error
        if channel in selected:
            raise ValueError(f"Duplicate channel for {filename}: {channel}")
        if row["Label"] in original_labels:
            raise ValueError(f"Duplicate numeric Label for {filename}: {row['Label']}")
        original_labels.add(row["Label"])
        selected[channel] = {
            "name": channel,
            "sample": sample,
            "condition": condition,
            "original_label": row["Label"],
        }
    if "light" not in selected or len(selected) not in (2, 3):
        raise ValueError("This preset supports light-containing duplexes and triplexes only")
    result = [selected[name] for name in CHANNEL_ORDER if name in selected]
    for index, channel in enumerate(result, start=1):
        channel["quantification_label"] = str(index)
    return result


#reads openms.tsv and selects current run to create json
def read_openms_data(openms_data_file, raw_data_file) -> dict:

    filename = Path(raw_data_file).name
    design = None

    with open(openms_data_file, "r") as f:

        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:
            if row["URI"] == filename and row["Label"] == "SILAC":
                design = row

    if design is None:
        raise ValueError(f"No SILAC OpenMS row found for {filename}")

    return design

#reads experimental_design.tsv to find row corresponding to current run rows and create json
def read_experimental_design(experimental_design_file, raw_data_file) -> list[dict]:

    with open(experimental_design_file, "r") as f:

        lines = []
        matching_rows = []
        filename = Path(raw_data_file).name

        for line in f:

            if line.strip() == "":
                break

            lines.append(line)

        reader = csv.DictReader(lines, delimiter="\t")
        design_rows = list(reader) 

        for row in design_rows:
            if Path(row["Spectra_Filepath"]).name == filename:
                matching_rows.append(row)

    if not matching_rows:
        raise ValueError(f"No matching row found for {filename} in experimental design file {experimental_design_file}")

    return matching_rows

#finds needed labels. e.g.: light, heavy = 1,3
def collect_labels(experimental_design_rows) -> list[str]:
    
    labels = set()

    for row in experimental_design_rows:
        labels.add(row["Label"])

    return sorted(labels, key=int)

# EXPLICIT LABELLING CHANGE: this receives names, e.g. ["light", "heavy"].
def map_labels_to_modifications(channel_names) -> dict:
    label_modifications = {}

    for label_name in channel_names:
        label_modifications[label_name] = []

        if label_name in CHANNEL_CHEMISTRY:
            for modification in CHANNEL_CHEMISTRY[label_name]:
                label_modifications[label_name].append(LABEL_MODIFICATIONS.get(modification))

    return label_modifications

# Builds Comet variable and binary modifications.
# Generic variable mods use group 0.
# Each labelled SILAC channel gets its own non-zero binary group.
def build_comet_binary_modifications(openms_design, label_modifications) -> list:

    variable_modifications = openms_design.get("VariableModifications", [])
    variable_modifications_silac = []
    binary_modifications = []

    for key in label_modifications.keys():
        variable_modifications_silac.extend(label_modifications[key])

    binary_group = 0

    for entry in variable_modifications.split(","):
        if entry == "": break
        binary_modifications.append(binary_group)

    for entry in label_modifications.values():
        if entry == []:
                continue
        binary_group += 1
        for value in entry:
            binary_modifications.append(binary_group)
        
    variable_modifications = variable_modifications.split(",") + variable_modifications_silac

    return variable_modifications, binary_modifications

#builds labels for FeatureFinderMultiplex in needed format
def build_ffm_labels(channel_names) -> str:

    # EXPLICIT LABELLING CHANGE: use the same named order as Comet and the design.
    channel_chemistries = [CHANNEL_CHEMISTRY.get(name) for name in channel_names]

    ffm_labels = ""

    for chem in channel_chemistries:
        ffm_labels += "[" + ",".join(chem) + "]"

    return ffm_labels

def write_quantification_design(
    experimental_design_file,
    raw_data_file,
    analysis_mzml,
    output_file,
    channels,
    ):

    with open(experimental_design_file, newline="") as f:
        lines = list(f)

        # Separate the file table from the sample table.
        separator = next(
            i for i, line in enumerate(lines) if not line.strip()
        )
        file_table = csv.DictReader(lines[:separator], delimiter="\t")
        sample_lines = lines[separator + 1:]
        while sample_lines and not sample_lines[0].strip():
            sample_lines = sample_lines[1:]
        sample_table = csv.DictReader(sample_lines, delimiter="\t")

        filename = Path(raw_data_file).name
        rows = [
            row for row in file_table
            if Path(row["Spectra_Filepath"]).name == filename
        ]
        if not rows:
            raise ValueError(f"No experimental-design rows for {filename}")

        # EXPLICIT LABELLING CHANGE: reuse the validated named-channel mapping.
        label_mapping = {
            channel["original_label"]: channel["quantification_label"]
            for channel in channels
        }

        sample_ids = {row["Sample"] for row in rows}
        samples = [
            row for row in sample_table if row["Sample"] in sample_ids
        ]

        original_fraction_groups = sorted(
            {row["Fraction_Group"] for row in rows},
            key=int
        )

        fraction_group_mapping = {
            fraction_group: str(index)
            for index, fraction_group in enumerate(original_fraction_groups, start=1)
        }

        for row in rows:
            row["Label"] = label_mapping[row["Label"]]
            row["Fraction_Group"] = fraction_group_mapping[row["Fraction_Group"]]
            row["Spectra_Filepath"] = str(analysis_mzml)

    with open(output_file, "w", newline="") as f:
        writer = csv.DictWriter(
            f, fieldnames=file_table.fieldnames, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(rows)

        f.write("\n")

        writer = csv.DictWriter(
            f, fieldnames=sample_table.fieldnames, delimiter="\t"
        )
        writer.writeheader()
        writer.writerows(samples)


def main():

    # EXPLICIT LABELLING CHANGE: same six arguments; both tables come from the design.
    if len(sys.argv) != 7:
        raise SystemExit(
            "Usage: python3 resolve_silac_config_explicit_labels.py "
            "<openms.tsv> <experimental_design.tsv> <input.mzML> "
            "<config.json> <analysis.mzML> <quantification_design.tsv>"
        )
    openms_data = sys.argv[1]
    experimental_design = sys.argv[2]
    raw_data = sys.argv[3]
    silac_config = sys.argv[4]
    analysis_mzml = sys.argv[5]
    quantification_design_out = sys.argv[6]


    openms_design = read_openms_data(openms_data, raw_data)
    experimental_design_rows = read_experimental_design(experimental_design, raw_data)
    labels = collect_labels(experimental_design_rows)
    channels = resolve_explicit_channels(experimental_design, raw_data)
    channel_names = [channel["name"] for channel in channels]
    label_modifications = map_labels_to_modifications(channel_names)
    variable_modifications, binary_modifications = build_comet_binary_modifications(openms_design, label_modifications)
    ffm_labels = build_ffm_labels(channel_names)
    write_quantification_design(
        experimental_design, raw_data, analysis_mzml, quantification_design_out, channels
    )

    #print(f"OpenMS design: {openms_design}")
    #print(f"Experimental design rows: {experimental_design_rows}")
    #print(f"Labels: {labels}")
    #print(f"Label modifications: {label_modifications}")
    #print(f"Variable modifications: {variable_modifications}")
    #print(f"Binary modifications: {binary_modifications}")
    #print(f"FeatureFinderMultiplex labels: {ffm_labels}")

    config = {
        "openms_design": openms_design,
        "experimental_design_rows": experimental_design_rows,
        "labels": labels,
        # EXPLICIT LABELLING CHANGE: keep numeric labels for compatibility;
        # expose the condition/name/sample/channel join separately for auditing.
        "channels": channels,
        "channel_names": channel_names,
        "label_modifications": label_modifications,
        "variable_modifications": variable_modifications,
        "binary_modifications": binary_modifications,
        "ffm_labels": ffm_labels
    }

    with open(silac_config, "w") as f:
        json.dump(config, f, indent=4)

if __name__ == "__main__":
    main()
