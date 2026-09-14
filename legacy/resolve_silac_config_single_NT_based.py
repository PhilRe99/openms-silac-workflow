import csv
import json
import sys
from pathlib import Path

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
#new change: dynamic channel labelling from second part of design file
def read_experimental_design(experimental_design_file, raw_data_file):

    with open(experimental_design_file, "r") as f:
        lines = list(f)

    matching_rows = []
    filename = Path(raw_data_file).name

    #finding seperator for the two tables.
    separator = next(i for i, line in enumerate(lines)if not line.strip())

    file_reader = csv.DictReader(lines[:separator], delimiter="\t")
    sample_reader = csv.DictReader(lines[separator + 1:],delimiter="\t")

    file_rows = list(file_reader)
    sample_rows = list(sample_reader)

    for row in file_rows:
        if Path(row["Spectra_Filepath"]).name == filename:
                matching_rows.append(row)

    if not matching_rows:
        raise ValueError(f"No matching row found for {filename} in experimental design file {experimental_design_file}")

    return matching_rows, sample_rows

#extracts modification based on NT=...
#more robust than previous version
def extract_nt_value(condition: str) -> str:
    for field in condition.split(";"):
        field = field.strip()

        if field.lower().startswith("nt="):
            return field[3:].strip()

    raise ValueError(
        f"No NT= field found in condition: {condition}"
    )

#maps sample channels from experiment_design.tsv to labels
#now based on nt_value so naming convention is more robust
def get_sample_channel_names(sample_rows):
    sample_channels = {}

    recognised_channels = {
        "silac light": "light",
        "silac medium": "medium",
        "silac heavy": "heavy",
    }

    for row in sample_rows:

        sample = row["Sample"]
        condition = row["MSstats_Condition"]
        nt_value = extract_nt_value(condition).lower()

        if nt_value not in recognised_channels:
            continue

        channel = recognised_channels[nt_value]

        if sample in sample_channels and sample_channels[sample] != channel:
            raise ValueError(
                f"Conflicting SILAC channel identities for sample "
                f"{sample}: {sample_channels[sample]} vs {channel}"
            )

        sample_channels[sample] = channel



    return sample_channels


#new
def map_labels_to_channels(experimental_design_rows, sample_channels):
    label_channels = {}

    for row in experimental_design_rows:
        label = row["Label"]
        sample = row["Sample"]

        if sample not in sample_channels:
            raise ValueError(
                f"No SILAC channel identity found for sample {sample}"
            )

        label_channels[label] = sample_channels[sample]

    return label_channels

#finds needed labels. e.g.: light, heavy = 1,3
def collect_labels(experimental_design_rows) -> list[str]:
    
    labels = set()

    for row in experimental_design_rows:
        labels.add(row["Label"])

    return sorted(labels, key=int)

#determines modification from label. e.g: 1,3 = [], ["light", "heavy"]
#then gets channel_chemistry e.g.: medium = ["Lys4", "Arg6"]
#then gets comet readable modifications Lys8 = Label:13C(6)15N(2) (K)
#generates json
def map_labels_to_modifications(labels, label_channels) -> dict:
    label_modifications = {}

    for label in labels:

        channel_name = label_channels[label]
        label_modifications[channel_name] = []

        for modification in CHANNEL_CHEMISTRY[channel_name]:
            label_modifications[channel_name].append(LABEL_MODIFICATIONS[modification])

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
def build_ffm_labels(labels, label_channels) -> str:

    channel_names = [label_channels[label]for label in labels]

    channel_chemistries = [CHANNEL_CHEMISTRY[name]for name in channel_names]

    ffm_labels = ""

    for chem in channel_chemistries:
        ffm_labels += "[" + ",".join(chem) + "]"

    return ffm_labels

##################################################
#temporary
#AI
def write_quantification_design(
    experimental_design_file,
    raw_data_file,
    analysis_mzml,
    output_file,
    ):

    with open(experimental_design_file, newline="") as f:
        lines = list(f)

        # Separate the file table from the sample table.
        separator = next(
            i for i, line in enumerate(lines) if not line.strip()
        )
        file_table = csv.DictReader(lines[:separator], delimiter="\t")
        sample_table = csv.DictReader(
            lines[separator + 1:], delimiter="\t"
        )

        filename = Path(raw_data_file).name
        rows = [
            row for row in file_table
            if Path(row["Spectra_Filepath"]).name == filename
        ]
        if not rows:
            raise ValueError(f"No experimental-design rows for {filename}")

        # Same ordering used to build the FFM chemistry string.
        original_labels = collect_labels(rows)
        label_mapping = {
            label: str(index)
            for index, label in enumerate(original_labels, start=1)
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

#AI
#####################################################################

def main():

    openms_data = sys.argv[1]
    experimental_design = sys.argv[2]
    raw_data = sys.argv[3]
    silac_config = sys.argv[4]
    analysis_mzml = sys.argv[5]
    quantification_design_out = sys.argv[6]


    openms_design = read_openms_data(openms_data, raw_data)
    experimental_design_rows, sample_rows = read_experimental_design(experimental_design, raw_data)
    labels = collect_labels(experimental_design_rows)
    sample_channels = get_sample_channel_names(sample_rows)
    label_channels = map_labels_to_channels(experimental_design_rows, sample_channels)
    label_modifications = map_labels_to_modifications(labels, label_channels)
    variable_modifications, binary_modifications = build_comet_binary_modifications(openms_design, label_modifications)
    ffm_labels = build_ffm_labels(labels, label_channels)
    write_quantification_design(experimental_design, raw_data, analysis_mzml, quantification_design_out)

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
        "label_channels": label_channels,
        "label_modifications": label_modifications,
        "variable_modifications": variable_modifications,
        "binary_modifications": binary_modifications,
        "ffm_labels": ffm_labels
    }

    with open(silac_config, "w") as f:
        json.dump(config, f, indent=4)

if __name__ == "__main__":
    main()