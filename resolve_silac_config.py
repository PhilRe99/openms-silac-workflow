import csv
import json
import sys
from pathlib import Path

LABEL_ASSIGNMENTS = {
    "1": "light",
    "2": "medium",
    "3": "heavy"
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
            if row["Spectra_Filepath"] == filename:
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

#determines modification from label. e.g: 1,3 = [], ["light", "heavy"]
#then gets channel_chemistry e.g.: medium = ["Lys4", "Arg6"]
#then gets comet readable modifications Lys8 = Label:13C(6)15N(2) (K)
#generates json
def map_labels_to_modifications(labels) -> dict:
    label_modifications = {}

    for label in labels:

        label_name = LABEL_ASSIGNMENTS.get(label)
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
def build_ffm_labels(labels) -> str:

    channel_names = [LABEL_ASSIGNMENTS.get(label) for label in labels]
    channel_chemistries = [CHANNEL_CHEMISTRY.get(name) for name in channel_names]

    ffm_labels = ""

    for chem in channel_chemistries:
        ffm_labels += "[" + ",".join(chem) + "]"

    return ffm_labels

def main():

    openms_data = sys.argv[1]
    experimental_design = sys.argv[2]
    raw_data = sys.argv[3]
    silac_config = sys.argv[4]

    openms_design = read_openms_data(openms_data, raw_data)
    experimental_design_rows = read_experimental_design(experimental_design, raw_data)
    labels = collect_labels(experimental_design_rows)
    label_modifications = map_labels_to_modifications(labels)
    variable_modifications, binary_modifications = build_comet_binary_modifications(openms_design, label_modifications)
    ffm_labels = build_ffm_labels(labels)

    print(f"OpenMS design: {openms_design}")
    print(f"Experimental design rows: {experimental_design_rows}")
    print(f"Labels: {labels}")
    print(f"Label modifications: {label_modifications}")
    print(f"Variable modifications: {variable_modifications}")
    print(f"Binary modifications: {binary_modifications}")
    print(f"FeatureFinderMultiplex labels: {ffm_labels}")

    config = {
        "openms_design": openms_design,
        "experimental_design_rows": experimental_design_rows,
        "labels": labels,
        "label_modifications": label_modifications,
        "variable_modifications": variable_modifications,
        "binary_modifications": binary_modifications,
        "ffm_labels": ffm_labels
    }

    with open(silac_config, "w") as f:
        json.dump(config, f, indent=4)

if __name__ == "__main__":
    main()