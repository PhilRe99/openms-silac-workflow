import csv
import sys
from pathlib import Path


def build_quantification_design(input_design, output_design):

    with open(input_design, "r") as f:
        lines = list(f)

    separator = next(
        i for i, line in enumerate(lines)
        if not line.strip()
    )

    file_reader = csv.DictReader(
        lines[:separator],
        delimiter="\t"
    )

    file_rows = list(file_reader)

    # Collect the labels that occur in each file.
    file_labels = {}

    for row in file_rows:
        filename = row["Spectra_Filepath"]
        file_labels.setdefault(filename, set()).add(row["Label"])

    # Convert global labels to local FFM positions.
    local_label_maps = {}

    for filename, labels in file_labels.items():
        ordered_labels = sorted(labels, key=int)

        local_label_maps[filename] = {
            global_label: str(local_index)
            for local_index, global_label
            in enumerate(ordered_labels, start=1)
        }

    # Apply the local channel mapping. The authoritative experimental design
    # keeps the source RAW filename, while ProteinQuantifier operates on the
    # converted mzML files stored in the consensusXML headers. Therefore the
    # ProteinQuantifier-specific design also rewrites .raw -> .mzML.
    for row in file_rows:
        filename = row["Spectra_Filepath"]
        global_label = row["Label"]

        row["Label"] = local_label_maps[filename][global_label]

        source_path = Path(filename)
        if source_path.suffix.lower() == ".raw":
            row["Spectra_Filepath"] = str(source_path.with_suffix(".mzML"))

    # Write first table.
    with open(output_design, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=file_reader.fieldnames,
            delimiter="\t",
            lineterminator="\n"
        )

        writer.writeheader()
        writer.writerows(file_rows)

        # Preserve separator + complete second table unchanged.
        f.write("\n")

        for line in lines[separator + 1:]:
            f.write(line)


def main():

    if len(sys.argv) != 3:
        raise SystemExit(
            "Usage: build_quantification_design.py "
            "<experimental_design.tsv> <quantification_design.tsv>"
        )

    build_quantification_design(
        sys.argv[1],
        sys.argv[2]
    )


if __name__ == "__main__":
    main()
