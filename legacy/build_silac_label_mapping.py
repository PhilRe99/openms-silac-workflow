import csv
import sys
from pathlib import Path


def normalize_silac_label(value: str) -> str:
    value = value.strip()

    # Support ontology-style SDRF values:
    # NT=SILAC heavy;AC=PRIDE:0000325
    if value.lower().startswith("nt="):
        nt_value = None

        for field in value.split(";"):
            field = field.strip()

            if field.lower().startswith("nt="):
                nt_value = field[3:].strip()
                break

        if nt_value is None:
            raise ValueError(
                f"Could not extract NT= value from label: {value}"
            )

        value = nt_value

    normalized = value.lower()

    supported = {
        "silac light": "SILAC light",
        "silac medium": "SILAC medium",
        "silac heavy": "SILAC heavy",
    }

    if normalized not in supported:
        raise ValueError(
            f"Unsupported SILAC label: {value}"
        )

    return supported[normalized]


def read_sdrf(sdrf_file):
    file_channels = {}
    all_channels = set()

    with open(sdrf_file, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")

        for row in reader:
            data_file = Path(
                row["comment[data file]"]
            ).stem

            channel = normalize_silac_label(
                row["comment[label]"]
            )

            all_channels.add(channel)

            file_channels.setdefault(
                data_file,
                set()
            ).add(channel)

    return file_channels, all_channels


def build_channel_numbering(all_channels):
    # Same global SILAC numbering logic as PR #348.
    if "SILAC medium" in all_channels:
        return {
            "SILAC light": "1",
            "SILAC medium": "2",
            "SILAC heavy": "3",
        }

    return {
        "SILAC light": "1",
        "SILAC heavy": "2",
    }


def read_experimental_design(experimental_design_file):
    with open(experimental_design_file) as f:
        lines = []

        for line in f:
            if not line.strip():
                break

            lines.append(line)

    return list(
        csv.DictReader(
            lines,
            delimiter="\t"
        )
    )


def build_mapping(
    experimental_rows,
    file_channels,
    channel_numbering
):
    output_rows = []

    for row in experimental_rows:
        spectra_file = row["Spectra_Filepath"]
        file_stem = Path(spectra_file).stem
        numeric_label = row["Label"]

        if file_stem not in file_channels:
            raise ValueError(
                f"No SDRF channels found for {spectra_file}"
            )

        matching_channels = [
            channel
            for channel in file_channels[file_stem]
            if channel_numbering[channel] == numeric_label
        ]

        if len(matching_channels) != 1:
            raise ValueError(
                f"Could not uniquely map Label {numeric_label} "
                f"for {spectra_file}. "
                f"Candidates: {matching_channels}"
            )

        output_rows.append({
            "Spectra_Filepath": spectra_file,
            "Label": numeric_label,
            "Label_Name": matching_channels[0],
        })

    return output_rows


def main():
    sdrf_file = sys.argv[1]
    experimental_design_file = sys.argv[2]
    output_file = sys.argv[3]

    file_channels, all_channels = read_sdrf(
        sdrf_file
    )

    channel_numbering = build_channel_numbering(
        all_channels
    )

    experimental_rows = read_experimental_design(
        experimental_design_file
    )

    mapping_rows = build_mapping(
        experimental_rows,
        file_channels,
        channel_numbering
    )

    with open(output_file, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "Spectra_Filepath",
                "Label",
                "Label_Name",
            ],
            delimiter="\t"
        )

        writer.writeheader()
        writer.writerows(mapping_rows)


if __name__ == "__main__":
    main()
