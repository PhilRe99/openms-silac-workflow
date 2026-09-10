#!/usr/bin/env python3

import csv
import json
import sys
from pathlib import Path


# Translation from the compact SILAC names used in the TSV to the exact
# OpenMS/Comet modification names used by CometAdapter.
LABEL_MODIFICATIONS = {
    "Lys4": "Label:2H(4) (K)",
    "Arg6": "Label:13C(6) (R)",
    "Lys8": "Label:13C(6)15N(2) (K)",
    "Arg10": "Label:13C(6)15N(4) (R)",
}

REQUIRED_COLUMNS = {"Channel", "Lysine", "Arginine"}
NONE_VALUES = {"", "none", "no_label", "unlabeled", "unlabelled"}


def normalise_label(value: str) -> str | None:
    """Return None for an unlabeled entry, otherwise the stripped label name."""
    value = value.strip()
    if value.lower() in NONE_VALUES:
        return None
    return value


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(
            "Usage: parse_silac_metadata_v2.py "
            "<silac_metadata.tsv> <output_config.json>"
        )

    metadata_file = Path(sys.argv[1])
    output_file = Path(sys.argv[2])

    if not metadata_file.is_file():
        raise FileNotFoundError(f"SILAC metadata file not found: {metadata_file}")

    with metadata_file.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError("SILAC metadata file has no header.")

        missing = REQUIRED_COLUMNS - set(reader.fieldnames)
        if missing:
            raise ValueError(
                f"Missing required column(s): {', '.join(sorted(missing))}"
            )

        raw_channels = list(reader)

    if len(raw_channels) == 2:
        silac_mode = "diplex"
    elif len(raw_channels) == 3:
        silac_mode = "triplex"
    else:
        raise ValueError(
            f"Expected 2 or 3 SILAC channels, found {len(raw_channels)}."
        )

    channels = []
    ffm_parts = []
    comet_label_modifications = []
    comet_label_binary_groups = []
    seen_channel_names = set()
    next_binary_group = 1

    for row_number, row in enumerate(raw_channels, start=2):
        channel_name = row["Channel"].strip()
        lysine = normalise_label(row["Lysine"])
        arginine = normalise_label(row["Arginine"])

        if not channel_name:
            raise ValueError(f"Empty Channel value in TSV row {row_number}.")

        if channel_name in seen_channel_names:
            raise ValueError(f"Duplicate channel name: {channel_name}")
        seen_channel_names.add(channel_name)

        channel_labels = [label for label in (lysine, arginine) if label is not None]

        # FeatureFinderMultiplex/MultiplexResolver syntax:
        # [] for an unlabeled channel, otherwise e.g. [Lys8,Arg10].
        if channel_labels:
            ffm_parts.append(f"[{','.join(channel_labels)}]")
        else:
            ffm_parts.append("[]")

        # All SILAC modifications belonging to one channel get the same non-zero
        # Comet binary-modification group. Different channels get different groups.
        if channel_labels:
            binary_group = next_binary_group
            next_binary_group += 1

            for label in channel_labels:
                try:
                    modification = LABEL_MODIFICATIONS[label]
                except KeyError as exc:
                    supported = ", ".join(sorted(LABEL_MODIFICATIONS))
                    raise ValueError(
                        f"Unsupported SILAC label '{label}' in TSV row {row_number}. "
                        f"Supported labels: {supported}"
                    ) from exc

                comet_label_modifications.append(modification)
                comet_label_binary_groups.append(binary_group)

        channels.append(
            {
                "name": channel_name,
                "lysine": lysine,
                "arginine": arginine,
            }
        )

    ffm_labels = "".join(ffm_parts)

    config = {
        "silac_mode": silac_mode,
        "channel_count": len(channels),
        "ffm_labels": ffm_labels,
        "channels": channels,
        "comet_label_modifications": comet_label_modifications,
        "comet_label_binary_groups": comet_label_binary_groups,
    }

    output_file.parent.mkdir(parents=True, exist_ok=True)
    with output_file.open("w", encoding="utf-8") as handle:
        json.dump(config, handle, indent=2)
        handle.write("\n")

    print(f"Detected SILAC mode: {silac_mode}")
    print(f"Channel count: {len(channels)}")
    print(f"FFM labels: {ffm_labels}")
    print("Comet SILAC modifications:")
    for modification, group in zip(
        comet_label_modifications, comet_label_binary_groups
    ):
        print(f"  group {group}: {modification}")


if __name__ == "__main__":
    main()
