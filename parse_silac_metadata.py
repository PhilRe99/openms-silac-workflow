#!/usr/bin/env python3

import csv
import json
import sys


def main():
    if len(sys.argv) != 3:
        raise SystemExit(
            "Usage: parse_silac_metadata.py <silac_metadata.tsv> <output_config.json>"
        )

    metadata_file = sys.argv[1]
    output_file = sys.argv[2]

    with open(metadata_file, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required_columns = {"Channel", "Lysine", "Arginine"}

        if reader.fieldnames is None:
            raise ValueError("SILAC metadata file has no header.")

        missing = required_columns - set(reader.fieldnames)

        if missing:
            raise ValueError(
                f"Missing required column(s): {', '.join(sorted(missing))}"
            )

        channels = list(reader)

    if len(channels) == 2:
        silac_mode = "diplex"
    elif len(channels) == 3:
        silac_mode = "triplex"
    else:
        raise ValueError(
            f"Expected 2 or 3 SILAC channels, found {len(channels)}."
        )

    ffm_parts = []

    for channel in channels:
        name = channel["Channel"].strip()
        lysine = channel["Lysine"].strip()
        arginine = channel["Arginine"].strip()

        if lysine == "none" and arginine == "none":
            ffm_parts.append("[]")
        else:
            ffm_parts.append(f"[{lysine},{arginine}]")

    ffm_labels = "".join(ffm_parts)

    config = {
        "silac_mode": silac_mode,
        "channel_count": len(channels),
        "ffm_labels": ffm_labels,
        "channels": channels,
    }

    with open(output_file, "w") as handle:
        json.dump(config, handle, indent=2)

    print(f"Detected SILAC mode: {silac_mode}")
    print(f"Channel count: {len(channels)}")
    print(f"FFM labels: {ffm_labels}")


if __name__ == "__main__":
    main()