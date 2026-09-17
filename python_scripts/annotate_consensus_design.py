#!/usr/bin/env python3
"""Copy local-channel design metadata into SILAC consensusXML map headers.

Use build_quantification_design.py's output, not the global-label design.
Matching uses unique, case-sensitive mzML basenames because the prototype moves
spectra into a centroided directory. Ambiguous basenames are rejected.
"""

import argparse
import csv
from dataclasses import dataclass
from pathlib import Path
import tempfile
import xml.etree.ElementTree as ET


@dataclass(frozen=True)
class Assay:
    fraction: int
    fraction_group: int
    sample: str


def positive_int(value, field):
    try:
        number = int(value)
    except (ValueError, TypeError) as error:
        raise ValueError(f"{field} must be an integer, got {value!r}") from error
    if number < 1:
        raise ValueError(f"{field} must be positive, got {number}")
    return number


def read_design(path):
    """Read the file table; sample IDs are preserved as strings."""
    lines = Path(path).read_text().splitlines()
    separator = next((i for i, line in enumerate(lines) if not line.strip()), len(lines))
    reader = csv.DictReader(lines[:separator], delimiter="\t")
    required = {"Spectra_Filepath", "Label", "Fraction", "Fraction_Group", "Sample"}
    if not required.issubset(reader.fieldnames or []):
        raise ValueError(f"Design must contain columns: {', '.join(sorted(required))}")
    design, paths, coordinates, samples, file_fractions, labels = {}, {}, set(), {}, {}, {}
    for line, row in enumerate(reader, start=2):
        if any(not row.get(key) or not row[key].strip() for key in required):
            raise ValueError(f"Empty required design field on line {line}")
        filename = Path(row["Spectra_Filepath"]).name
        original_path = row["Spectra_Filepath"]
        if filename in paths and paths[filename] != original_path:
            raise ValueError(f"Ambiguous basename {filename!r}: multiple design paths")
        paths[filename] = original_path
        label = positive_int(row["Label"], "Label")
        key = (filename, label)
        if key in design:
            raise ValueError(f"Duplicate file/channel in design: {key}")
        assay = Assay(positive_int(row["Fraction"], "Fraction"),
                      positive_int(row["Fraction_Group"], "Fraction_Group"), row["Sample"])
        coordinate = (assay.fraction_group, assay.fraction, label)
        if coordinate in coordinates:
            raise ValueError(f"Repeated fraction-group/fraction/label: {coordinate}")
        coordinates.add(coordinate)
        group_label = (assay.fraction_group, label)
        if group_label in samples and samples[group_label] != assay.sample:
            raise ValueError(f"Sample changes across fractions for group/label {group_label}")
        samples[group_label] = assay.sample
        file_fraction = (assay.fraction_group, assay.fraction)
        if filename in file_fractions and file_fractions[filename] != file_fraction:
            raise ValueError(f"Inconsistent fraction/group across channels of {filename}")
        file_fractions[filename] = file_fraction
        labels.setdefault(filename, set()).add(label)
        design[key] = assay
    if not design:
        raise ValueError("Design contains no file rows")
    for filename, values in labels.items():
        if values != set(range(1, len(values) + 1)):
            raise ValueError(f"Non-contiguous local labels for {filename}; use quantification_design.tsv")
    return design


def annotate_headers(root, design):
    """Validate the complete mapping before changing any XML elements."""
    if root.tag != "consensusXML" or root.get("experiment_type") != "labeled_MS1":
        raise ValueError("Expected SILAC consensusXML with experiment_type=labeled_MS1")
    maps = root.findall("mapList/map")
    if not maps:
        raise ValueError("ConsensusXML contains no map headers")
    seen, paths, map_ids, changes = set(), {}, set(), []
    for header in maps:
        map_id = header.get("id")
        if map_id is None or map_id in map_ids:
            raise ValueError(f"Missing or duplicate map ID: {map_id}")
        map_ids.add(map_id)
        path = header.get("name", "")
        filename = Path(path).name
        if filename in paths and paths[filename] != path:
            raise ValueError(f"Ambiguous basename {filename!r}: multiple consensus paths")
        paths[filename] = path
        channels = [p for p in header.findall("UserParam") if p.get("name") == "channel_id"]
        if len(channels) != 1:
            raise ValueError(f"Map {map_id} must have exactly one channel_id")
        try:
            label = int(channels[0].get("value")) + 1
        except (ValueError, TypeError) as error:
            raise ValueError(f"Invalid channel_id in map {map_id}") from error
        key = (filename, label)
        if key not in design:
            raise ValueError(f"No local-channel design row for map {map_id}: {key}")
        if key in seen:
            raise ValueError(f"Duplicate consensus file/channel: {key}")
        seen.add(key)
        assay = design[key]
        for name, kind, value in [("fraction", "int", str(assay.fraction)),
                                  ("fraction_group", "int", str(assay.fraction_group)),
                                  ("sample_name", "string", assay.sample)]:
            existing = [p for p in header.findall("UserParam") if p.get("name") == name]
            if len(existing) > 1 or (existing and
                    (existing[0].get("value") != value or existing[0].get("type") != kind)):
                raise ValueError(f"Conflicting {name} metadata in map {map_id}")
            if not existing:
                changes.append((header, name, kind, value))
    if seen != set(design):
        raise ValueError(f"Design rows absent from consensus: {sorted(set(design) - seen)}")
    for header, name, kind, value in changes:
        ET.SubElement(header, "UserParam", {"type": kind, "name": name, "value": value})
    return len(maps)


def annotate_consensus(input_path, design_path, output_path):
    input_path, design_path, output_path = map(Path, (input_path, design_path, output_path))
    if output_path.resolve() in {input_path.resolve(), design_path.resolve()}:
        raise ValueError("Output must be a separate file from the consensus and design inputs")
    design = read_design(design_path)
    tree = ET.parse(input_path)
    count = annotate_headers(tree.getroot(), design)
    # Write only after all matching succeeds; never leave a partial final output.
    ET.register_namespace("xsi", "http://www.w3.org/2001/XMLSchema-instance")
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(dir=output_path.parent, suffix=".tmp", delete=False) as handle:
            temporary = Path(handle.name)
            tree.write(handle, encoding="ISO-8859-1", xml_declaration=True)
        temporary.replace(output_path)
    finally:
        if temporary is not None and temporary.exists():
            temporary.unlink()
    return count


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("consensus", type=Path)
    parser.add_argument("design", type=Path, help="ProteinQuantifier design with local labels")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    try:
        count = annotate_consensus(args.consensus, args.design, args.output)
    except (ValueError, OSError, ET.ParseError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    print(f"Annotated {count} consensus map headers: {args.output}")


if __name__ == "__main__":
    main()
