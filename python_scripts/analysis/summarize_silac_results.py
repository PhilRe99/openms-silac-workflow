#!/usr/bin/env python3
"""
Summarize experiment-level SILAC ProteinQuantifier outputs.

Designed for the current OpenMS SILAC prototype where:
  - results/PXD003327/experiment.peptides.csv is the peptide-level ProteinQuantifier output
  - results/PXD003327/experiment.proteins.csv is the protein-level ProteinQuantifier output
  - metadata/PXD003327/work/quantification_design.tsv is the ProteinQuantifier-compatible design

The script:
  1. reconstructs run/channel semantics from the quantification design,
  2. checks assay/channel coverage and multiplet completeness,
  3. exports every individual peptide SILAC ratio,
  4. summarizes peptide ratios overall and by K/R/KR peptide class,
  5. computes raw-ratio and log2-ratio distribution statistics,
  6. reports IQR/MAD and log2-IQR outliers,
  7. summarizes descriptive protein-level ratios,
  8. optionally compares against the known PXD003327 benchmark,
  9. optionally creates diagnostic plots with matplotlib.

Without --plots, only the Python standard library is required.
With --plots, matplotlib is required.

Paths are relative to the working directory; run from the repository root.
--experiment-id selects the dataset (default: PXD003327).
--run selects a single-file workflow result instead of the multifile result.
--fractions selects the copied workflow's fractions/ output directories.
Explicit --peptides, --proteins, --design, and --outdir override derived paths.

Example
-------
python3 python_scripts/analysis/summarize_silac_results.py \
    --experiment-id PXD003327 \
    --benchmark pxd003327 \
    --plots

For the copied workflow:
python3 python_scripts/analysis/summarize_silac_results.py \
    --experiment-id PXD003327_synthetic_fractions --fractions
"""

from __future__ import annotations

import argparse
import csv
import math
import statistics
from collections import defaultdict
from pathlib import Path
from typing import Iterable


CHANNEL_ORDER = {
    "light": 0,
    "medium": 1,
    "heavy": 2,
}

CHANNEL_SHORT = {
    "light": "L",
    "medium": "M",
    "heavy": "H",
}

# Expected numerator/light ratios from the PXD003327 / PyQuant benchmark.
PXD003327_EXPECTED = {
    "Chris_Ecoli_4-1": {
        "H/L": {"K": 0.25, "R": 4.0},
    },
    "Chris_Ecoli_1-1": {
        "H/L": {"K": 1.0, "R": 1.0},
    },
    "Chris_Ecoli_1-2-4": {
        "M/L": {"K": 2.0, "R": 0.5},
        "H/L": {"K": 4.0, "R": 0.25},
    },
}


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Generate structural, statistical, benchmark, and optional graphical "
            "summaries for experiment-level SILAC ProteinQuantifier output."
        )
    )
    parser.add_argument(
        "--experiment-id",
        default="PXD003327",
        help="SDRF filename without .sdrf.tsv (default: %(default)s)",
    )
    layout = parser.add_mutually_exclusive_group()
    layout.add_argument(
        "--run",
        help="Single-file run basename without .mzML; omit for multifile output",
    )
    layout.add_argument(
        "--fractions",
        action="store_true",
        help="Read results and metadata from <experiment-id>/fractions/ (copied workflow)",
    )
    parser.add_argument(
        "--peptides",
        help="Override the peptide table derived from --experiment-id and --run",
    )
    parser.add_argument(
        "--proteins",
        help="Override the protein table derived from --experiment-id and --run",
    )
    parser.add_argument(
        "--design",
        help="Override the quantification design derived from --experiment-id and --run",
    )
    parser.add_argument(
        "--outdir",
        help="Summary directory (default: summary/ beside the selected peptide table)",
    )
    parser.add_argument(
        "--benchmark",
        choices=["none", "pxd003327"],
        default="none",
        help="Optional known-ratio benchmark comparison (default: %(default)s)",
    )
    parser.add_argument(
        "--plots",
        action="store_true",
        help="Create matplotlib diagnostic plots under <outdir>/plots/",
    )
    args = parser.parse_args()
    for option, value in (("--experiment-id", args.experiment_id), ("--run", args.run)):
        if value is not None and (
            not value or value in {".", ".."} or "/" in value or "\\" in value
        ):
            parser.error(f"{option} must be a non-empty basename, not a path")

    results_dir = Path("results") / args.experiment_id
    metadata_dir = Path("metadata") / args.experiment_id
    if args.run:
        results_dir = results_dir / args.run
        metadata_dir = metadata_dir / "work" / args.run
        basename = args.run
        design_name = f"quantification_design_{args.run}.tsv"
    else:
        if args.fractions:
            results_dir = results_dir / "fractions"
            metadata_dir = metadata_dir / "fractions"
        else:
            metadata_dir = metadata_dir / "work"
        basename = "experiment"
        design_name = "quantification_design.tsv"

    args.peptides = args.peptides or str(results_dir / f"{basename}.peptides.csv")
    args.proteins = args.proteins or str(results_dir / f"{basename}.proteins.csv")
    args.design = args.design or str(metadata_dir / design_name)
    args.outdir = args.outdir or str(Path(args.peptides).parent / "summary")
    return args


def read_openms_design(path: str | Path):
    """Read the two-table OpenMS experimental design."""
    with open(path, "r", newline="") as handle:
        lines = list(handle)

    try:
        separator = next(i for i, line in enumerate(lines) if not line.strip())
    except StopIteration as exc:
        raise ValueError(
            f"{path}: expected two tables separated by a blank line."
        ) from exc

    file_rows = list(csv.DictReader(lines[:separator], delimiter="\t"))
    sample_rows = list(csv.DictReader(lines[separator + 1 :], delimiter="\t"))

    if not file_rows:
        raise ValueError(f"{path}: first design table is empty.")
    if not sample_rows:
        raise ValueError(f"{path}: second design table is empty.")

    return file_rows, sample_rows


def infer_channel_name(condition: str) -> str:
    """Infer light/medium/heavy from an MSstats condition string."""
    text = condition.lower()

    if "silac light" in text or text.strip() == "light":
        return "light"
    if "silac medium" in text or text.strip() == "medium":
        return "medium"
    if "silac heavy" in text or text.strip() == "heavy":
        return "heavy"

    return condition


def basename_without_suffix(path: str) -> str:
    return Path(path).stem


def build_assay_map(file_rows, sample_rows):
    """
    Return assay metadata keyed by (fraction_group, local_label).

    quantification_design.tsv contains the local channel numbers required by
    ProteinQuantifier. Sample -> MSstats_Condition preserves the biological
    channel semantics.
    """
    sample_condition = {
        row["Sample"]: row.get("MSstats_Condition", "")
        for row in sample_rows
    }

    assays = {}

    for row in file_rows:
        fgroup = str(row["Fraction_Group"])
        label = str(row["Label"])
        sample = str(row["Sample"])
        spectra = row["Spectra_Filepath"]
        condition = sample_condition.get(sample, "")
        channel = infer_channel_name(condition)

        key = (fgroup, label)

        if key in assays:
            old = assays[key]
            if old["channel"] != channel or old["sample"] != sample:
                raise ValueError(
                    f"Inconsistent assay mapping for fgroup={fgroup}, label={label}"
                )

        assays[key] = {
            "fraction_group": fgroup,
            "label": label,
            "sample": sample,
            "condition": condition,
            "channel": channel,
            "run": basename_without_suffix(spectra),
            "spectra_file": spectra,
        }

    return assays


def read_quant_table(path: str | Path):
    """Read an OpenMS ProteinQuantifier TSV output, skipping # comment lines."""
    with open(path, "r", newline="") as handle:
        lines = [line for line in handle if not line.startswith("#")]

    reader = csv.DictReader(lines, delimiter="\t", quotechar='"')
    rows = list(reader)

    if reader.fieldnames is None:
        raise ValueError(f"{path}: no table header found.")

    return rows, reader.fieldnames


def abundance_columns(fieldnames: Iterable[str]) -> list[str]:
    return [name for name in fieldnames if name.startswith("abundance_fgroup")]


def parse_abundance_column(name: str):
    # Example: abundance_fgroup3_label2
    try:
        left, label_part = name.rsplit("_label", 1)
        fgroup = left.split("abundance_fgroup", 1)[1]
        label = label_part
    except (IndexError, ValueError) as exc:
        raise ValueError(f"Cannot parse abundance column: {name}") from exc

    return fgroup, label


def as_float(value: str) -> float:
    if value in ("", "NA", "NaN", "nan"):
        return math.nan
    return float(value)


def is_positive(value: float) -> bool:
    return not math.isnan(value) and value > 0


def strip_modifications(peptide: str) -> str:
    """
    Remove parenthesized modification annotations while preserving sequence.

    Handles nested parentheses, e.g.:
      TEWYR(Label:13C(6)) -> TEWYR
    """
    output = []
    depth = 0

    for char in peptide:
        if char == "(":
            depth += 1
            continue
        if char == ")":
            if depth > 0:
                depth -= 1
            continue
        if depth == 0:
            output.append(char)

    return "".join(output)


def peptide_class(peptide: str) -> str:
    sequence = strip_modifications(peptide)
    has_k = "K" in sequence
    has_r = "R" in sequence

    if has_k and not has_r:
        return "K"
    if has_r and not has_k:
        return "R"
    if has_k and has_r:
        return "KR"
    return "other"


def percentile(values: list[float], p: float) -> float:
    if not values:
        return math.nan

    ordered = sorted(values)

    if len(ordered) == 1:
        return ordered[0]

    position = (len(ordered) - 1) * p
    lower = math.floor(position)
    upper = math.ceil(position)

    if lower == upper:
        return ordered[lower]

    weight = position - lower
    return ordered[lower] * (1 - weight) + ordered[upper] * weight


def median_absolute_deviation(values: list[float]) -> float:
    if not values:
        return math.nan

    median_value = statistics.median(values)
    deviations = [abs(value - median_value) for value in values]
    return statistics.median(deviations)


def summarize_values(values: list[float]) -> dict:
    values = [value for value in values if not math.isnan(value)]

    if not values:
        return {
            "n": 0,
            "mean": math.nan,
            "median": math.nan,
            "q25": math.nan,
            "q75": math.nan,
            "iqr": math.nan,
            "mad": math.nan,
            "min": math.nan,
            "max": math.nan,
        }

    q25 = percentile(values, 0.25)
    q75 = percentile(values, 0.75)

    return {
        "n": len(values),
        "mean": statistics.fmean(values),
        "median": statistics.median(values),
        "q25": q25,
        "q75": q75,
        "iqr": q75 - q25,
        "mad": median_absolute_deviation(values),
        "min": min(values),
        "max": max(values),
    }


def summarize_ratio_distribution(values: list[float]) -> dict:
    """Summarize both raw ratios and log2 ratios."""
    positive = [value for value in values if is_positive(value)]
    raw = summarize_values(positive)

    log2_values = [math.log2(value) for value in positive]
    log2_stats = summarize_values(log2_values)

    if log2_values:
        lower = log2_stats["q25"] - 1.5 * log2_stats["iqr"]
        upper = log2_stats["q75"] + 1.5 * log2_stats["iqr"]
        outliers = [value for value in log2_values if value < lower or value > upper]
        n_outliers = len(outliers)
        outlier_fraction = n_outliers / len(log2_values)
    else:
        lower = math.nan
        upper = math.nan
        n_outliers = 0
        outlier_fraction = math.nan

    return {
        "n": raw["n"],
        "mean": raw["mean"],
        "median": raw["median"],
        "q25": raw["q25"],
        "q75": raw["q75"],
        "iqr": raw["iqr"],
        "mad": raw["mad"],
        "min": raw["min"],
        "max": raw["max"],
        "mean_log2": log2_stats["mean"],
        "median_log2": log2_stats["median"],
        "q25_log2": log2_stats["q25"],
        "q75_log2": log2_stats["q75"],
        "iqr_log2": log2_stats["iqr"],
        "mad_log2": log2_stats["mad"],
        "outlier_lower_log2": lower,
        "outlier_upper_log2": upper,
        "n_outliers": n_outliers,
        "outlier_fraction": outlier_fraction,
    }


def fgroup_sort_key(value: str):
    try:
        return (0, int(value))
    except ValueError:
        return (1, value)


def label_sort_key(value: str):
    try:
        return (0, int(value))
    except ValueError:
        return (1, value)


def channels_by_fgroup(assays):
    result = defaultdict(list)

    for (fgroup, label), metadata in assays.items():
        result[fgroup].append((label, metadata))

    for fgroup in result:
        result[fgroup].sort(key=lambda item: label_sort_key(item[0]))

    return dict(result)


def abundance_col(fgroup: str, label: str) -> str:
    return f"abundance_fgroup{fgroup}_label{label}"


def benchmark_expected(benchmark: str, run: str, ratio: str, cls: str):
    if benchmark != "pxd003327":
        return None

    return (
        PXD003327_EXPECTED
        .get(run, {})
        .get(ratio, {})
        .get(cls)
    )


def build_channel_summary(rows, fieldnames, assays):
    summary = []

    for column in abundance_columns(fieldnames):
        fgroup, label = parse_abundance_column(column)
        metadata = assays.get((fgroup, label), {})

        values = [as_float(row[column]) for row in rows]
        nonzero = sum(is_positive(value) for value in values)

        summary.append(
            {
                "fraction_group": fgroup,
                "run": metadata.get("run", ""),
                "local_label": label,
                "channel": metadata.get("channel", ""),
                "sample": metadata.get("sample", ""),
                "condition": metadata.get("condition", ""),
                "column": column,
                "nonzero_rows": nonzero,
                "total_rows": len(rows),
                "nonzero_fraction": nonzero / len(rows) if rows else math.nan,
            }
        )

    summary.sort(
        key=lambda row: (
            fgroup_sort_key(row["fraction_group"]),
            label_sort_key(row["local_label"]),
        )
    )

    return summary


def build_completeness_summary(rows, assays):
    summary = []
    grouped = channels_by_fgroup(assays)

    for fgroup in sorted(grouped, key=fgroup_sort_key):
        channel_entries = grouped[fgroup]
        columns = [abundance_col(fgroup, label) for label, _ in channel_entries]
        run = channel_entries[0][1]["run"]

        none_present = 0
        complete = 0
        partial = 0

        for row in rows:
            presence = [is_positive(as_float(row[col])) for col in columns]

            if all(presence):
                complete += 1
            elif any(presence):
                partial += 1
            else:
                none_present += 1

        summary.append(
            {
                "fraction_group": fgroup,
                "run": run,
                "n_channels": len(columns),
                "complete_rows": complete,
                "partial_rows": partial,
                "absent_rows": none_present,
                "total_rows": len(rows),
            }
        )

    return summary


def ratio_pairs_for_fgroup(channel_entries):
    """Create medium/light and heavy/light pairs when a light reference exists."""
    by_channel = {
        metadata["channel"]: (label, metadata)
        for label, metadata in channel_entries
    }

    if "light" not in by_channel:
        return []

    light_label, _ = by_channel["light"]
    pairs = []

    for numerator_channel in ("medium", "heavy"):
        if numerator_channel not in by_channel:
            continue

        numerator_label, _ = by_channel[numerator_channel]

        pairs.append(
            {
                "ratio": f"{CHANNEL_SHORT[numerator_channel]}/L",
                "numerator_channel": numerator_channel,
                "denominator_channel": "light",
                "numerator_label": numerator_label,
                "denominator_label": light_label,
            }
        )

    return pairs


def build_individual_peptide_ratios(rows, assays, benchmark: str):
    output = []
    grouped = channels_by_fgroup(assays)

    for fgroup in sorted(grouped, key=fgroup_sort_key):
        entries = grouped[fgroup]
        run = entries[0][1]["run"]

        for pair in ratio_pairs_for_fgroup(entries):
            num_col = abundance_col(fgroup, pair["numerator_label"])
            den_col = abundance_col(fgroup, pair["denominator_label"])

            for row in rows:
                numerator = as_float(row[num_col])
                denominator = as_float(row[den_col])

                if not (is_positive(numerator) and is_positive(denominator)):
                    continue

                peptide = row["peptide"]
                cls = peptide_class(peptide)
                ratio_value = numerator / denominator
                log2_ratio = math.log2(ratio_value)
                expected = benchmark_expected(
                    benchmark,
                    run,
                    pair["ratio"],
                    cls,
                )

                mean_intensity = (numerator + denominator) / 2.0
                log10_mean_intensity = math.log10(mean_intensity)

                expected_log2 = (
                    math.log2(expected)
                    if expected is not None and expected > 0
                    else None
                )
                log2_error = (
                    log2_ratio - expected_log2
                    if expected_log2 is not None
                    else None
                )

                output.append(
                    {
                        "fraction_group": fgroup,
                        "run": run,
                        "ratio": pair["ratio"],
                        "peptide_class": cls,
                        "peptide": peptide,
                        "sequence": strip_modifications(peptide),
                        "protein": row.get("protein", ""),
                        "charge": row.get("charge", ""),
                        "numerator_channel": pair["numerator_channel"],
                        "denominator_channel": pair["denominator_channel"],
                        "numerator_abundance": numerator,
                        "denominator_abundance": denominator,
                        "mean_intensity": mean_intensity,
                        "log10_mean_intensity": log10_mean_intensity,
                        "ratio_value": ratio_value,
                        "log2_ratio": log2_ratio,
                        "expected_ratio": expected if expected is not None else "",
                        "expected_log2_ratio": (
                            expected_log2 if expected_log2 is not None else ""
                        ),
                        "log2_ratio_error": (
                            log2_error if log2_error is not None else ""
                        ),
                    }
                )

    return output


def build_peptide_ratio_summary(individual_rows, benchmark: str):
    grouped = defaultdict(list)

    for row in individual_rows:
        key = (
            row["fraction_group"],
            row["run"],
            row["ratio"],
            row["peptide_class"],
        )
        grouped[key].append(float(row["ratio_value"]))

        all_key = (
            row["fraction_group"],
            row["run"],
            row["ratio"],
            "all",
        )
        grouped[all_key].append(float(row["ratio_value"]))

    output = []

    for key in sorted(
        grouped,
        key=lambda x: (
            fgroup_sort_key(x[0]),
            x[2],
            x[3],
        ),
    ):
        fgroup, run, ratio, cls = key
        stats = summarize_ratio_distribution(grouped[key])
        expected = benchmark_expected(benchmark, run, ratio, cls)

        if expected is not None and expected > 0 and stats["n"] > 0:
            expected_log2 = math.log2(expected)
            median_log2_error = stats["median_log2"] - expected_log2
            observed_over_expected = stats["median"] / expected
            percent_error = ((stats["median"] - expected) / expected) * 100
        else:
            expected_log2 = math.nan
            median_log2_error = math.nan
            observed_over_expected = math.nan
            percent_error = math.nan

        output.append(
            {
                "fraction_group": fgroup,
                "run": run,
                "ratio": ratio,
                "peptide_class": cls,
                **stats,
                "expected_ratio": expected if expected is not None else math.nan,
                "expected_log2_ratio": expected_log2,
                "median_log2_error": median_log2_error,
                "observed_over_expected": observed_over_expected,
                "percent_error": percent_error,
            }
        )

    return output


def pearson_correlation(x_values: list[float], y_values: list[float]) -> float:
    """Return Pearson r, or NaN when it cannot be calculated."""
    if len(x_values) != len(y_values) or len(x_values) < 2:
        return math.nan

    mean_x = statistics.fmean(x_values)
    mean_y = statistics.fmean(y_values)

    dx = [x - mean_x for x in x_values]
    dy = [y - mean_y for y in y_values]

    sum_x2 = sum(value * value for value in dx)
    sum_y2 = sum(value * value for value in dy)

    if sum_x2 == 0 or sum_y2 == 0:
        return math.nan

    return sum(a * b for a, b in zip(dx, dy)) / math.sqrt(sum_x2 * sum_y2)


def simple_linear_regression(x_values: list[float], y_values: list[float]):
    """Return slope and intercept for y = slope*x + intercept."""
    if len(x_values) != len(y_values) or len(x_values) < 2:
        return math.nan, math.nan

    mean_x = statistics.fmean(x_values)
    mean_y = statistics.fmean(y_values)

    denominator = sum((x - mean_x) ** 2 for x in x_values)
    if denominator == 0:
        return math.nan, math.nan

    slope = (
        sum((x - mean_x) * (y - mean_y) for x, y in zip(x_values, y_values))
        / denominator
    )
    intercept = mean_y - slope * mean_x

    return slope, intercept


def build_intensity_bias_summary(individual_rows):
    """
    Summarize whether benchmark ratio error depends on signal intensity.

    Uses:
      x = log10(mean numerator/denominator channel abundance)
      y = observed log2 ratio - expected log2 ratio
    """
    grouped = defaultdict(list)

    for row in individual_rows:
        if row["peptide_class"] not in {"K", "R"}:
            continue
        if row["log2_ratio_error"] == "":
            continue

        key = (
            row["fraction_group"],
            row["run"],
            row["ratio"],
            row["peptide_class"],
        )
        grouped[key].append(row)

    output = []

    for key in sorted(
        grouped,
        key=lambda x: (
            fgroup_sort_key(x[0]),
            x[2],
            x[3],
        ),
    ):
        fgroup, run, ratio, cls = key
        rows = grouped[key]

        x = [float(row["log10_mean_intensity"]) for row in rows]
        y = [float(row["log2_ratio_error"]) for row in rows]

        r = pearson_correlation(x, y)
        slope, intercept = simple_linear_regression(x, y)

        q25_intensity = percentile(x, 0.25)
        q75_intensity = percentile(x, 0.75)

        low_errors = [
            error for intensity, error in zip(x, y)
            if intensity <= q25_intensity
        ]
        high_errors = [
            error for intensity, error in zip(x, y)
            if intensity >= q75_intensity
        ]

        output.append(
            {
                "fraction_group": fgroup,
                "run": run,
                "ratio": ratio,
                "peptide_class": cls,
                "n": len(rows),
                "pearson_r": r,
                "linear_slope_log2_error_per_log10_intensity": slope,
                "linear_intercept": intercept,
                "median_log2_error": statistics.median(y),
                "median_log2_error_lowest_intensity_quartile": (
                    statistics.median(low_errors) if low_errors else math.nan
                ),
                "median_log2_error_highest_intensity_quartile": (
                    statistics.median(high_errors) if high_errors else math.nan
                ),
            }
        )

    return output

def build_protein_ratio_summary(rows, assays):
    """
    Protein-level ratios are descriptive only because protein abundance can
    aggregate peptides carrying different SILAC amino-acid chemistries.
    """
    output = []
    grouped = channels_by_fgroup(assays)

    for fgroup in sorted(grouped, key=fgroup_sort_key):
        entries = grouped[fgroup]
        run = entries[0][1]["run"]

        for pair in ratio_pairs_for_fgroup(entries):
            num_col = abundance_col(fgroup, pair["numerator_label"])
            den_col = abundance_col(fgroup, pair["denominator_label"])

            ratios = []

            for row in rows:
                num = as_float(row[num_col])
                den = as_float(row[den_col])

                if is_positive(num) and is_positive(den):
                    ratios.append(num / den)

            output.append(
                {
                    "fraction_group": fgroup,
                    "run": run,
                    "ratio": pair["ratio"],
                    **summarize_ratio_distribution(ratios),
                }
            )

    return output


def build_benchmark_comparison(peptide_ratio_summary, benchmark: str):
    if benchmark == "none":
        return []

    output = []

    for row in peptide_ratio_summary:
        cls = row["peptide_class"]

        if cls not in {"K", "R"}:
            continue

        if math.isnan(row["expected_ratio"]) or row["n"] == 0:
            continue

        output.append(
            {
                "run": row["run"],
                "ratio": row["ratio"],
                "peptide_class": cls,
                "n": row["n"],
                "expected": row["expected_ratio"],
                "expected_log2": row["expected_log2_ratio"],
                "observed_median": row["median"],
                "observed_median_log2": row["median_log2"],
                "median_log2_error": row["median_log2_error"],
                "observed_over_expected": row["observed_over_expected"],
                "percent_error": row["percent_error"],
                "iqr_log2": row["iqr_log2"],
                "mad_log2": row["mad_log2"],
                "n_outliers": row["n_outliers"],
                "outlier_fraction": row["outlier_fraction"],
            }
        )

    return output


def write_tsv(path: Path, rows: list[dict]):
    if not rows:
        return

    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=list(rows[0].keys()),
            delimiter="\t",
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)


def fmt(value, digits=3):
    if isinstance(value, float):
        if math.isnan(value):
            return "NA"
        return f"{value:.{digits}f}"
    return str(value)


def safe_filename(text: str) -> str:
    replacements = {
        "/": "-",
        "\\": "-",
        " ": "_",
        ":": "-",
    }
    for old, new in replacements.items():
        text = text.replace(old, new)
    return text


def make_plots(
    outdir: Path,
    individual_rows,
    peptide_ratio_summary,
    benchmark_rows,
    intensity_bias_summary,
):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise SystemExit(
            "ERROR: --plots requested but matplotlib is not installed.\n"
            "Install it in the current environment, e.g.:\n"
            "  conda install matplotlib"
        ) from exc

    plots_dir = outdir / "plots"
    distribution_dir = plots_dir / "ratio_distributions"
    distribution_dir.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------
    # 1. Per-distribution histograms in log2 ratio space
    # ---------------------------------------------------------
    grouped = defaultdict(list)

    for row in individual_rows:
        if row["peptide_class"] not in {"K", "R"}:
            continue
        key = (row["run"], row["ratio"], row["peptide_class"])
        grouped[key].append(row)

    summary_lookup = {
        (row["run"], row["ratio"], row["peptide_class"]): row
        for row in peptide_ratio_summary
    }

    for key, rows in grouped.items():
        run, ratio, cls = key
        values = [float(row["log2_ratio"]) for row in rows]
        summary = summary_lookup[key]

        fig, ax = plt.subplots(figsize=(7, 4.5))
        ax.hist(values, bins="auto")
        ax.axvline(
            summary["median_log2"],
            linestyle="--",
            linewidth=1.5,
            label=f"Observed median = {summary['median']:.3f}",
        )

        if not math.isnan(summary["expected_log2_ratio"]):
            ax.axvline(
                summary["expected_log2_ratio"],
                linestyle=":",
                linewidth=1.8,
                label=f"Expected = {summary['expected_ratio']:.3f}",
            )

        ax.set_title(f"{run}: {cls} peptides, {ratio}")
        ax.set_xlabel("log2 ratio")
        ax.set_ylabel("Peptide count")
        ax.legend()
        fig.tight_layout()

        filename = safe_filename(f"{run}_{ratio}_{cls}.png")
        fig.savefig(distribution_dir / filename, dpi=180)
        plt.close(fig)

    # ---------------------------------------------------------
    # 2. Combined boxplot for K/R peptide distributions
    # ---------------------------------------------------------
    ordered_summary = [
        row for row in peptide_ratio_summary
        if row["peptide_class"] in {"K", "R"} and row["n"] > 0
    ]
    ordered_summary.sort(
        key=lambda row: (
            row["run"],
            row["ratio"],
            row["peptide_class"],
        )
    )

    if ordered_summary:
        values = []
        labels = []
        expected_points_x = []
        expected_points_y = []

        lookup = defaultdict(list)
        for row in individual_rows:
            if row["peptide_class"] not in {"K", "R"}:
                continue
            lookup[(row["run"], row["ratio"], row["peptide_class"])].append(
                float(row["log2_ratio"])
            )

        for index, row in enumerate(ordered_summary, start=1):
            key = (row["run"], row["ratio"], row["peptide_class"])
            values.append(lookup[key])
            labels.append(f"{row['run']}\n{row['ratio']} {row['peptide_class']}")

            if not math.isnan(row["expected_log2_ratio"]):
                expected_points_x.append(index)
                expected_points_y.append(row["expected_log2_ratio"])

        fig, ax = plt.subplots(figsize=(12, 6))
        ax.boxplot(values, showfliers=True)
        ax.set_xticks(range(1, len(labels) + 1))
        ax.set_xticklabels(labels)

        if expected_points_x:
            ax.scatter(
                expected_points_x,
                expected_points_y,
                marker="x",
                s=55,
                label="Expected log2 ratio",
            )
            ax.legend()

        ax.axhline(0, linewidth=1)
        ax.set_title("Peptide SILAC ratio distributions")
        ax.set_ylabel("log2 ratio")
        fig.tight_layout()
        fig.savefig(plots_dir / "peptide_ratio_boxplots.png", dpi=180)
        plt.close(fig)

    # ---------------------------------------------------------
    # 3. Expected vs observed benchmark scatter
    # ---------------------------------------------------------
    if benchmark_rows:
        x = [float(row["expected_log2"]) for row in benchmark_rows]
        y = [float(row["observed_median_log2"]) for row in benchmark_rows]
        labels = [
            f"{row['run']} {row['ratio']} {row['peptide_class']}"
            for row in benchmark_rows
        ]

        lower = min(x + y)
        upper = max(x + y)
        padding = max(0.2, (upper - lower) * 0.08)
        lower -= padding
        upper += padding

        fig, ax = plt.subplots(figsize=(7, 7))
        ax.scatter(x, y)

        ax.plot(
            [lower, upper],
            [lower, upper],
            linestyle="--",
            linewidth=1,
            label="Perfect agreement",
        )

        for x_value, y_value, label in zip(x, y, labels):
            ax.annotate(
                label,
                (x_value, y_value),
                xytext=(5, 5),
                textcoords="offset points",
                fontsize=8,
            )

        ax.set_xlim(lower, upper)
        ax.set_ylim(lower, upper)
        ax.set_xlabel("Expected log2 ratio")
        ax.set_ylabel("Observed median log2 ratio")
        ax.set_title("PXD003327 expected vs observed SILAC ratios")
        ax.legend()
        fig.tight_layout()
        fig.savefig(plots_dir / "benchmark_expected_vs_observed.png", dpi=180)
        plt.close(fig)


    # ---------------------------------------------------------
    # 4. Intensity vs benchmark log2-ratio error
    # ---------------------------------------------------------
    if benchmark_rows:
        intensity_dir = plots_dir / "intensity_vs_error"
        intensity_dir.mkdir(parents=True, exist_ok=True)

        grouped_intensity = defaultdict(list)

        for row in individual_rows:
            if row["peptide_class"] not in {"K", "R"}:
                continue
            if row["log2_ratio_error"] == "":
                continue

            key = (row["run"], row["ratio"], row["peptide_class"])
            grouped_intensity[key].append(row)

        bias_lookup = {
            (row["run"], row["ratio"], row["peptide_class"]): row
            for row in intensity_bias_summary
        }

        for key, rows in grouped_intensity.items():
            run, ratio, cls = key

            x = [float(row["log10_mean_intensity"]) for row in rows]
            y = [float(row["log2_ratio_error"]) for row in rows]

            fig, ax = plt.subplots(figsize=(7, 5))
            ax.scatter(x, y, alpha=0.75)
            ax.axhline(
                0,
                linestyle="--",
                linewidth=1,
                label="Expected ratio",
            )

            bias = bias_lookup.get(key)
            if bias is not None:
                slope = bias["linear_slope_log2_error_per_log10_intensity"]
                intercept = bias["linear_intercept"]

                if not math.isnan(slope) and not math.isnan(intercept):
                    x_min = min(x)
                    x_max = max(x)
                    ax.plot(
                        [x_min, x_max],
                        [
                            slope * x_min + intercept,
                            slope * x_max + intercept,
                        ],
                        linewidth=1.5,
                        label=f"Linear trend (r={bias['pearson_r']:.2f})",
                    )

            ax.set_title(f"{run}: {cls} peptides, {ratio}")
            ax.set_xlabel("log10 mean channel intensity")
            ax.set_ylabel("log2 ratio error (observed - expected)")
            ax.legend()
            fig.tight_layout()

            filename = safe_filename(
                f"{run}_{ratio}_{cls}_intensity_vs_error.png"
            )
            fig.savefig(intensity_dir / filename, dpi=180)
            plt.close(fig)

def write_markdown_report(
    path: Path,
    peptide_rows,
    protein_rows,
    channel_summary,
    completeness_summary,
    peptide_ratio_summary,
    protein_ratio_summary,
    benchmark_rows,
    intensity_bias_summary,
    plots_enabled: bool,
):
    lines = []
    lines.append("# SILAC experiment summary")
    lines.append("")

    lines.append("## Overall")
    lines.append("")
    lines.append(f"- Peptide rows: **{len(peptide_rows)}**")
    lines.append(f"- Protein/protein-group rows: **{len(protein_rows)}**")
    lines.append(f"- Quantitative assay columns: **{len(channel_summary)}**")
    lines.append("")

    lines.append("## Assay mapping")
    lines.append("")
    lines.append(
        "| Fraction group | Run | Local label | Channel | Sample | Non-zero peptide rows |"
    )
    lines.append("|---:|---|---:|---|---:|---:|")

    for row in channel_summary:
        lines.append(
            f"| {row['fraction_group']} | {row['run']} | {row['local_label']} | "
            f"{row['channel']} | {row['sample']} | "
            f"{row['nonzero_rows']}/{row['total_rows']} |"
        )

    lines.append("")
    lines.append("## Multiplet completeness")
    lines.append("")
    lines.append("| Fraction group | Run | Channels | Complete | Partial | Absent |")
    lines.append("|---:|---|---:|---:|---:|---:|")

    for row in completeness_summary:
        lines.append(
            f"| {row['fraction_group']} | {row['run']} | {row['n_channels']} | "
            f"{row['complete_rows']} | {row['partial_rows']} | {row['absent_rows']} |"
        )

    lines.append("")
    lines.append("## Peptide-level SILAC ratios")
    lines.append("")
    lines.append(
        "| Run | Ratio | Class | n | Median | IQR | Median log2 | "
        "MAD log2 | Outliers |"
    )
    lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|")

    for row in peptide_ratio_summary:
        if row["peptide_class"] not in {"all", "K", "R", "KR"}:
            continue

        lines.append(
            f"| {row['run']} | {row['ratio']} | {row['peptide_class']} | "
            f"{row['n']} | {fmt(row['median'])} | {fmt(row['iqr'])} | "
            f"{fmt(row['median_log2'])} | {fmt(row['mad_log2'])} | "
            f"{row['n_outliers']} |"
        )

    if benchmark_rows:
        lines.append("")
        lines.append("## Benchmark comparison")
        lines.append("")
        lines.append(
            "| Run | Ratio | Class | n | Expected | Observed median | "
            "Log2 error | Error (%) | Outlier fraction |"
        )
        lines.append("|---|---|---|---:|---:|---:|---:|---:|---:|")

        for row in benchmark_rows:
            lines.append(
                f"| {row['run']} | {row['ratio']} | {row['peptide_class']} | "
                f"{row['n']} | {fmt(row['expected'])} | "
                f"{fmt(row['observed_median'])} | "
                f"{fmt(row['median_log2_error'])} | "
                f"{fmt(row['percent_error'], 1)} | "
                f"{fmt(row['outlier_fraction'])} |"
            )

    if intensity_bias_summary:
        lines.append("")
        lines.append("## Intensity dependence of benchmark ratio error")
        lines.append("")
        lines.append(
            "| Run | Ratio | Class | n | Pearson r | Slope | "
            "Median error low-intensity Q1 | Median error high-intensity Q4 |"
        )
        lines.append("|---|---|---|---:|---:|---:|---:|---:|")

        for row in intensity_bias_summary:
            lines.append(
                f"| {row['run']} | {row['ratio']} | {row['peptide_class']} | "
                f"{row['n']} | {fmt(row['pearson_r'])} | "
                f"{fmt(row['linear_slope_log2_error_per_log10_intensity'])} | "
                f"{fmt(row['median_log2_error_lowest_intensity_quartile'])} | "
                f"{fmt(row['median_log2_error_highest_intensity_quartile'])} |"
            )

    lines.append("")
    lines.append("## Protein-level descriptive ratios")
    lines.append("")
    lines.append(
        "> Protein ratios are descriptive only: protein abundance can aggregate "
        "peptides with different K/R SILAC chemistry."
    )
    lines.append("")
    lines.append("| Run | Ratio | n | Median | Median log2 | IQR log2 | MAD log2 |")
    lines.append("|---|---|---:|---:|---:|---:|---:|")

    for row in protein_ratio_summary:
        lines.append(
            f"| {row['run']} | {row['ratio']} | {row['n']} | "
            f"{fmt(row['median'])} | {fmt(row['median_log2'])} | "
            f"{fmt(row['iqr_log2'])} | {fmt(row['mad_log2'])} |"
        )

    if plots_enabled:
        lines.append("")
        lines.append("## Plots")
        lines.append("")
        lines.append("- `plots/ratio_distributions/`: one log2-ratio histogram per K/R distribution")
        lines.append("- `plots/peptide_ratio_boxplots.png`: combined K/R log2-ratio boxplots")
        if benchmark_rows:
            lines.append(
                "- `plots/benchmark_expected_vs_observed.png`: expected vs observed "
                "benchmark ratios in log2 space"
            )
            lines.append(
                "- `plots/intensity_vs_error/`: peptide signal intensity vs "
                "benchmark log2-ratio error"
            )

    lines.append("")

    with open(path, "w") as handle:
        handle.write("\n".join(lines) + "\n")


def print_terminal_summary(
    peptide_rows,
    protein_rows,
    channel_summary,
    completeness_summary,
    peptide_ratio_summary,
    protein_ratio_summary,
    benchmark_rows,
    intensity_bias_summary,
):
    print("\n========== SILAC EXPERIMENT SUMMARY ==========")
    print(f"Peptide rows:        {len(peptide_rows)}")
    print(f"Protein/group rows:  {len(protein_rows)}")
    print(f"Assay columns:       {len(channel_summary)}")

    print("\n--- Assay mapping / peptide coverage ---")
    for row in channel_summary:
        print(
            f"fgroup{row['fraction_group']}  "
            f"{row['run']:<24} "
            f"label{row['local_label']}={row['channel']:<6}  "
            f"{row['nonzero_rows']}/{row['total_rows']} non-zero"
        )

    print("\n--- Multiplet completeness ---")
    for row in completeness_summary:
        print(
            f"{row['run']:<24} "
            f"complete={row['complete_rows']}  "
            f"partial={row['partial_rows']}  "
            f"absent={row['absent_rows']}"
        )

    print("\n--- Peptide ratio distributions ---")
    for row in peptide_ratio_summary:
        if row["peptide_class"] not in {"K", "R", "KR"} or row["n"] == 0:
            continue

        print(
            f"{row['run']:<24} "
            f"{row['ratio']:<4} "
            f"{row['peptide_class']:<2} "
            f"n={row['n']:<4} "
            f"median={fmt(row['median'])}  "
            f"log2median={fmt(row['median_log2'])}  "
            f"MADlog2={fmt(row['mad_log2'])}  "
            f"outliers={row['n_outliers']}"
        )

    print("\n--- Protein ratio medians (descriptive) ---")
    for row in protein_ratio_summary:
        print(
            f"{row['run']:<24} "
            f"{row['ratio']:<4} "
            f"n={row['n']:<4} "
            f"median={fmt(row['median'])}"
        )

    if benchmark_rows:
        print("\n--- PXD003327 benchmark ---")
        for row in benchmark_rows:
            print(
                f"{row['run']:<24} "
                f"{row['ratio']:<4} "
                f"{row['peptide_class']}  "
                f"expected={fmt(row['expected'])}  "
                f"observed={fmt(row['observed_median'])}  "
                f"log2_error={fmt(row['median_log2_error'])}  "
                f"error={fmt(row['percent_error'], 1)}%"
            )

    if intensity_bias_summary:
        print("\n--- Intensity dependence of benchmark error ---")
        for row in intensity_bias_summary:
            print(
                f"{row['run']:<24} "
                f"{row['ratio']:<4} "
                f"{row['peptide_class']}  "
                f"n={row['n']:<4} "
                f"r={fmt(row['pearson_r'])}  "
                f"slope={fmt(row['linear_slope_log2_error_per_log10_intensity'])}  "
                f"lowQ={fmt(row['median_log2_error_lowest_intensity_quartile'])}  "
                f"highQ={fmt(row['median_log2_error_highest_intensity_quartile'])}"
            )

    print("==============================================\n")


def validate_abundance_columns(fieldnames, assays, table_name: str):
    existing = set(abundance_columns(fieldnames))
    expected = {
        abundance_col(fgroup, label)
        for (fgroup, label) in assays
    }

    missing = expected - existing
    extra = existing - expected

    if missing:
        raise ValueError(
            f"{table_name}: expected abundance columns missing: {sorted(missing)}"
        )

    if extra:
        print(
            f"WARNING: {table_name}: abundance columns not represented "
            f"in design: {sorted(extra)}"
        )


def main():
    args = parse_args()

    peptides_path = Path(args.peptides)
    proteins_path = Path(args.proteins)
    design_path = Path(args.design)
    outdir = Path(args.outdir)

    for path in (peptides_path, proteins_path, design_path):
        if not path.is_file():
            raise FileNotFoundError(path)

    outdir.mkdir(parents=True, exist_ok=True)

    file_rows, sample_rows = read_openms_design(design_path)
    assays = build_assay_map(file_rows, sample_rows)

    peptide_rows, peptide_fields = read_quant_table(peptides_path)
    protein_rows, protein_fields = read_quant_table(proteins_path)

    validate_abundance_columns(peptide_fields, assays, "peptides")
    validate_abundance_columns(protein_fields, assays, "proteins")

    channel_summary = build_channel_summary(
        peptide_rows,
        peptide_fields,
        assays,
    )

    completeness_summary = build_completeness_summary(
        peptide_rows,
        assays,
    )

    individual_peptide_ratios = build_individual_peptide_ratios(
        peptide_rows,
        assays,
        args.benchmark,
    )

    peptide_ratio_summary = build_peptide_ratio_summary(
        individual_peptide_ratios,
        args.benchmark,
    )

    protein_ratio_summary = build_protein_ratio_summary(
        protein_rows,
        assays,
    )

    benchmark_rows = build_benchmark_comparison(
        peptide_ratio_summary,
        args.benchmark,
    )

    intensity_bias_summary = build_intensity_bias_summary(
        individual_peptide_ratios,
    )

    write_tsv(outdir / "channel_summary.tsv", channel_summary)
    write_tsv(outdir / "multiplet_completeness.tsv", completeness_summary)
    write_tsv(outdir / "peptide_ratios.tsv", individual_peptide_ratios)
    write_tsv(outdir / "peptide_ratio_summary.tsv", peptide_ratio_summary)
    write_tsv(outdir / "protein_ratio_summary.tsv", protein_ratio_summary)

    if benchmark_rows:
        write_tsv(outdir / "benchmark_comparison.tsv", benchmark_rows)

    if intensity_bias_summary:
        write_tsv(outdir / "intensity_bias_summary.tsv", intensity_bias_summary)

    if args.plots:
        make_plots(
            outdir,
            individual_peptide_ratios,
            peptide_ratio_summary,
            benchmark_rows,
            intensity_bias_summary,
        )

    write_markdown_report(
        outdir / "silac_summary.md",
        peptide_rows,
        protein_rows,
        channel_summary,
        completeness_summary,
        peptide_ratio_summary,
        protein_ratio_summary,
        benchmark_rows,
        intensity_bias_summary,
        args.plots,
    )

    print_terminal_summary(
        peptide_rows,
        protein_rows,
        channel_summary,
        completeness_summary,
        peptide_ratio_summary,
        protein_ratio_summary,
        benchmark_rows,
        intensity_bias_summary,
    )

    print(f"Summary files written to: {outdir}")
    print(f"  {outdir / 'silac_summary.md'}")
    print(f"  {outdir / 'channel_summary.tsv'}")
    print(f"  {outdir / 'multiplet_completeness.tsv'}")
    print(f"  {outdir / 'peptide_ratios.tsv'}")
    print(f"  {outdir / 'peptide_ratio_summary.tsv'}")
    print(f"  {outdir / 'protein_ratio_summary.tsv'}")

    if benchmark_rows:
        print(f"  {outdir / 'benchmark_comparison.tsv'}")

    if intensity_bias_summary:
        print(f"  {outdir / 'intensity_bias_summary.tsv'}")

    if args.plots:
        print(f"  {outdir / 'plots'}")


if __name__ == "__main__":
    main()
