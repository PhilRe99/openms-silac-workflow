#!/usr/bin/env python3

import sys
import re
from pathlib import Path
import numpy as np
import pandas as pd


EXPECTED = {
    "Chris_Ecoli_4-1": {
        "K": {"H/L": 0.25},
        "R": {"H/L": 4.0},
    },
    "Chris_Ecoli_1-1": {
        "K": {"H/L": 1.0},
        "R": {"H/L": 1.0},
    },
    "Chris_Ecoli_1-2-4": {
        "K": {"M/L": 2.0, "H/L": 4.0, "H/M": 2.0},
        "R": {"M/L": 0.5, "H/L": 0.25, "H/M": 0.5},
    },
}


def read_openms_peptide_csv(path):
    # OpenMS writes several comment lines beginning with "#".
    # The actual table is tab-separated.
    return pd.read_csv(path, sep="\t", comment="#")


def strip_modifications(sequence):
    """
    Example:
    YWNPK(Label:13C(6)15N(2)) -> YWNPK
    M(Oxidation)LEWFK         -> MLEWFK
    """
    return re.sub(r"\([^)]*\)", "", sequence)


def peptide_type(sequence):
    """
    Keep only peptides containing exactly one SILAC-labelable residue:
      K peptides: exactly one K and zero R
      R peptides: exactly one R and zero K
    """
    seq = strip_modifications(sequence)

    k_count = seq.count("K")
    r_count = seq.count("R")

    if k_count == 1 and r_count == 0:
        return "K"

    if r_count == 1 and k_count == 0:
        return "R"

    return None


def summarize_ratio(df, numerator, denominator):
    valid = (
        df[numerator].notna()
        & df[denominator].notna()
        & (df[numerator] > 0)
        & (df[denominator] > 0)
    )

    ratio = df.loc[valid, numerator] / df.loc[valid, denominator]
    log2_ratio = np.log2(ratio)

    return {
        "n": len(ratio),
        "median": ratio.median(),
        "median_log2": log2_ratio.median(),
        "q25_log2": log2_ratio.quantile(0.25),
        "q75_log2": log2_ratio.quantile(0.75),
    }


def analyze(path):
    df = read_openms_peptide_csv(path)

    basename = Path(path).name.removesuffix(".peptides.csv")

    if basename not in EXPECTED:
        raise ValueError(f"No expected ratios defined for {basename}")

    abundance_cols = [
        col for col in df.columns
        if col.startswith("abundance_")
    ]

    df["type"] = df["peptide"].apply(peptide_type)

    print()
    print("=" * 75)
    print(basename)
    print("=" * 75)

    for residue in ["K", "R"]:
        subset = df[df["type"] == residue]

        print(f"\n{residue} peptides: {len(subset)}")

        comparisons = []

        if len(abundance_cols) == 2:
            comparisons = [
                ("H/L", abundance_cols[1], abundance_cols[0])
            ]

        elif len(abundance_cols) == 3:
            comparisons = [
                ("M/L", abundance_cols[1], abundance_cols[0]),
                ("H/L", abundance_cols[2], abundance_cols[0]),
                ("H/M", abundance_cols[2], abundance_cols[1]),
            ]

        else:
            raise ValueError(
                f"Expected 2 or 3 abundance columns, found {len(abundance_cols)}"
            )

        for name, numerator, denominator in comparisons:
            result = summarize_ratio(subset, numerator, denominator)
            expected = EXPECTED[basename][residue][name]

            error_percent = (
                (result["median"] - expected) / expected * 100
            )

            print(
                f"  {name:3s} "
                f"expected={expected:6.3f}  "
                f"observed={result['median']:6.3f}  "
                f"log2={result['median_log2']:6.3f}  "
                f"error={error_percent:+6.1f}%  "
                f"n={result['n']}"
            )

            print(
                f"      log2 IQR: "
                f"{result['q25_log2']:.3f} to "
                f"{result['q75_log2']:.3f}"
            )


if __name__ == "__main__":

    if len(sys.argv) < 2:
        print(
            "Usage:\n"
            "  python3 python_scripts/analysis/benchmark_silac_ratios.py "
            "results/PXD003327/single/*/*.peptides.csv\n"
            "For merged mzML results, use summarize_silac_results.py instead."
        )
        sys.exit(1)

    for path in sys.argv[1:]:
        analyze(path)
