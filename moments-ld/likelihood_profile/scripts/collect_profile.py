#!/usr/bin/env python3
"""
Collect profile likelihood results into a summary CSV.

Reads all per-point CSV files from a likelihood profile run and
produces a single summary table with three columns:
  - point          : 1-based index of the profile point
  - rate           : fixed parameter value at that point
  - log_likelihood : best log-likelihood found at that point

Usage:
    python collect_profile.py \\
        --profile-name maize_migration \\
        --min-value 1e-5 \\
        --max-value 0.015 \\
        --n-points 20 \\
        --scale log \\
        --input-dir /scratch/maize_migration/inference/ \\
        --output /results/maize_migration/profile_summary.csv
"""

import argparse
import os
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser(
        description="Collect profile likelihood results into a summary CSV.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__
    )
    parser.add_argument("--profile-name", required=True,
                        help="Name of the profile (used in output header comment).")
    parser.add_argument("--min-value", type=float, required=True,
                        help="Minimum parameter value used in the profile.")
    parser.add_argument("--max-value", type=float, required=True,
                        help="Maximum parameter value used in the profile.")
    parser.add_argument("--n-points", type=int, required=True,
                        help="Number of profile points.")
    parser.add_argument("--scale", choices=["log", "linear"], default="log",
                        help="Scale used for the profile grid (default: log).")
    parser.add_argument("--input-dir", required=True,
                        help="Directory containing point_<N>.csv files.")
    parser.add_argument("--output", required=True,
                        help="Path for the output summary CSV.")

    args = parser.parse_args()

    # --- Regenerate grid values ---
    if args.scale == "log":
        values = np.logspace(
            np.log10(args.min_value),
            np.log10(args.max_value),
            args.n_points
        )
    else:
        values = np.linspace(args.min_value, args.max_value, args.n_points)

    # --- Collect likelihoods ---
    rows = []
    for point_idx, rate_value in enumerate(values, start=1):
        csv_path = os.path.join(args.input_dir, f"point_{point_idx}.csv")
        try:
            df = pd.read_csv(csv_path)
            ll = df.loc[df["parameter"] == "log_likelihood", "value"].values[0]
        except FileNotFoundError:
            print(f"  [MISSING] point_{point_idx}.csv — setting LL to NaN")
            ll = float("nan")
        except Exception as e:
            print(f"  [ERROR] point_{point_idx}.csv — {e} — setting LL to NaN")
            ll = float("nan")

        rows.append({
            "point":          point_idx,
            "rate":           rate_value,
            "log_likelihood": ll
        })

    # --- Build summary dataframe ---
    summary = pd.DataFrame(rows)[["point", "rate", "log_likelihood"]]

    # --- Compute delta LL relative to maximum ---
    max_ll = summary["log_likelihood"].max()
    summary["delta_ll"] = summary["log_likelihood"] - max_ll

    # --- Save ---
    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)
    summary.to_csv(args.output, index=False)

    # --- Print to stdout ---
    print(f"\nProfile: {args.profile_name}")
    print(f"Scale: {args.scale} | Range: [{args.min_value:.2e}, {args.max_value:.2e}] | Points: {args.n_points}")
    print(f"Best LL: {max_ll:.4f} at rate = {summary.loc[summary['log_likelihood'].idxmax(), 'rate']:.4e}")
    print(f"\n{summary.to_string(index=False)}")
    print(f"\nSummary saved to: {args.output}")


if __name__ == "__main__":
    main()
