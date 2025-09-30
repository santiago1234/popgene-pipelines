#!/usr/bin/env python3
"""
Summarize bootstrap parameter fits (Snakemake-friendly).

Inputs: one or more CSVs with columns: parameter,value
Outputs:
  - --out-summary CSV with mean/median/std, 95% percentile CI, normal approx CI
  - --out-long    CSV with stacked rows (replicate, parameter, value, source_file)

Example:
  python summarize_bootstrap_params.py \
    --out-summary results/bootstrap/bootstrap_summary.csv \
    --out-long    results/bootstrap/bootstrap_long.csv \
    --alpha 0.05 --exclude-loglik \
    results/bootstrap/fit_params_boot_0.csv ... fit_params_boot_99.csv
"""
import argparse
import os
import re
import sys
import numpy as np
import pandas as pd

Z_975 = 1.959963984540054  # two-sided 95%

def parse_replicate_id(path: str):
    m = re.search(r"fit_params_boot_(\d+)\.csv$", os.path.basename(path))
    return int(m.group(1)) if m else None

def read_one_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "parameter" not in df.columns or "value" not in df.columns:
        sys.exit(f"[error] Missing required columns in {path}. Need 'parameter' and 'value'.")
    df = df[["parameter", "value"]].copy()
    df["replicate"] = parse_replicate_id(path)
    df["source_file"] = path
    df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df = df.dropna(subset=["value"])
    return df

def summarize(values: np.ndarray, alpha: float):
    n = values.size
    mean = float(np.mean(values)) if n else np.nan
    median = float(np.median(values)) if n else np.nan
    std = float(np.std(values, ddof=1)) if n > 1 else np.nan
    se = float(std / np.sqrt(n)) if n > 1 else np.nan
    lo_pct = float(np.quantile(values, alpha/2)) if n else np.nan
    hi_pct = float(np.quantile(values, 1 - alpha/2)) if n else np.nan
    lo_norm = float(mean - Z_975 * se) if n > 1 else np.nan
    hi_norm = float(mean + Z_975 * se) if n > 1 else np.nan
    return {
        "n": n,
        "mean": mean,
        "median": median,
        "std": std,
        "se": se,
        f"pct_{100*(alpha/2):.1f}": lo_pct,
        f"pct_{100*(1 - alpha/2):.1f}": hi_pct,
        "ci_norm_lo": lo_norm,
        "ci_norm_hi": hi_norm,
        "min": float(np.min(values)) if n else np.nan,
        "max": float(np.max(values)) if n else np.nan,
    }

def main():
    p = argparse.ArgumentParser()
    p.add_argument("--out-summary", required=True, help="Path to write summary CSV.")
    p.add_argument("--out-long", required=True, help="Path to write stacked long CSV.")
    p.add_argument("--alpha", type=float, default=0.05, help="Alpha for percentile CI (default 0.05 => 95% CI).")
    p.add_argument("inputs", nargs="+", help="Input CSV files (fit_params_boot_<i>.csv).")
    args = p.parse_args()

    if not args.inputs:
        sys.exit("[error] No input CSVs provided.")

    frames = [read_one_csv(f) for f in args.inputs]
    long_df = pd.concat(frames, ignore_index=True)

    rows = []
    for param, g in long_df.groupby("parameter", sort=True):
        vals = g["value"].to_numpy()
        row = {"parameter": param}
        row.update(summarize(vals, args.alpha))
        rows.append(row)

    summary_df = pd.DataFrame(rows).sort_values("parameter").reset_index(drop=True)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_summary)), exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_long)), exist_ok=True)

    summary_df.to_csv(args.out_summary, index=False)
    long_df[["replicate", "parameter", "value", "source_file"]] \
        .sort_values(["parameter", "replicate", "source_file"]) \
        .to_csv(args.out_long, index=False)

    print(f"Wrote {args.out_summary} and {args.out_long}. "
          f"Files summarized: {len(args.inputs)}; parameters: {summary_df.shape[0]}.")

if __name__ == "__main__":
    main()

