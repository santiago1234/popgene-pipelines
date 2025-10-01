#!/usr/bin/env python3
"""
Summarize bootstrap parameter fits (Snakemake-friendly).

Reads one or more CSVs with columns: parameter,value
Writes:
  - --out-summary CSV with mean/median/std, 95% percentile CI, normal-approx CI
  - --out-long    CSV with stacked rows (replicate, parameter, value, source_file)

Notes:
- Rows with parameter == "__ERROR__" (placeholders from failed jobs) are ignored.
- Use --exclude-loglik to drop 'log_likelihood' from summaries.
"""
import argparse
import os
import re
import sys
import numpy as np
import pandas as pd

Z_975 = 1.959963984540054  # two-sided 95%

SUMMARY_COLUMNS = [
    "parameter","n","mean","median","std","se",
    "pct_2.5","pct_97.5","ci_norm_lo","ci_norm_hi","min","max"
]

def parse_replicate_id(path: str):
    m = re.search(r"fit_params_boot_(\d+)\.csv$", os.path.basename(path))
    return int(m.group(1)) if m else None

def read_one_csv(path: str) -> pd.DataFrame:
    df = pd.read_csv(path)
    if "parameter" not in df.columns or "value" not in df.columns:
        sys.exit(f"[error] Missing required columns in {path}. Need 'parameter' and 'value'.")
    df = df[["parameter", "value"]].copy()
    # Drop placeholder error rows from failed bootstraps
    df = df[df["parameter"] != "__ERROR__"]
    df["replicate"] = parse_replicate_id(path)
    df["source_file"] = path
    df["value"] = pd.to_numeric(df["value"], errors="coerce")
    df = df.dropna(subset=["value"])
    return df

def summarize(values: np.ndarray, alpha: float):
    n = values.size
    if n == 0:
        return {k: (np.nan if k != "n" else 0) for k in SUMMARY_COLUMNS if k != "parameter"}
    mean = float(np.mean(values))
    median = float(np.median(values))
    std = float(np.std(values, ddof=1)) if n > 1 else np.nan
    se = float(std / np.sqrt(n)) if n > 1 else np.nan
    lo_pct = float(np.quantile(values, alpha/2))
    hi_pct = float(np.quantile(values, 1 - alpha/2))
    lo_norm = float(mean - Z_975 * se) if n > 1 else np.nan
    hi_norm = float(mean + Z_975 * se) if n > 1 else np.nan
    vmin = float(np.min(values))
    vmax = float(np.max(values))
    return {
        "n": n, "mean": mean, "median": median, "std": std, "se": se,
        "pct_2.5": lo_pct, "pct_97.5": hi_pct,
        "ci_norm_lo": lo_norm, "ci_norm_hi": hi_norm,
        "min": vmin, "max": vmax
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
    # concat still works if some frames are empty
    long_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame(columns=["parameter","value","replicate","source_file"])

    # Build summary
    rows = []
    for param, g in long_df.groupby("parameter", sort=True):
        vals = g["value"].to_numpy()
        row = {"parameter": param}
        row.update(summarize(vals, args.alpha))
        rows.append(row)

    if rows:
        summary_df = pd.DataFrame(rows).sort_values("parameter").reset_index(drop=True)
    else:
        summary_df = pd.DataFrame(columns=SUMMARY_COLUMNS)

    os.makedirs(os.path.dirname(os.path.abspath(args.out_summary)), exist_ok=True)
    os.makedirs(os.path.dirname(os.path.abspath(args.out_long)), exist_ok=True)

    summary_df.to_csv(args.out_summary, index=False)
    long_df[["replicate", "parameter", "value", "source_file"]].sort_values(
        ["parameter", "replicate", "source_file"], na_position="last"
    ).to_csv(args.out_long, index=False)

    print(f"Wrote {args.out_summary} and {args.out_long}. "
          f"Files summarized: {len(args.inputs)}; parameters: {summary_df.shape[0]}.")

if __name__ == "__main__":
    main()

