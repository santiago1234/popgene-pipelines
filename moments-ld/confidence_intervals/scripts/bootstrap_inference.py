#!/usr/bin/env python3
"""
Run LD-based demographic inference on a SINGLE bootstrap replicate (index 0).

Flow:
  1) Read chunked LD stats pickles named ld_stats_chunk_<IDX>.pkl in --input-dir
  2) Build bootstrapable dataset
  3) Use the first bootstrap replicate (index 0)
  4) Optimize with moments.Demes and write outputs
"""
import argparse
import glob
import os
import re
import pickle
import sys
from typing import Dict, List

import numpy as np
import pandas as pd
import demes
import moments
import moments.LD
import moments.Demes


def load_region_stats(pkl_files: List[str]) -> Dict[int, dict]:
    """Load per-chunk LD stat pickles .../ld_stats_chunk_<IDX>.pkl -> {idx: data_dict}."""
    region_stats = {}
    for file_path in pkl_files:
        fname = os.path.basename(file_path)
        match = re.search(r"ld_stats_chunk_(\d+)\.pkl", fname)
        if not match:
            continue
        idx = int(match.group(1))
        with open(file_path, "rb") as f:
            region_stats[idx] = pickle.load(f)
    return region_stats


def main():
    parser = argparse.ArgumentParser(
        description="Run LD-based demographic inference on a single bootstrap replicate (index 0) using moments.Demes."
    )

    # Inputs
    parser.add_argument("--input-dir", required=True,
                        help="Directory containing ld_stats_chunk_<IDX>.pkl files.")
    parser.add_argument("--demes-graph", required=True,
                        help="Path to input Demes YAML (top optimization model).")
    parser.add_argument("--params", required=True,
                        help="Path to moments.Demes inference options YAML (bounds, free/fixed, etc.).")

    # Outputs
    parser.add_argument("--output-model", required=True,
                        help="Path to write the optimized Demes YAML.")
    parser.add_argument("--output-csv", required=True,
                        help="Path to write a CSV table of optimized parameters (plus log_likelihood).")

    # Optimizer
    parser.add_argument("--method", choices=["fmin", "powell", "lbfgsb"], default="lbfgsb",
                        help="Optimization method (default: lbfgsb).")
    parser.add_argument("--perturb", type=float, default=0.0,
                        help="Scale of random perturbation of initial params (default: 0.0).")
    parser.add_argument("--seed", type=int, default=None,
                    help="Random seed for reproducible bootstrap resampling.")
    parser.add_argument("--maxiter", type=int, default=10000,
                        help="Max iterations for optimizer (default: 10000).")
    parser.add_argument("--verbose", type=int, default=200,
                        help="Verbosity for optimization (default: 100).")

    args = parser.parse_args()

    # --- Fixed constants ---
    NORM_IDX = 0

    # --- Basic checks ---
    if not os.path.isdir(args.input_dir):
        sys.exit(f"[error] --input-dir not found: {args.input_dir}")



    # Collect chunk files (fixed pattern)
    pkl_files = sorted(glob.glob(os.path.join(args.input_dir, "ld_stats_chunk_*.pkl")))
    if not pkl_files:
        sys.exit(f"[error] No pickle files found with pattern: {os.path.join(args.input_dir, 'ld_stats_chunk_*.pkl')}")

    # Load region stats
    region_stats = load_region_stats(pkl_files)
    if not region_stats:
        sys.exit("[error] No region stats loaded; ensure files are named 'ld_stats_chunk_<IDX>.pkl' and readable.")

    # Build bootstrap-ready dataset & metadata
    mv = moments.LD.Parsing.bootstrap_data(region_stats)

    # Recombination bin edges: read from the data, so that the model and the data use the same bins
    r_bins = np.array([b[0] for b in mv["bins"]] + [mv["bins"][-1][1]])


    # Remove normalization from aggregated data to get varcovs aligned
    _, varcovs_all = moments.LD.Inference.remove_normalized_data(
        mv["means"], mv["varcovs"], normalization=NORM_IDX, num_pops=len(mv["pops"])
    )
    if args.seed is not None:
        np.random.seed(args.seed)
    # Build one bootstrap replicate and use index 0
    boot_means_list = moments.LD.Parsing.get_bootstrap_sets(
        region_stats, num_bootstraps=1, normalization=NORM_IDX
    )
    if not boot_means_list:
        sys.exit("[error] get_bootstrap_sets returned no bootstrap means.")
    means_boot = boot_means_list[0]

    # Run optimization (will raise on error)
    result = moments.Demes.Inference.optimize_LD(
        deme_graph=args.demes_graph,
        inference_options=args.params,
        rs=r_bins,
        means=means_boot,
        varcovs=varcovs_all,
        pop_ids=mv["pops"],
        normalization=mv["pops"][NORM_IDX],
        output=args.output_model,
        verbose=args.verbose,
        perturb=args.perturb,
        log=True,
        maxiter=args.maxiter,
        overwrite=True,
        method=args.method,
    )

    # Save results
    param_names, optimal_values, log_likelihood = result

    out_dir = os.path.dirname(os.path.abspath(args.output_csv))
    if out_dir:
        os.makedirs(out_dir, exist_ok=True)

    results_df = pd.DataFrame({
        "parameter": list(param_names) + ["log_likelihood"],
        "value": list(optimal_values) + [log_likelihood]
    })
    results_df.to_csv(args.output_csv, index=False)

    print("Inference complete.")
    print("Log-likelihood:", log_likelihood)
    print(results_df)


if __name__ == "__main__":
    main()

