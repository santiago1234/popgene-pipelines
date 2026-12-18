#!/usr/bin/env python3

import os
import glob
import pickle
import re
import argparse
import numpy as np
import pandas as pd
import moments.LD
import moments.Demes

def load_region_stats(pkl_files):
    region_stats = {}
    for file_path in pkl_files:
        match = re.search(r"ld_stats_chunk_(\d+)\.pkl", os.path.basename(file_path))
        if match:
            idx = int(match.group(1))
            with open(file_path, "rb") as f:
                region_stats[idx] = pickle.load(f)
    return region_stats

def main():
    parser = argparse.ArgumentParser(description="Compute standard errors via bootstrap LD.")

    parser.add_argument("--demes-graph", required=True, help="YAML file of the fitted Demes model.")
    parser.add_argument("--params", required=True, help="Inference parameters YAML.")
    parser.add_argument("--ld-stats", required=True, help="Bootstrapped LD statistics pickle.")
    parser.add_argument("--ld-stats-dir", required=True, help="Directory containing region LD stat pkl files.")
    parser.add_argument("--inferred-csv", required=True, help="CSV with MLE parameter values.")
    parser.add_argument("--output-csv", required=True, help="Path to save the updated CSV with stderr.")

    args = parser.parse_args()

    # Load full LD stats
    with open(args.ld_stats, 'rb') as f:
        ld_data = pickle.load(f)

    means, varcovs = moments.LD.Inference.remove_normalized_data(
        ld_data["means"],
        ld_data["varcovs"],
        normalization=0,
        num_pops=len(ld_data["pops"])
    )

    # Recombination bin edges: read from the data, so that the model and the data use the same bins
    bins = np.array([b[0] for b in ld_data["bins"]] + [ld_data["bins"][-1][1]])

    # Remove unwanted stats
    stats = [[x for x in inner if x not in ("pi2_0_0_0_0", "H_0_0")] for inner in ld_data['stats']]

    # Load region-based bootstrap stats
    pkl_files = sorted(glob.glob(os.path.join(args.ld_stats_dir, "ld_stats_chunk_*.pkl")))
    region_stats = load_region_stats(pkl_files)

    print(f"Found {len(pkl_files)} chunk files.")
    print(f"Loaded {len(region_stats)} regions.")

    norm_idx = 0
    num_boots = len(region_stats)

    bootstrap_sets = moments.LD.Parsing.get_bootstrap_sets(
        region_stats, num_bootstraps=num_boots, normalization=norm_idx
    )

    # Compute standard errors
    stderr = moments.Demes.Inference.uncerts_LD(
        deme_graph=args.demes_graph,
        inference_options=args.params,
        means=means,
        varcovs=varcovs,
        pop_ids=ld_data["pops"],
        normalization=ld_data["pops"][0],
        bootstraps=bootstrap_sets,
        rs=bins,
        method="GIM",
        statistics=stats,
        verbose=True
    )

    # Append to CSV
    df = pd.read_csv(args.inferred_csv)

    # Add standard errors (same length as parameters, +1 for log-likelihood)
    df['stderr'] = np.append(stderr, np.nan)
    df['ci_lower'] = df['value'] - 1.96 * df['stderr']
    df['ci_upper'] = df['value'] + 1.96 * df['stderr']

    # Save output
    df.to_csv(args.output_csv, index=False)

    print("Saved confidence intervals to:", args.output_csv)

if __name__ == "__main__":
    main()

