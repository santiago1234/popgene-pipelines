#!/usr/bin/env python3

import pickle
import sys
import moments
import numpy as np
import pandas as pd
import argparse

def parse_arguments():
    parser = argparse.ArgumentParser(description="Optimize a demographic model to fit a data spectrum using moments.Demes.")
    parser.add_argument("--model", required=True, help="Path to the model YAML file")
    parser.add_argument("--parameters", required=True, help="Path to the options YAML file")
    parser.add_argument("--sfs-file", required=True, help="Path to the folded spectrum file (Pickle format)")
    parser.add_argument("--ml-file", required=True, help="Path to the mutation rate file")
    parser.add_argument("--output-model", required=True, help="Output path for the optimized model YAML file")
    parser.add_argument("--output-csv", required=True, help="Output path for the optimized parameters and log-likelihood CSV file")
    parser.add_argument("--verbose", type=int, default=50, help="Verbosity level for optimization output (default: 50)")
    parser.add_argument("--project-to", type=int, default=20,
                        help=(
                            "Target haploid sample size for projection (default: 20). "
                            "Each population is projected to min(current_n, target), so populations "
                            "already smaller than the target are left unchanged. "
                            "n=20 resolves alleles down to 5%% frequency, improving power to detect "
                            "rare shared variants from migration, at modest compute cost for 3-pop models. "
                            "Use --project-to 0 to disable projection entirely."
                        ))
    return parser.parse_args()

def read_ml_from_file(ml_file):
    with open(ml_file, "r") as f:
        ml = float(f.readlines()[0].replace("mL:", "").strip())
    return ml

def project_sfs(fs, target=None):
    """
    Project SFS to a target haploid sample size per population.
    If target is None, uses the minimum n across all populations.
    Each axis is projected to min(current_n, target) independently.
    """
    current_ns = [s - 1 for s in fs.shape]  # shape = n+1 per pop

    if target == 0:
        print("\n--- SFS Projection: skipped (--project-to 0) ---")
        return fs

    new_ns = [min(n, target) for n in current_ns]

    print("\n--- SFS Projection ---")
    for pop, old, new in zip(fs.pop_ids, current_ns, new_ns):
        status = "projected down" if new < old else "unchanged"
        print(f"  {pop}: {old} -> {new} haploids  ({status})")

    return fs.project(new_ns)

def print_sfs_stats(fs, label="SFS"):
    ns = [s - 1 for s in fs.shape]
    total_snps = fs.S()
    total_counts = np.ma.sum(fs)
    print(f"\n--- {label} Stats ---")
    print(f"  Populations : {fs.pop_ids}")
    print(f"  Sample sizes: {ns} haploids")
    print(f"  Shape       : {fs.shape}")
    print(f"  Folded      : {fs.folded}")
    print(f"  S (seg sites): {total_snps:.0f}")
    print(f"  Total counts: {total_counts:.0f}")

def main():
    args = parse_arguments()

    # Load mutation rate
    ml = read_ml_from_file(args.ml_file)
    print(f"Using mutation rate: {ml}")

    # Load SFS
    print("\nLoading SFS...")
    sf = pickle.load(open(args.sfs_file, "rb"))
    print_sfs_stats(sf, label="Original SFS")

    # Project
    sf = project_sfs(sf, target=args.project_to)
    print_sfs_stats(sf, label="Projected SFS")

    # Fold
    sf = sf.fold()
    print_sfs_stats(sf, label="Projected + Folded SFS")

    # Run inference
    param_names, opt_params, ll = moments.Demes.Inference.optimize(
        deme_graph=args.model,
        inference_options=args.parameters,
        data=sf,
        output=args.output_model,
        fit_ancestral_misid=False,
        uL=ml,
        perturb=0.3,
        maxiter=10000,
        verbose=args.verbose,
        log=True,
        overwrite=True
    )

    # Save parameters + log-likelihood in one CSV
    df = pd.DataFrame({
        "parameter": param_names + ["log_likelihood"],
        "value": list(opt_params) + [ll]
    })
    df.to_csv(args.output_csv, index=False)

    print("Optimization complete.")
    print("Log-likelihood:", ll)
    print(df)

if __name__ == "__main__":
    main()
