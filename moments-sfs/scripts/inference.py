#!/usr/bin/env python3

import pickle
import sys
import moments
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
    parser.add_argument("--verbose", type=int, default=100, help="Verbosity level for optimization output (default: 100)")
    return parser.parse_args()

def read_ml_from_file(ml_file):
    with open(ml_file, "r") as f:
        ml = float(f.readlines()[0].replace("mL:", "").strip())
    return ml

def main():
    args = parse_arguments()

    # Load mutation rate
    ml = read_ml_from_file(args.ml_file)
    print(f"Using mutation rate: {ml}")

    # Load and process SFS
    print("Loading and projecting folded SFS")
    sf = pickle.load(open(args.sfs_file, "rb"))
    sf = sf.fold()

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

