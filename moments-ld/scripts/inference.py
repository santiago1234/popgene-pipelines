#!/usr/bin/env python3

#!/usr/bin/env python3

import pickle
import demes
import numpy as np
import pandas as pd
import moments.LD
import moments.Demes
import argparse

def main():
    parser = argparse.ArgumentParser(
        description="Run LD-based demographic inference using moments.Demes."
    )

    parser.add_argument(
        "--demes-graph",
        required=True,
        help="Path to the input Demes model YAML file."
    )
    parser.add_argument(
        "--params",
        required=True,
        help="Path to the inference parameter YAML file."
    )
    parser.add_argument(
        "--ld-stats",
        required=True,
        help="Path to the bootstrapped LD statistics pickle file."
    )
    parser.add_argument(
        "--output-model",
        required=True,
        help="Path where the inferred model YAML will be saved."
    )
    parser.add_argument(
        "--output-csv",
        required=True,
        help="Path to save a CSV table with optimized parameter values."
    )
    parser.add_argument(
        "--verbose",
        type=int,
        default=100,
        help="Verbosity level for optimization output (default: 100)."
    )
    parser.add_argument(
        "--method",
        choices=["fmin", "powell", "lbfgsb"],
        default="fmin",
        help="Optimization method to use (default: 'fmin')."
    )
    parser.add_argument(
        "--perturb",
        type=float,
        default=0.0,
        help="Amount to perturb the initial parameters (default: 0.0)."
    )

    args = parser.parse_args()

    # === Load LD statistics ===
    with open(args.ld_stats, 'rb') as f:
        ld_data = pickle.load(f)

    # === Recombination bin edges: read from the data, so that the model and the data use the same bins ===
    r_bins = np.array([b[0] for b in ld_data["bins"]] + [ld_data["bins"][-1][1]])
    print("Recombination bin edges:", r_bins)

    means, varcovs = moments.LD.Inference.remove_normalized_data(
        ld_data["means"],
        ld_data["varcovs"],
        normalization=0,
        num_pops=len(ld_data["pops"])
    )

    # === Run inference ===
    result = moments.Demes.Inference.optimize_LD(
        deme_graph=args.demes_graph,
        inference_options=args.params,
        rs=r_bins,
        means=means,
        varcovs=varcovs,
        pop_ids=ld_data["pops"],
        normalization=ld_data["pops"][0],
        output=args.output_model,
        verbose=args.verbose,
        perturb=args.perturb,
        log=True,
        maxiter=5000,
        overwrite=True,
        method=args.method
    )

    # === Save results ===
    param_names, optimal_values, log_likelihood = result

    results_df = pd.DataFrame({
        "parameter": param_names + ["log_likelihood"],
        "value": list(optimal_values) + [log_likelihood]
    })

    results_df.to_csv(args.output_csv, index=False)

    print("Inference complete.")
    print("Log-likelihood:", log_likelihood)
    print(results_df)

if __name__ == "__main__":
    main()

