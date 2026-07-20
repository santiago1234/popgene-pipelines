#!/usr/bin/env python3
"""
CLI: compare the observed mean (averaged across MCMC replicates)
against the null (rate=0) simulated distribution, per reference
population -- an empirical p-value / posterior predictive check.

For each population:
    observed_mean = mean(observed proportion across reps)
    p_value       = fraction of null replicates as extreme or more
                    extreme than observed_mean (two-sided)

Example
-------
    python scripts/compute_null_pvalue.py \\
        --observed results/gnn/observed_combined.tsv \\
        --null results/gnn/null_combined.tsv \\
        --output results/gnn/null_pvalue.tsv
"""

import argparse

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--observed", required=True,
        help="Path to observed_combined.tsv (columns: reference_population, proportion, rep).",
    )
    parser.add_argument(
        "--null", required=True,
        help="Path to null_combined.tsv (columns: reference_population, proportion, null_rep).",
    )
    parser.add_argument(
        "--output", required=True,
        help="Path to write the p-value summary (tsv).",
    )
    return parser.parse_args()


def main():
    args = parse_args()

    observed = pd.read_csv(args.observed, sep="\t")
    null = pd.read_csv(args.null, sep="\t")

    rows = []
    for pop in sorted(observed["reference_population"].unique()):
        obs_mean = observed.loc[observed["reference_population"] == pop, "proportion"].mean()
        null_vals = null.loc[null["reference_population"] == pop, "proportion"]

        null_mean = null_vals.mean()
        direction = "greater" if obs_mean > null_mean else "less"

        if direction == "greater":
            n_as_extreme = int((null_vals >= obs_mean).sum())
        else:
            n_as_extreme = int((null_vals <= obs_mean).sum())

        n_null = len(null_vals)
        p_one_sided = n_as_extreme / n_null
        p_two_sided = min(1.0, 2 * p_one_sided)

        rows.append({
            "reference_population": pop,
            "observed_mean": obs_mean,
            "null_mean": null_mean,
            "direction": direction,
            "n_null": n_null,
            "n_as_extreme_or_more": n_as_extreme,
            "p_value_one_sided": p_one_sided,
            "p_value_two_sided": p_two_sided,
        })

    result = pd.DataFrame(rows)
    result.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}\n{result.to_string(index=False)}")


if __name__ == "__main__":
    main()
