#!/usr/bin/env python3
"""
CLI: combine per-chromosome GNN results for the same replicate into a
single population-level table.

Two aggregation steps:
1. Collapse query nodes -> population, per chromosome (simple mean
   across nodes -- each individual weighs equally).
2. Combine chromosomes -> one value, weighted by sequence_length
   (a longer chromosome contributes more genomic evidence, so a
   plain unweighted mean across chromosomes would be wrong).

Example
-------
    python scripts/combine_chromosomes_gnn.py \\
        --inputs results/gnn/observed/chr21.1.tsv results/gnn/observed/chr22.1.tsv \\
        --output results/gnn/observed/combined.rep1.tsv
"""

import argparse

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--inputs", required=True, nargs="+",
        help="Per-chromosome GNN tsv files for the same replicate "
             "(as written by scripts/compute_gnn.py).",
    )
    parser.add_argument(
        "--output", required=True,
        help="Path to write the combined, population-level tsv.",
    )
    return parser.parse_args()


def combine_chromosomes(paths):
    per_chrom = []

    for path in paths:
        df = pd.read_csv(path, sep="\t")
        population_cols = [c for c in df.columns if c not in ("node", "sequence_length")]

        long = df.melt(
            id_vars=["node", "sequence_length"],
            value_vars=population_cols,
            var_name="reference_population",
            value_name="proportion",
        )

        # step 1: collapse nodes -> population, per chromosome
        chrom_summary = (
            long.groupby(["reference_population", "sequence_length"])["proportion"]
            .mean()
            .reset_index()
        )
        per_chrom.append(chrom_summary)

    combined = pd.concat(per_chrom, ignore_index=True)
    combined["weighted"] = combined["proportion"] * combined["sequence_length"]

    # step 2: combine chromosomes, weighted by sequence_length
    result = (
        combined.groupby("reference_population")
        .agg(weighted_sum=("weighted", "sum"), total_length=("sequence_length", "sum"))
        .assign(proportion=lambda d: d["weighted_sum"] / d["total_length"])
        .reset_index()[["reference_population", "proportion", "total_length"]]
    )

    return result


def main():
    args = parse_args()

    result = combine_chromosomes(args.inputs)

    result.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}\n{result}")


if __name__ == "__main__":
    main()
