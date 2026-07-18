#!/usr/bin/env python3
"""
CLI: consolidate many per-file GNN results into a single tidy,
population-level table -- works for both simulated
(rate_{rate_idx}.sim_{sim_rep}.tsv, per-node/wide) and observed,
already-combined (combined.rep{rep}.tsv, per-population/long) files.

The two input shapes are told apart automatically (presence of a
"node" column); identifying columns (rate_idx/sim_rep, or rep) are
extracted from each filename via a user-supplied regex with named
groups, so the same script covers both cases.

Example (simulated)
--------------------
    python scripts/consolidate_gnn.py \\
        --inputs results/gnn/simulated/*.tsv \\
        --filename-regex 'rate_(?P<rate_idx>\\d+)\\.sim_(?P<sim_rep>\\d+)\\.tsv' \\
        --rate-manifest results/models/rate_manifest.tsv \\
        --output results/gnn/simulated_combined.tsv

Example (observed)
--------------------
    python scripts/consolidate_gnn.py \\
        --inputs results/gnn/observed/combined.rep*.tsv \\
        --filename-regex 'combined\\.rep(?P<rep>\\d+)\\.tsv' \\
        --output results/gnn/observed_combined.tsv
"""

import argparse
import os
import re

import pandas as pd


def parse_args():
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "--inputs", required=True, nargs="+",
        help="Per-file GNN result paths to consolidate.",
    )
    parser.add_argument(
        "--filename-regex", required=True,
        help="Regex with named groups (?P<name>...) to extract "
             "identifying columns (e.g. rate_idx/sim_rep, or rep) "
             "from each input's filename.",
    )
    parser.add_argument(
        "--rate-manifest", default=None,
        help="Optional path to rate_manifest.tsv (rate_idx -> rate). "
             "If given and 'rate_idx' is one of the extracted groups, "
             "the actual rate value is joined in.",
    )
    parser.add_argument(
        "--output", required=True,
        help="Path to write the consolidated tidy tsv.",
    )
    return parser.parse_args()


def process_file(path, filename_regex):
    df = pd.read_csv(path, sep="\t")

    match = filename_regex.search(os.path.basename(path))
    if match is None:
        raise ValueError(f"Filename regex did not match: {path}")
    tags = match.groupdict()

    if "node" in df.columns:
        # wide, per-node format (raw simulated/observed compute_gnn.py output)
        id_cols = [c for c in ("node", "sequence_length") if c in df.columns]
        population_cols = [c for c in df.columns if c not in id_cols]
        long = df.melt(
            id_vars=id_cols, value_vars=population_cols,
            var_name="reference_population", value_name="proportion",
        )
        summary = long.groupby("reference_population")["proportion"].mean().reset_index()
    else:
        # already population-level / long (e.g. combine_chromosomes_gnn output)
        summary = df[["reference_population", "proportion"]].copy()

    for name, value in tags.items():
        summary[name] = int(value) if value.isdigit() else value

    return summary


def main():
    args = parse_args()

    filename_regex = re.compile(args.filename_regex)

    tables = [process_file(path, filename_regex) for path in args.inputs]
    combined = pd.concat(tables, ignore_index=True)

    if args.rate_manifest is not None and "rate_idx" in combined.columns:
        rate_manifest = pd.read_csv(args.rate_manifest, sep="\t")
        combined = combined.merge(rate_manifest, on="rate_idx", how="left")

    combined.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output} ({len(combined)} rows)\n{combined.head()}")


if __name__ == "__main__":
    main()
