#!/usr/bin/env python3
"""
CLI: simulate ancestry under a demes model, matching the sample sizes
of a real sample_map, and write the resulting tree sequence to disk
(tszip-compressed, consistent with simutils.io.load_tree_sequence).

Thin wrapper around simutils.simulate -- runnable standalone or from
Snakemake.

Example
-------
    python scripts/simulate_tree_sequence.py \\
        --demes-model results/models/rate_0.yaml \\
        --sample-map data/sample_map.txt \\
        --populations NahuaWest Loja Tzotzil European \\
        --sequence-length 50000000 \\
        --recombination-rate 1e-8 \\
        --seed 1 \\
        --output results/simulations/rate_0.tsz
"""

import argparse

import pandas as pd
import tszip

from simutils.simulate import (
    load_demes_graph,
    demography_from_graph,
    sample_sizes_from_sample_map,
    simulate_ancestry,
)


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--demes-model", required=True,
        help="Path to the demes yaml to simulate under (e.g. a scenario "
             "model from scripts/generate_migration_model.py).",
    )
    parser.add_argument(
        "--sample-map", required=True,
        help="Path to sample_map.txt (columns: sample_id, population) "
             "used to derive matching sample sizes.",
    )
    parser.add_argument(
        "--populations", required=True, nargs="+",
        help="Population names to sample (e.g. the gnn.panel list).",
    )
    parser.add_argument(
        "--sequence-length", required=True, type=float,
        help="Length of the simulated chromosome, in bp.",
    )
    parser.add_argument(
        "--recombination-rate", required=True, type=float,
        help="Uniform recombination rate (per bp per generation).",
    )
    parser.add_argument(
        "--seed", type=int, default=None,
        help="Random seed.",
    )
    parser.add_argument(
        "--output", required=True,
        help="Path to write the simulated tree sequence (.tsz).",
    )

    return parser.parse_args()


def main():
    args = parse_args()

    graph = load_demes_graph(args.demes_model)
    demography = demography_from_graph(graph)

    sample_map = pd.read_csv(args.sample_map, sep=r"\s+")
    sample_sizes = sample_sizes_from_sample_map(sample_map, populations=args.populations)

    ts = simulate_ancestry(
        demography,
        sample_sizes,
        sequence_length=args.sequence_length,
        recombination_rate=args.recombination_rate,
        seed=args.seed,
    )

    tszip.compress(ts, args.output)
    print(
        f"Wrote {args.output}: num_samples={ts.num_samples}, "
        f"num_trees={ts.num_trees}, sample_sizes={sample_sizes}"
    )


if __name__ == "__main__":
    main()
