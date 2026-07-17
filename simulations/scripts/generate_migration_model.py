#!/usr/bin/env python3
"""
CLI: write a copy of a demes model with one migration edge's rate
overwritten to a given value. Thin wrapper around
simutils.migration_scenarios -- runnable standalone or from Snakemake.

Example
-------
    python scripts/generate_migration_model.py \\
        --demes-model data/Best_Hosler.yaml \\
        --source Loja --dest NahuaWest \\
        --start-time 1200 --end-time 500 \\
        --rate 0.0015 \\
        --output results/models/rate_1.yaml
"""

import argparse

import demes

from simutils.migration_scenarios import find_migration, set_migration_rate


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument(
        "--demes-model", required=True,
        help="Path to the base demes yaml (e.g. Best_Hosler.yaml).",
    )
    parser.add_argument(
        "--source", required=True,
        help="Source deme of the target migration edge.",
    )
    parser.add_argument(
        "--dest", required=True,
        help="Destination deme of the target migration edge.",
    )
    parser.add_argument(
        "--start-time", required=True, type=float,
        help="Start time of the target migration edge (must match exactly).",
    )
    parser.add_argument(
        "--end-time", required=True, type=float,
        help="End time of the target migration edge (must match exactly).",
    )
    parser.add_argument(
        "--rate", required=True, type=float,
        help="New migration rate to set for the target edge.",
    )
    parser.add_argument(
        "--output", required=True,
        help="Path to write the modified demes yaml.",
    )

    return parser.parse_args()


def main():
    args = parse_args()

    graph = demes.load(args.demes_model)

    # fails loudly if the target edge doesn't match anything in the model
    find_migration(graph, args.source, args.dest, args.start_time, args.end_time)

    scenario_graph = set_migration_rate(
        graph, args.source, args.dest, args.start_time, args.end_time, args.rate,
    )

    demes.dump(scenario_graph, args.output)
    print(f"Wrote {args.output} with {args.source}->{args.dest} rate={args.rate}")


if __name__ == "__main__":
    main()
