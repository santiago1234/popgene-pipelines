#!/usr/bin/env python3
"""
CLI: write a small manifest table mapping rate_idx -> the actual
migration rate value, so downstream results can be joined back to a
readable rate instead of just the wildcard index.

Example
-------
    python scripts/generate_rate_manifest.py \\
        --min-rate 0 --max-rate 0.003 --n-points 3 \\
        --output results/models/rate_manifest.tsv
"""

import argparse

import pandas as pd

from simutils.migration_scenarios import migration_rates_grid


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)

    parser.add_argument("--min-rate", required=True, type=float)
    parser.add_argument("--max-rate", required=True, type=float)
    parser.add_argument("--n-points", required=True, type=int)
    parser.add_argument("--output", required=True)

    return parser.parse_args()


def main():
    args = parse_args()

    rates = migration_rates_grid(args.min_rate, args.max_rate, args.n_points)

    manifest = pd.DataFrame(
        {
            "rate_idx": range(len(rates)),
            "rate": rates,
        }
    )

    manifest.to_csv(args.output, sep="\t", index=False)
    print(f"Wrote {args.output}:\n{manifest}")


if __name__ == "__main__":
    main()
