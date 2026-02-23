#!/usr/bin/env python3
"""
modelcheck-sfs

Compute the (branch) site-frequency spectrum (SFS) for a named population from one
or more tszip tree sequences by concatenating them first.

Example
-------
modelcheck-sfs chr10.0.tsz chr10.1.tsz chr10.2.tsz -p Mixe -o results/sfs_Mixe.csv

# (wildcards work too)
modelcheck-sfs data/chr10.*.tsz -p Mixe -o results/sfs_Mixe.csv
"""
from pathlib import Path
import argparse

from modelcheck import modelcheck


def main(ts_files, population, out_csv):
    """
    Concatenate tree sequences and compute SFS df for `population`, then write to CSV.
    """
    trees = modelcheck.load_and_concatenate_ts(ts_files)
    df = modelcheck.sfs_df(trees, population)

    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_csv, index=False)
    return df


def build_parser():
    p = argparse.ArgumentParser(
        prog="modelcheck-sfs",
        description=(
            "Concatenate tszip (.tsz) tree sequences and compute the branch SFS "
            "for a named population."
        ),
    )
    p.add_argument(
        "ts_files",
        nargs="+",
        help="Input .tsz files in genomic order (e.g. chr1.tsz chr2.tsz ...).",
    )
    p.add_argument(
        "-p",
        "--population",
        required=True,
        help="Population name (e.g., Mixe).",
    )
    p.add_argument(
        "-o",
        "--out",
        required=True,
        help="Output CSV path.",
    )
    return p


def cli(argv=None):
    args = build_parser().parse_args(argv)
    df = main(args.ts_files, args.population, args.out)
    print(f"Wrote {len(df):,} rows to {args.out}")


if __name__ == "__main__":
    cli()
