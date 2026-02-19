#!/usr/bin/env python3
from pathlib import Path
import argparse

import tszip
from modelcheck import modelcheck


def load_and_concatenate_ts(ts_files):
    """Load multiple tszip tree sequences and concatenate them in order."""
    if not ts_files:
        raise ValueError("ts_files is empty.")

    trees = tszip.load(str(ts_files[0]))
    for ts_file in ts_files[1:]:
        trees = trees.concatenate(tszip.load(str(ts_file)))
    return trees


def main(ts_files, population, out_csv, pop2=None):
    """
    Compute coalescence-rate df for `population` (single-pop) and write to CSV.
    If pop2 is provided, compute cross coalescence rates between population and pop2.
    """
    trees = load_and_concatenate_ts(ts_files)

    if pop2 is None:
        results = modelcheck.coal_rate_df(trees, population)
    else:
        results = modelcheck.cross_coal_rates_wide_df(trees, population, pop2)

    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    results.to_csv(out_csv, index=False)
    return results


def build_parser():
    p = argparse.ArgumentParser(
        prog="modelcheck-coal-rates",
        description=(
            "Concatenate tszip (.tsz) tree sequences and compute coalescence-rate stats. "
            "By default computes within-population rates; if --pop2 is provided, computes "
            "AA/AB/BB and RCCR."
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
        "--pop2",
        default=None,
        help="Second population name. If provided, compute cross coalescence rates.",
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
    df = main(args.ts_files, args.population, args.out, pop2=args.pop2)
    print(f"Wrote {len(df):,} rows to {args.out}")


if __name__ == "__main__":
    cli()

