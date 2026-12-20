"""Count the variants of the filtered VCF in each genome chunk."""

import argparse
import subprocess
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd


def read_positions(vcf: Path) -> pd.DataFrame:
    """
    Read the chromosome and position of each variant with bcftools.

    Parameters: path to the VCF.
    Returns: table with columns chrom, pos.
    """
    out = subprocess.run(
        ["bcftools", "query", "-f", "%CHROM\t%POS\n", str(vcf)],
        check=True,
        capture_output=True,
        text=True,
    ).stdout
    return pd.read_csv(StringIO(out), sep="\t", names=["chrom", "pos"])


def count_variants(chunks: pd.DataFrame, positions: pd.DataFrame) -> pd.DataFrame:
    """
    Count the variants in each chunk (BED coordinates: start < pos <= end).

    Parameters: chunks with columns chunk, chrom, start, end; positions with chrom, pos.
    Returns: the chunks with a column nvar.
    """
    chunks = chunks.copy()
    chunks["nvar"] = 0
    for chrom, pos in positions.groupby("chrom")["pos"]:
        pos = np.sort(pos.to_numpy())
        on_chrom = chunks["chrom"] == chrom
        lo = np.searchsorted(pos, chunks.loc[on_chrom, "start"], side="right")
        hi = np.searchsorted(pos, chunks.loc[on_chrom, "end"], side="right")
        chunks.loc[on_chrom, "nvar"] = hi - lo
    return chunks


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", type=Path, required=True, help="Filtered VCF of all the chromosomes")
    parser.add_argument("--chunks", type=Path, required=True, help="chunks.csv (chunk, chrom, start, end)")
    parser.add_argument("--out", type=Path, required=True, help="Output CSV (chunk, chrom, start, end, nvar)")
    args = parser.parse_args()

    chunks = pd.read_csv(args.chunks)[["chunk", "chrom", "start", "end"]]
    counts = count_variants(chunks, read_positions(args.vcf))
    counts.to_csv(args.out, index=False)


if __name__ == "__main__":
    main()
