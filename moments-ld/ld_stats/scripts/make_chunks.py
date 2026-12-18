"""Make the genome chunks for the LD statistics.

The chunks are non-overlapping windows on the autosomes. Each chunk is also one
block of the bootstrap. A chunk is kept if it has enough accessible sequence
(genome mask) and enough recombination (genetic map), so that it has SNP pairs
in the long recombination bins.

Writes chunks.csv (one row for each window) and beds/chunk_N.bed (one BED for each window).
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def make_windows(genome: Path, window_bp: int) -> pd.DataFrame:
    """
    Split the chromosomes into windows, in the order of the genome file (as bedtools makewindows).

    Parameters: genome file (chromosome, length; no header), window size in bp.
    Returns: columns chunk (1, 2, ...), chrom, start, end.
    """
    sizes = pd.read_csv(genome, sep="\t", header=None, names=["chrom", "length"])
    rows = []
    for chrom, length in zip(sizes["chrom"], sizes["length"]):
        for start in range(0, length, window_bp):
            rows.append((chrom, start, min(start + window_bp, length)))
    windows = pd.DataFrame(rows, columns=["chrom", "start", "end"])
    windows.insert(0, "chunk", np.arange(1, len(windows) + 1))
    return windows


def accessible_bp(windows: pd.DataFrame, mask: Path) -> np.ndarray:
    """
    Count the bases of each window in the genome mask.

    Parameters: windows, BED of the accessible regions (chrom, start, end).
    Returns: accessible bp for each window.
    """
    regions = pd.read_csv(mask, sep="\t", header=None, usecols=[0, 1, 2], names=["chrom", "start", "end"])
    counts = np.zeros(len(windows), dtype=np.int64)
    for chrom, group in regions.groupby("chrom"):
        in_chrom = np.flatnonzero(windows["chrom"].to_numpy() == chrom)
        starts, ends = group["start"].to_numpy(), group["end"].to_numpy()
        for i in in_chrom:
            w_start, w_end = windows.at[i, "start"], windows.at[i, "end"]
            counts[i] = (np.clip(ends, w_start, w_end) - np.clip(starts, w_start, w_end)).sum()
    return counts


def genetic_length(windows: pd.DataFrame, gmap_pattern: str) -> np.ndarray:
    """
    Compute the genetic length of each window from the genetic map (linear interpolation).

    Parameters: windows, path of the maps with {chrom} (columns pos, chr, cM, with header).
    Returns: length in cM for each window. Outside the map, the length is 0.
    """
    lengths = np.zeros(len(windows))
    for chrom in windows["chrom"].unique():
        gmap = pd.read_csv(gmap_pattern.format(chrom=chrom), sep=r"\s+")
        rows = windows["chrom"] == chrom
        start_cm = np.interp(windows.loc[rows, "start"], gmap["pos"], gmap["cM"])
        end_cm = np.interp(windows.loc[rows, "end"], gmap["pos"], gmap["cM"])
        lengths[rows.to_numpy()] = end_cm - start_cm
    return lengths


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--genome", type=Path, required=True, help="Chromosome lengths (chrom, length), no header")
    parser.add_argument("--mask", type=Path, required=True, help="BED of the accessible regions (the mask of the VCF filter)")
    parser.add_argument("--gmap", required=True, help="Genetic maps, with {chrom} (e.g. .../{chrom}.b38.gmap)")
    parser.add_argument("--window-mb", type=float, required=True, help="Window size (Mb)")
    parser.add_argument("--min-accessible-mb", type=float, required=True, help="Keep a window with at least this accessible sequence (Mb)")
    parser.add_argument("--min-cm", type=float, required=True, help="Keep a window with at least this genetic length (cM)")
    parser.add_argument("--out-dir", type=Path, required=True, help="Output folder: chunks.csv and beds/")
    args = parser.parse_args()

    for path in (args.genome, args.mask):
        if not path.exists():
            raise FileNotFoundError(path)

    windows = make_windows(args.genome, int(args.window_mb * 1_000_000))
    windows["accessible_mb"] = accessible_bp(windows, args.mask) / 1e6
    windows["cM"] = genetic_length(windows, args.gmap)
    windows["keep"] = (windows["accessible_mb"] >= args.min_accessible_mb) & (windows["cM"] >= args.min_cm)

    bed_dir = args.out_dir / "beds"
    bed_dir.mkdir(parents=True, exist_ok=True)
    for row in windows.itertuples():
        (bed_dir / f"chunk_{row.chunk}.bed").write_text(f"{row.chrom}\t{row.start}\t{row.end}\n")
    windows.round({"accessible_mb": 3, "cM": 3}).to_csv(args.out_dir / "chunks.csv", index=False)

    kept = windows[windows["keep"]]
    print(f"{len(windows)} windows of {args.window_mb} Mb; kept {len(kept)}")
    print(f"kept: accessible {kept['accessible_mb'].median():.2f} Mb (median), cM 5th percentile {kept['cM'].quantile(0.05):.2f}")


if __name__ == "__main__":
    main()
