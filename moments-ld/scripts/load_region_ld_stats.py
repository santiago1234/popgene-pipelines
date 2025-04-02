#!/usr/bin/env python3
import os
import glob
import pickle
import re
import argparse
import moments.LD

def load_region_stats(pkl_files):
    region_stats = {}
    for file_path in pkl_files:
        match = re.search(r"ld_stats_chunk_(\d+)\.pkl", os.path.basename(file_path))
        if match:
            idx = int(match.group(1))
            with open(file_path, "rb") as f:
                region_stats[idx] = pickle.load(f)
    return region_stats

def main():
    parser = argparse.ArgumentParser(description="Aggregate LD stats chunks and compute bootstrap data.")
    parser.add_argument(
        "-i", "--input_dir",
        required=True,
        help="Directory containing ld_stats_chunk_*.pkl files"
    )
    parser.add_argument(
        "-o", "--output_file",
        required=True,
        help="Path to save the bootstrapped LD statistics as a pickle file"
    )

    args = parser.parse_args()

    # Collect matching files
    pkl_files = sorted(glob.glob(os.path.join(args.input_dir, "ld_stats_chunk_*.pkl")))

    print(f"Found {len(pkl_files)} chunk files.")

    # Load data
    region_stats = load_region_stats(pkl_files)
    print(f"Loaded {len(region_stats)} regions into region_stats.")

    # Bootstrap LD statistics
    mv = moments.LD.Parsing.bootstrap_data(region_stats)
    print("Computed bootstrap statistics.")

    # Save output
    with open(args.output_file, "wb") as out:
        pickle.dump(mv, out)
    print(f"Saved bootstrap LD stats to: {args.output_file}")

if __name__ == "__main__":
    main()

