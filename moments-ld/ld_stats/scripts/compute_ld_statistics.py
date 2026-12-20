import moments.LD
import numpy as np
import glob
import pandas as pd
import os
import argparse
import pickle

def get_chrom(bed_file):
    """Extract chromosome name from the first line of a BED file."""
    with open(bed_file, "r") as f:
        first_line = f.readline().strip()
    chrom, *_ = first_line.split('\t')
    return chrom

def find_rec_map(chrom, rec_map_files):
    """Find the recombination map file that matches a chromosome."""
    for path in rec_map_files:
        if path.endswith(f"{chrom}.txt"):
            return path
    raise FileNotFoundError(f"No recombination map found for {chrom}")

def get_pops(pop_file):
    """Extract unique population labels from pop file."""
    pop_data = pd.read_csv(pop_file, sep=' ')
    return pop_data['pop'].unique().tolist()

def get_ld_stats(vcf_file, bed_file, rec_map_file, pop_file, r_bins=None):
    """Compute LD statistics using moments.LD.Parsing."""
    chrom = get_chrom(bed_file)
    pops = get_pops(pop_file)
    if r_bins is None:
        r_bins = np.logspace(-6, -3, 15)

    return moments.LD.Parsing.compute_ld_statistics(
        vcf_file=vcf_file,
        bed_file=bed_file,
        # moments >= 1.7 refuses the 'chr' prefix; it removes it from the VCF and BED names itself
        chromosome=chrom.removeprefix("chr"),
        rec_map_file=rec_map_file,
        map_name='cM',
        pop_file=pop_file,
        pops=pops,
        r_bins=r_bins,
        report=True
    )

def main():
    parser = argparse.ArgumentParser(description="Compute LD statistics and save the result to a file.")
    parser.add_argument('--vcf_file', required=True, help='Path to the input VCF file.')
    parser.add_argument('--bed_file', required=True, help='Path to the BED file.')
    parser.add_argument('--pop_file', required=True, help='Path to the population file.')
    parser.add_argument('--rec_maps_dir', required=True, help='Directory with recombination map files.')
    parser.add_argument('--output', required=True, help='Path to save the output LD statistics as a pickle object.')
    parser.add_argument('--r_bins', type=float, nargs='+', default=None,
                        help='Recombination bin edges (raw r, not cM). Default: np.logspace(-6, -3, 15). '
                             'The pickle stores the bins; the inference scripts read them from it.')

    args = parser.parse_args()

    chrom = get_chrom(args.bed_file)
    rec_map_files = glob.glob(os.path.join(args.rec_maps_dir, "*.txt"))
    rec_map_file = find_rec_map(chrom, rec_map_files)

    ld_stats = get_ld_stats(
        vcf_file=args.vcf_file,
        bed_file=args.bed_file,
        rec_map_file=rec_map_file,
        pop_file=args.pop_file,
        r_bins=None if args.r_bins is None else np.array(args.r_bins)
    )

    with open(args.output, 'wb') as f:
        pickle.dump(ld_stats, f)

    print(f"LD statistics saved to: {args.output}")

if __name__ == "__main__":
    main()

