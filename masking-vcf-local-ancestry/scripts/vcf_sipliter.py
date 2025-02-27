"""
This script splits a VCF file into multiple smaller VCF files, each containing an equal number of variants. 
The VCF file is split based on the variant positions. This could be useful for dividing a large VCF file 
into manageable chunks for parallel processing.

Usage:
    python your_script.py --vcf_file=<path_to_vcf_file> --out_file_prefix=<output_file_prefix> --n_split=<number_of_splits>

Parameters:
    vcf_file: Path to the VCF file to be split.
    out_file_prefix: The prefix for the output VCF files. The files will be named as <out_file_prefix>_1.vcf.gz, <out_file_prefix>_2.vcf.gz, etc.
    n_split: The number of equal-sized files to split the VCF file into.

Returns:
    None. This script writes the split VCF files to disk.

Example:
    python your_script.py --vcf_file=query.chr22.vcf.gz --out_file_prefix=vcf_split --n_split=20

This will split the VCF file 'query.chr22.vcf.gz' into 20 smaller VCF files, each containing roughly the same number of variants.
"""
import click

import numpy as np
import allel
from cyvcf2 import VCF, Writer


def vcf_positions(vcf_file):
    """Get the positions in vcf file"""

    callset = allel.read_vcf(vcf_file, fields=['variants/CHROM', 'variants/POS'])
    chrom = set(callset['variants/CHROM'])

    assert len(chrom) == 1, "There should be one and only one chromosome in the vcf file"

    return np.sort(callset['variants/POS']), chrom.pop()



def split_positions(positions, n_split, chrom):
    """Split positions into N regions"""

    pos_splits = np.array_split(positions, n_split)

    return [f'{chrom}:{ps[0]}-{ps[-1]}' for ps in pos_splits]


def write_to_vcf_files(vcf, regions, out_file_prefix):
    """Write each region to a separate VCF file"""

    for i, region in enumerate(regions):
        print(f'Writing {region} to file...')
        out_vcf = f'{out_file_prefix}_{i+1}.vcf.gz'
        w = Writer(out_vcf, vcf)

        for variant in vcf(region):
            w.write_record(variant)

        w.close()


@click.command()
@click.option('--vcf_file', required=True, type=click.Path(exists=True), help='Path to the VCF file.')
@click.option('--out_file_prefix', required=True, help='Prefix for the output VCF files.')
@click.option('--n_split', required=True, type=int, help='Number of splits.')
def main(vcf_file, out_file_prefix, n_split):
    positions, chrom = vcf_positions(vcf_file)
    regions = split_positions(positions, n_split, chrom)
    vcf = VCF(vcf_file)
    write_to_vcf_files(vcf, regions, out_file_prefix)

if __name__ == '__main__':
    main()

