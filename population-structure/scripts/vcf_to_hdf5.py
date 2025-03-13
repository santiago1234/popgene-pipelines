"""
Format conversion from VCF to HDF5.
We use HDF5 format to store the genotype data and compute the qc stats.
"""
import sys

import argparse
import allel
import h5py


def vcf_to_hdf5(vcf_file: str, out_h5: str):
    """
    Convert a VCF file to HDF5 format.

    Args:
        vcf_file: path to the VCF file.
        out_h5: path to the output HDF5 file.
    """
    allel.vcf_to_hdf5(
        vcf_file,
        out_h5,
        fields=["samples", "variants/*", "calldata/GT"],
        overwrite=True,
        log=sys.stdout,
    )


def main():
    parser = argparse.ArgumentParser(description="Convert VCF file to HDF5 format.")
    parser.add_argument("vcf_file", help="Path to the input VCF file")
    parser.add_argument("out_h5", help="Path to the output HDF5 file")

    args = parser.parse_args()

    vcf_to_hdf5(args.vcf_file, args.out_h5)


if __name__ == "__main__":
    main()

