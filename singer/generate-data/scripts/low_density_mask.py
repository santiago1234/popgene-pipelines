import shlex  # Import shlex for safely splitting command arguments
import subprocess
import sys
from io import StringIO

import pandas as pd


def get_vcf_positions(input_vcf):
    """
    Returns a pandas.DataFrame with the start position of each variant in the VCF.
    Args:
        input_vcf: str
    """
    # Safely construct the command without shell=True
    cmd = f'bcftools query -f "%CHROM\t%POS\n" {input_vcf}'
    args = shlex.split(cmd)
    process = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    stdout, stderr = process.communicate()

    if process.returncode != 0:
        raise Exception(f"Error running bcftools query: {stderr.decode('utf-8')}")

    stdout = StringIO(stdout.decode("utf-8"))
    positions = pd.read_csv(
        stdout, sep="\t", header=None, names=["chromosome", "start"]
    )
    return positions


# make windows from min to max positions with a step of 1Mb


def make_windows(positions, step=1_000_000):
    min_pos = positions["start"].min()
    windows = []
    for i in range(min_pos, positions["start"].max(), step):
        windows.append((i, i + step))
    return windows


def density_in_window(window, positions):
    """
    Returns the density of variants in a given window.
    Args:
        window: tuple
    """
    start, end = window
    num_variants = positions[
        (positions["start"] >= start) & (positions["start"] < end)
    ].shape[0]
    return num_variants


def low_density_mask(vcf_file, out_bed_mask, variant_threshold=1000):
    """
    Get the low density regions from a VCF file and save them in a bed file.
    a mask file
    """
    positions = get_vcf_positions(vcf_file)
    windows = make_windows(positions)
    lowdense_windows = list()

    for window in windows:
        if density_in_window(window, positions) < variant_threshold:
            lowdense_windows.append(window)

    assert positions["chromosome"].nunique() == 1
    chromosome = positions["chromosome"].iloc[0]

    with open(out_bed_mask, "w") as f:
        for window in lowdense_windows:
            f.write(f"{chromosome}\t{window[0]}\t{window[1]}\n")

    return None


#def exclude_low_density_regions(input_vcf, output_vcf):
#    """
#    Excludes low-density regions from a VCF file.
#    Args:
#        input_vcf: str
#        output_vcf: str
#    """
#    pass_regions_bed = pass_regions(input_vcf)
#    cmd = f"bcftools view -R {pass_regions_bed} {input_vcf} -Oz -o {output_vcf}"
#    args = shlex.split(cmd)
#    process = subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
#    stdout, stderr = process.communicate()
#
#    if process.returncode != 0:
#        raise Exception(f"Error running bcftools: {stderr.decode('utf-8')}")
#
#    pass

if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python script.py <input_vcf> <low_density_mask_bed>")
        sys.exit(1)

    input_vcf = sys.argv[1]
    low_density_bed = sys.argv[2]
    low_density_mask(input_vcf, low_density_bed)
