import sys
import numpy as np
import pandas as pd
import moments
import allel
import pickle
import logging

logging.basicConfig(level=logging.INFO)

def load_data(vcf_path, poplabs_path):
    """
    Load the VCF file and population labels.

    Args:
        vcf_path (str): Path to the VCF file (uncompressed or compressed).
        poplabs_path (str): Path to a space-separated file with 'sample' and 'pop' columns.

    Returns:
        tuple: vcf data (dict) and population labels (DataFrame)
    """
    vcf = allel.read_vcf(vcf_path, alt_number=1)  # Only biallelic SNPs
    poplabs = pd.read_csv(poplabs_path, sep=r"\s+")

    if "sample" not in poplabs.columns or "pop" not in poplabs.columns:
        raise ValueError(
            "The population labels file must contain 'sample' and 'pop' columns."
        )

    missing_samples = [s for s in poplabs["sample"] if s not in vcf["samples"]]
    if missing_samples:
        raise ValueError(f"Sample(s) {missing_samples} not found in the VCF file.")

    return vcf, poplabs.rename(columns={'pop': 'Population', 'sample': 'Samplename'})


def count_alleles(vcf, poplabs):
    """
    Counts alleles for each population in the VCF file.

    Args:
        vcf (dict): The VCF data loaded by allel.
        poplabs (DataFrame): Population labels loaded from the CSV.

    Returns:
        dict: Mapping of populations to allele counts array.
    """
    ga = allel.GenotypeArray(vcf["calldata/GT"])
    subpops = poplabs.groupby("Population").Samplename.apply(list).to_dict()
    samples = list(vcf["samples"])

    def indexes_in_vcf(sample_list):
        return [samples.index(s) for s in sample_list]

    subpops = {pop: indexes_in_vcf(subpops[pop]) for pop in subpops.keys()}
    return ga.count_alleles_subpops(subpops, max_allele=1)


def locate_variant_in_sfs(allele_counts, pops_to_index, var_index):
    """
    Determine the location of the variant in the SFS based on derived allele counts.

    Args:
        allele_counts (dict): Allele counts per population.
        pops_to_index (dict): Mapping of population indices.
        var_index (int): Index of the variant.

    Returns:
        tuple: Location of the variant in the SFS.
    """
    var_index = int(var_index)
    n_pops = len(pops_to_index)
    pops_in_index_order = [pops_to_index[d] for d in range(n_pops)]
    return tuple(allele_counts[p][var_index][1] for p in pops_in_index_order)


def initialize_jsfs(poplabs):
    """
    Initialize the joint SFS array.

    Args:
        poplabs (DataFrame): Population labels loaded from CSV.

    Returns:
        tuple: Initialized SFS, index_to_pops, pops_to_index mappings.
    """
    haploid_size = poplabs.groupby("Population").Population.count().to_dict()
    ndim = len(haploid_size)

    def axis_length(hapsize):
        return hapsize * 2 + 1

    pops_to_index = {pop: idx for idx, pop in enumerate(haploid_size.keys())}
    index_to_pops = {idx: pop for idx, pop in enumerate(haploid_size.keys())}
    dimensions = [axis_length(haploid_size[index_to_pops[x]]) for x in range(ndim)]
    sfs = np.zeros(dimensions, dtype=np.int32)

    return sfs, index_to_pops, pops_to_index


def populate_sfs_with_variants(sfs, allele_counts, index_to_pops):
    """
    Populate the SFS with variants.

    Args:
        sfs (ndarray): The SFS array.
        allele_counts (dict): Allele counts per population.
        index_to_pops (dict): Index to population mapping.

    Returns:
        ndarray: Updated SFS array.
    """
    n_vars = allele_counts[index_to_pops[0]].shape[0]
    for k in range(n_vars):
        var_loc = locate_variant_in_sfs(allele_counts, index_to_pops, k)
        sfs[var_loc] += 1
    return sfs


# => => => MAIN CODE <= <= <=

if __name__ == "__main__":
    vcf_path, poplabs_path, out_spectrum = sys.argv[1:]

    logging.info("Loading data...")
    vcf, poplabs = load_data(vcf_path, poplabs_path)

    logging.info("Computing joint SFS...")
    allele_counts = count_alleles(vcf, poplabs)
    sfs, index_to_pops, pops_to_index = initialize_jsfs(poplabs)
    sfs = populate_sfs_with_variants(sfs, allele_counts, index_to_pops)

    pop_ids = [index_to_pops[i] for i in range(len(index_to_pops))]

    logging.info("Saving spectrum...")
    spectrum = moments.Spectrum(sfs, pop_ids=pop_ids, data_folded=False)

    with open(out_spectrum, "wb") as spec_file:
        pickle.dump(spectrum, spec_file)

    logging.info("Done.")
