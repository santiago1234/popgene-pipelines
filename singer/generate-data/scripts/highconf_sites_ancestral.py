"""
Polarize VCF with ancestral genome.

How the ancestral genome is encoded?
    The convention for the sequence is:
    ACTG : high-confidence call, ancestral state supproted by the other two sequences
    actg : low-confidence call, ancestral state supported by one sequence only
    N    : failure, the ancestral state is not supported by any other sequence
    -    : the extant species contains an insertion at this postion
    .    : no coverage in the alignment

I assume that the ancestral genome was obtained from:  https://ftp.ensembl.org/pub/current_fasta/ancestral_alleles/homo_sapiens_ancestor_GRCh38.tar.gz
"""
import sys

from Bio import SeqIO
from cyvcf2 import VCF, Writer


def load_data(vcf_file: str, agenome_file: str, chromosome: str) -> tuple:
    """
    Load the data:
    Args:
        vcf_file: path to vcf file
        agenome_file: path to fasta file
        chromosome: str, chromosome name
    Returns:
        Tuple containing ancestral genome and VCF object
    """
    ancestral_genome = SeqIO.read(agenome_file, "fasta")
    chr_ancestral = ancestral_genome.id.split(":")[2]
    assert chromosome.replace("chr", "") == chr_ancestral
    ancestral_genome.id = chromosome

    vcf = VCF(vcf_file)

    return ancestral_genome, vcf


def filter_vcf_to_polarize(vcf, ancestral_genome, out_vcf):
    """
    This functions keeps only the variant sites that satisfies the following conditions:
        1. The variant position in the ancestral genome is a high-confidence call (coded as ACTG)
        2. Either the REF or ALT allele is the ancestral allele

    The functions print some stats and writes the new VCF file.
    """

    w = Writer(out_vcf, vcf)

    n = 0
    n_high_confidence = 0
    n_low_confidence = 0
    n_failure = 0
    n_polarized = 0
    n_nopolarized = 0
    n_high_confidence_neither_ancestral = 0

    for variant in vcf:
        n += 1
        ancestral_allele = ancestral_genome[variant.POS - 1]

        assert len(variant.ALT) == 1, "Only biallelic sites supported"

        if ancestral_allele in "ACTG":
            n_high_confidence += 1
            # now check if vcf is correctly polarized
            if variant.REF == ancestral_allele:
                n_polarized += 1
                w.write_record(variant)
            elif variant.ALT[0] == ancestral_allele:
                n_nopolarized += 1
                w.write_record(variant)
            else:
                n_high_confidence_neither_ancestral += 1

        elif ancestral_allele in ["actg"]:
            n_low_confidence += 1
        else:
            n_failure += 1

    stats = f"""
    Total variants: {n}
    High confidence: {n_high_confidence}
    Low confidence: {n_low_confidence}
    Failure: {n_failure}
    Polarized: {n_polarized}
    No polarized (ALT is ancestral): {n_nopolarized}
    High confidence neither ancestral: {n_high_confidence_neither_ancestral}
    OK bases (% correclty polarized): {n_polarized / n_high_confidence * 100:.2f}
    """
    print(stats)

    w.close()
    vcf.close()
    pass


def main(vcf_file: str, agenome_file: str, chromosome: str, out_vcf: str):
    ancestral_genome, vcf = load_data(vcf_file, agenome_file, chromosome)
    filter_vcf_to_polarize(vcf, ancestral_genome, out_vcf)
    pass


if __name__ == "__main__":
    if len(sys.argv) != 5:
        print("Usage: python highconf_sites_ancestral.py <vcf_file> <ancestral_genome> <chromosome> <out_vcf>")
        sys.exit(1)

    vcf_file = sys.argv[1]
    agenome_file = sys.argv[2]
    chromosome = sys.argv[3]
    out_vcf = sys.argv[4]
    main(vcf_file, agenome_file, chromosome, out_vcf)
    pass
