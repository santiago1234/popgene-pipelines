"""
The goal is to divide the human genome into 100 chunks that are non-overlapping and of equal size.
we overlap this chunks with two things:

- The genome mask so we get the callable regions
- The non coding intervals

Then we will compute the mutation rates and jSFSs in each of these cunks
"""

rule make_genome_windows:
    """
    The human autosome genome length is 2875001522,
    split in windows of 1MB
    """
    input:
        "data/human.hg38.genome"
    output:
        "data/chunks/genome-in-1MB-non-overlaping-windows.bed"
    shell:
        """
        bedtools makewindows -g {input} -w 1000000 >{output}
        """

rule make_genome_chunks:
    """
    Split the genome into chunks
    """
    input:
        "data/chunks/genome-in-1MB-non-overlaping-windows.bed"
    output:
        expand("data/chunks/chunk_{i}.bed", i=CHUNKS)
    params:
        output_dir="data/chunks",
        n_chunks=N_CHUNKS
    shell:
        """
        python scripts/make_chunks.py {params.n_chunks} {input} {params.output_dir}
        """

rule chunks_mask:
    input:
        "data/chunks/chunk_{i}.bed",
        MASK
    output:
        f'{SCRATCH}/chunks/chunk_masked_{{i}}.bed'
    resources:
        mem_mb=8000
    shell:
        """
        bedtools intersect -a {input[0]} -b {input[1]} >{output}
        """

rule chunk_noncoding:
    """
    These are the regions of the genome where we will run the inference
    """
    input:
        f'{SCRATCH}/chunks/chunk_masked_{{i}}.bed',
        'data/regions/noncoding_regions.bed'
    output:
        'data/chunks/chunk_masked_noncoding_{i}.bed'
    shell:
        """
        bedtools intersect -a {input[0]} -b {input[1]} >{output}
        """

