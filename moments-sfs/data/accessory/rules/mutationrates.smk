"""
compute the mutation rates of non-coding regions of the human genome
see here: https://github.com/santiago1234/mxb-genomes/tree/main/demographic/data/211128-compute-mL
i use some files and scripts from there
"""

rule get_seq:
    input:
        regions = 'data/chunks/chunk_masked_noncoding_{i}.bed',
        genome = GENOME_FASTA
    output:
        f'{SCRATCH}/sequence/chunk_{{i}}.fasta'
    shell:
        '''
        bedtools getfasta -fi {input.genome} -bed {input.regions} >{output}
        '''


rule count_mers:
    input:
        f'{SCRATCH}/sequence/chunk_{{i}}.fasta'
    output:
        f'{SCRATCH}/mL/kmercount/chunk_{{i}}.csv'
    threads: 4
    shell:
        '''
        python scripts/mL_Count3mersInSeqs.py \
            {input} {output} {threads}
        '''

rule mutation_rate:
    input:
        f'{SCRATCH}/mL/kmercount/chunk_{{i}}.csv',
        'data/mutation_rate_methylation_bins.txt'
    output:
        'data/mLs/chunk_{i}.txt'
    shell:
        '''
        python scripts/mL_MutationRate.py {input[1]} {input[0]} >{output}
        '''

rule ml_genome:
    input:
        expand('data/mLs/chunk_{i}.txt', i=CHUNKS)
    output:
        'data/mL-whole-genome.txt'
    shell:
        '''
        cat {input} | awk '{{sum += $2}} END {{print "mL:", sum}}' >{output}
        '''

