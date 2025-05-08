CHROMS = list(range(1, 23))

rule make_sample_list:
    input:
        POPFILE
    output:
        f'{SCRATCH}/samples.txt'
    shell:
        '''
        tail -n +2 {input} |\
            cut -f1 -d' ' >{output}

        '''


rule analysis_vcf:
    """
    NOTE:
        - Masked regions are already excluded in the input chunks (predefined)
    """
    input:
        vcf = VCF,
        samples = f'{SCRATCH}/samples.txt'
    output:
        f'{SCRATCH}/vcfs/preprocessing/analysis_chr{{chrn}}.vcf.gz'
    shell:
        '''
        bcftools view -c1 -m2 -M2 -v snps -S {input.samples} {input.vcf} -Oz -o {output}
        '''


rule remove_CpGs:
    input:
        vcf = f'{SCRATCH}/vcfs/preprocessing/analysis_chr{{chrn}}.vcf.gz',
        ref_genome = GENOME_FASTA
    output:
        vcf = f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG_chr{{chrn}}.vcf.gz',
        index = f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG_chr{{chrn}}.vcf.gz.tbi'
    log:
        'logs/GpG_stats_chr{chrn}.log'
    shell:
        '''
        python scripts/removeCpGsites.py {input.vcf} {input.ref_genome} {output.vcf} {log}

        bcftools index {output.vcf} --tbi
        '''


rule merge_vcfs:
    input:
        vcfs = expand(f'{SCRATCH}' + '/vcfs/preprocessing/analysis_nonCpG_chr{chrn}.vcf.gz', chrn=CHROMS)
    output:
        f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG-all.vcf.gz',
        f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG-all.vcf.gz.tbi',
    shell:
        '''
        bcftools concat {input} -Oz -o {output[0]}
        bcftools index {output[0]} --tbi
        '''

rule vcf_by_chunk:
    """
    Split the VCF into chunks. These chunks already contain noncoding variants 
    and have been masked to exclude undesired regions.
    """
    input:
        chunk = CHUNK,
        vcf = f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG-all.vcf.gz'
    output:
        f'{SCRATCH}/vcfs/clean/chunk_{{i}}.vcf.gz'
    shell:
        '''
        bcftools view -R {input.chunk} {input.vcf} -Oz -o {output}
        '''

rule sfs_chunk:
    """
    Get the SFS for each pair and chunk
    """
    input:
        vcf = f'{SCRATCH}/vcfs/clean/chunk_{{i}}.vcf.gz',
        popfile = POPFILE
    output:
        f'{SCRATCH}/sfs/chunk_{{i}}.pkl'
    shell:
        '''
        python scripts/jointSFS.py {input.vcf} {input.popfile} {output}
        '''


rule sfs_genome:
    """
    Get the SFS for all the chunks into one, like the genome SFS
    """
    input:
        expand(f'{SCRATCH}/' + 'sfs/chunk_{i}.pkl', i=CHUNKS)
    output:
        f'{SCRATCH}/sfs_whole_genome.pkl'
    shell:
        '''
        python scripts/combine_sfs.py {output} {input}
        '''


