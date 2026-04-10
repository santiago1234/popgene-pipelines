CHROMS = list(range(1, 23))

rule make_sample_list:
    input:
        POPFILE
    output:
        f'{SCRATCH}/samples.txt'
    log:
        'logs/make_sample_list/make_sample_list.log'
    shell:
        '''
        tail -n +2 {input} |\
            cut -f1 -d' ' >{output} 2>{log}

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
    log:
        'logs/analysis_vcf/analysis_vcf_chr{chrn}.log'
    shell:
        '''
        TMP=/data/scratch/$SLURM_JOB_ID
        mkdir -p $TMP

        bcftools view -c1 -m2 -M2 -v snps \
            -S {input.samples} {input.vcf} \
            -Oz -o $TMP/out.vcf.gz 2>{log}

        mv $TMP/out.vcf.gz {output}
        '''


rule remove_CpGs:
    input:
        vcf = f'{SCRATCH}/vcfs/preprocessing/analysis_chr{{chrn}}.vcf.gz',
        ref_genome = GENOME_FASTA
    output:
        vcf = f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG_chr{{chrn}}.vcf.gz',
        index = f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG_chr{{chrn}}.vcf.gz.tbi'
    log:
        'logs/remove_CpGs/remove_CpGs_chr{chrn}.log'
    shell:
        '''
        TMP=/data/scratch/$SLURM_JOB_ID
        mkdir -p $TMP

        python scripts/removeCpGsites.py {input.vcf} {input.ref_genome} \
            $TMP/out.vcf.gz {log} 2>>{log}

        bcftools index $TMP/out.vcf.gz --tbi 2>>{log}

        mv $TMP/out.vcf.gz {output.vcf}
        mv $TMP/out.vcf.gz.tbi {output.index}
        '''


rule merge_vcfs:
    input:
        vcfs = expand(f'{SCRATCH}' + '/vcfs/preprocessing/analysis_nonCpG_chr{chrn}.vcf.gz', chrn=CHROMS)
    output:
        f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG-all.vcf.gz',
        f'{SCRATCH}/vcfs/preprocessing/analysis_nonCpG-all.vcf.gz.tbi',
    log:
        'logs/merge_vcfs/merge_vcfs.log'
    shell:
        '''
        TMP=/data/scratch/$SLURM_JOB_ID
        mkdir -p $TMP

        bcftools concat {input} -Oz -o $TMP/out.vcf.gz 2>{log}
        bcftools index $TMP/out.vcf.gz --tbi 2>>{log}

        mv $TMP/out.vcf.gz {output[0]}
        mv $TMP/out.vcf.gz.tbi {output[1]}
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
    log:
        'logs/vcf_by_chunk/vcf_by_chunk_{i}.log'
    resources:
        mem_mb = 10000
    shell:
        '''
        TMP=/data/scratch/$SLURM_JOB_ID
        mkdir -p $TMP

        bcftools view -R {input.chunk} {input.vcf} \
            -Oz -o $TMP/out.vcf.gz 2>{log}

        mv $TMP/out.vcf.gz {output}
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
    log:
        'logs/sfs_chunk/sfs_chunk_{i}.log'
    resources:
        mem_mb = 10000
    shell:
        '''
        TMP=/data/scratch/$SLURM_JOB_ID
        mkdir -p $TMP

        python scripts/jointSFS.py {input.vcf} {input.popfile} $TMP/out.pkl &>{log}

        mv $TMP/out.pkl {output}
        '''


rule sfs_genome:
    """
    Get the SFS for all the chunks into one, like the genome SFS
    """
    input:
        expand(f'{SCRATCH}/' + 'sfs/chunk_{i}.pkl', i=CHUNKS)
    output:
        f'{SCRATCH}/sfs_whole_genome.pkl'
    log:
        'logs/sfs_genome/sfs_genome.log'
    resources:
        mem_mb = 100000
    shell:
        '''
        python scripts/combine_sfs.py {output} {input} &>{log}
        '''
