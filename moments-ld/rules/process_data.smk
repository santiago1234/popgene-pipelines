rule sample_list:
    input:
        POPFILE
    output:
        f'{SCRATCH}/samples.txt'
    shell:
        """
        sed 1d {input} | cut -f1 -d' ' >{output}
        """


rule preprocess_vcf:
    input:
        vcf = VCF,
        mask = MASK,
        samples = f'{SCRATCH}/samples.txt'
    output:
        temp(f"{SCRATCH}/vcfs/preprocc_chr{{chrn}}.vcf.gz"),
        temp(f"{SCRATCH}/vcfs/preprocc_chr{{chrn}}.vcf.gz.tbi")
    log:
        f"{SCRATCH}/logs/preprocess_chr{{chrn}}.log"
    shell:
        """
        bcftools view -R {input.mask} -S {input.samples} \
            -c1 -m2 -M2 -v snps {input.vcf} -Oz -o {output[0]} &>>{log}

        bcftools index {output[0]} --tbi &>>{log}
        """


rule concat_vcf:
    """
    Concatenate all chromosomes
    """
    input:
        vcfs = expand(f"{SCRATCH}/" + "vcfs/preprocc_chr{chrn}.vcf.gz", chrn=CHROMS),
        indexes = expand(f"{SCRATCH}/" + "vcfs/preprocc_chr{chrn}.vcf.gz.tbi", chrn=CHROMS)
    output:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz"
    shell:
        """
        bcftools concat {input.vcfs} -Oz -o {output}
        """


rule process_rec_map:
    input:
       RECMAP 
    output:
        f'{SCRATCH}/recmaps/chr{{chrn}}.txt'
    shell:
        """
        awk 'BEGIN {{OFS="\t"}} FNR == 1 {{print "pos", "cM"}} FNR > 1 {{print $1, $3}}' {input} > {output}
        """

ruleorder: compute_ld_in_first_chunk > compute_ld_stats


rule compute_ld_in_first_chunk:
    """
    I first compute the first chunk because the ld stats computation
    generates and h5 file, I think if I run this in parallel prior to having this file
    it fails
    """
    input:
        vcf = f"{SCRATCH}/vcfs/preprocc.vcf.gz",
        bed = f"{CHUNKS_BED}/chunk_{FIRST_CHUNK}.bed",
        pop_file = POPFILE,
        rec_maps = expand(f'{SCRATCH}' + '/recmaps/chr{chrn}.txt', chrn=CHROMS)
    output:
        f"{SCRATCH}/ld_stats/ld_stats_chunk_{FIRST_CHUNK}.pkl",
        f"{SCRATCH}/vcfs/preprocc.h5"
    params:
        rec_maps_dir = f'{SCRATCH}/recmaps',
        r_bins       = " ".join(repr(float(r)) for r in R_BINS),
    log:
        f"{SCRATCH}/logs/compute_ld_stats_chunk_{FIRST_CHUNK}.log"
    benchmark:
        f"{SCRATCH}/logs/compute_ld_stats_chunk_{FIRST_CHUNK}.benchmark.tsv"
    resources:
        mem_mb  = config.get('first_chunk_mem_mb', 50000),
        runtime = config.get('ld_runtime', 240),
    shell:
        """
        python {SCRIPTS}/compute_ld_statistics.py \
            --vcf_file {input.vcf} \
            --bed_file {input.bed} \
            --pop_file {input.pop_file} \
            --rec_maps_dir {params.rec_maps_dir} \
            --r_bins {params.r_bins} \
            --output {output[0]} &> {log}
        """

rule compute_ld_stats:
    input:
        vcf = f"{SCRATCH}/vcfs/preprocc.vcf.gz",
        h5 = f"{SCRATCH}/vcfs/preprocc.h5",
        bed = f"{CHUNKS_BED}/chunk_{{chunk}}.bed",
        pop_file = POPFILE,
        rec_maps = expand(f'{SCRATCH}' + '/recmaps/chr{chrn}.txt', chrn=CHROMS)
    output:
        f"{SCRATCH}/ld_stats/ld_stats_chunk_{{chunk}}.pkl"
    params:
        rec_maps_dir = f'{SCRATCH}/recmaps',
        r_bins       = " ".join(repr(float(r)) for r in R_BINS),
    log:
        f"{SCRATCH}/logs/compute_ld_stats_chunk_{{chunk}}.log"
    benchmark:
        f"{SCRATCH}/logs/compute_ld_stats_chunk_{{chunk}}.benchmark.tsv"
    resources:
        mem_mb  = config.get('ld_mem_mb', 10000),
        runtime = config.get('ld_runtime', 240),
    shell:
        """
        python {SCRIPTS}/compute_ld_statistics.py \
            --vcf_file {input.vcf} \
            --bed_file {input.bed} \
            --pop_file {input.pop_file} \
            --rec_maps_dir {params.rec_maps_dir} \
            --r_bins {params.r_bins} \
            --output {output} &> {log}
        """


rule bootstrap_ld_stats:
    input:
        ld_chunks = expand(f"{SCRATCH}/" + "ld_stats/ld_stats_chunk_{chunk}.pkl", chunk=CHUNKS)
    output:
        f"{RESULTSDIR}/ld-stats/bootstrapped_ld_stats.pkl"
    params:
        input_dir = f'{SCRATCH}/ld_stats'
    log:
        f"{SCRATCH}/logs/bootstrap_ld_stats.log"
    shell:
        """
        python {SCRIPTS}/load_region_ld_stats.py \
            --input_dir {params.input_dir} \
            --output_file {output} &> {log}
        """

