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
    shell:
        """
        bcftools view -R {input.mask} -S {input.samples} \
            -c1 -m2 -M2 -v snps {input.vcf} -Oz -o {output[0]}

        bcftools index {output[0]} --tbi
        """


rule concat_vcf:
    """
    Concatenate all chromosomes
    """
    input:
        vcfs = expand(f"{SCRATCH}/" + "vcfs/preprocc_chr{chrn}.vcf.gz", chrn=CHROMS),
        inindexess = expand(f"{SCRATCH}/" + "vcfs/preprocc_chr{chrn}.vcf.gz.tbi", chrn=CHROMS)
        vcfs = expand(f"{SCRATCH}/" + "vcfs/preprocc_chr{chrn}.vcf.gz", chrn=CHROMS)
    output:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz"
    shell:
        """
        bcftools concat {input.vcfs} -Oz -o {output}
        """
    
