rule vcf2plink:
    """"
    Put the data in plink format
    """
    input:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz"
    output:
        multiext(f'{SCRATCH}/plink/gt', ".fam", ".bed", ".bim", ".log", ".nosex")
    params:
        plink_out_file = f'{SCRATCH}/plink/gt'
    shell:
        '''
        plink --vcf {input} \
                --const-fid \
                 --keep-allele-order \
                 --vcf-half-call m \
                 --hwe 0.000001 \
                 --make-bed --out {params.plink_out_file}
        '''


rule sample_names:
    """
    This tables has the samples IDs for admixture
    ther order is the same as the Q matrix
    """
    input:
        multiext(
            f"{SCRATCH}/plink/gt",
            ".fam",
            ".bed",
            ".bim",
            ".log",
            ".nosex",
        ),
    output:
        f"{RESDIR}/sample-ids.txt",
    params:
        samples=f"{SCRATCH}/plink/gt.fam"
    shell:
        """
        cp {params.samples} {output}
        """


rule admixture:
    """
    run admixture
    ADMIXTURE has weired names for output files,
    """
    input:
        f"{SCRATCH}/plink/gt.bed",
    output:
        f"{RESDIR}/gt.{{k}}.log",
    params:
        k="{k}",
        basename="gt.{k}",
        outdir=f'{RESDIR}',
        cv_flag="--cv" if ADXCV else ""  # Dynamically set the flag based on global ADXCV
    threads: 15
    resources:
        mem_mb=50000,
    shell:
        """
        admixture -j{threads} {input[0]} {params.k} {params.cv_flag} | tee {output}

        mv {params.basename}.* {params.outdir}
        # ADMXITURE output names for  will be in files inputBasename.K.Q, inputBasename.K.P
        """
