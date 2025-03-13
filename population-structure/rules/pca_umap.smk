"""
PCA and UMAP
"""

rule to_h5:
    input:
        f"{SCRATCH}/vcfs/preprocc.vcf.gz"
    output:
        f"{SCRATCH}/vcfs/preprocc.h5"
    shell:
        """
        python scripts/vcf_to_hdf5.py {input} {output}
        """

rule pca:
    input:
        f"{SCRATCH}/vcfs/preprocc.h5"
    output:
        f"{RESDIR}/pca.csv"
    shell:
        """
        python scripts/pca.py {input} {output}
        """


# TODO: implement UMAP

