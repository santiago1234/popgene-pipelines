# Moments SFS inference snakemake pipeline


## Environment

I use the same environment as in [moments-ld](../moments-ld/env.yaml).
Then I manually installed the packages to generate the accessory data.

```bash
conda activate moments-ld
install -c bioconda -c conda-forge \
  bioconductor-genomicranges \
  r-magrittr \
  bioconductor-txdb.hsapiens.ucsc.hg38.knowngene \
  bioconductor-bsgenome.hsapiens.ucsc.hg38 \
  bioconductor-rtracklayer
```
