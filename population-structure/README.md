# Population structure pipeline

Implements:

- PCA
- ADMIXTURE
- UMAP

> Need to **project** samples onto ADMIXTURE clusters learned from a reference
> panel, instead of a single pooled unsupervised run? See
> [`admixture-projection/`](admixture-projection/) instead.

**TODO:**

- Run for all chromosomes

### Runs


- `Fri Oct 25 2024`: `snakemake --configfile configfiles/config-qced.yaml  -c22 ../../experiments/24-10-07-QC-Freeze2/make_pca_plot/results/pca.csv`
