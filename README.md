# popgene-pipelines

Population genetics analysis pipelines used in:

> **A genomic history of pre-colonial contact in the Americas**
> Medina-Muñoz, S.G., Pope, N.S., et al.
> *(manuscript in preparation/under review; citation and DOI to be added upon publication)*

Each pipeline below is a self-contained [Snakemake](https://snakemake.readthedocs.io/) workflow
(conda environment + `config.yaml`) covering one stage of the analysis. The paper's Methods
section describes the scientific rationale behind each step; this repo documents how each step
was actually run, for reproducibility.

This repo contains **code only** -- no sequencing data or genotypes. See the paper's Data
availability statement for where the underlying data are deposited.

## Fitted demographic models

Looking for the models themselves? [`models/`](models/) holds the final demographic models
(`demes` YAML) behind the paper's demographic results -- also distributed as Supplementary Data
S3-S5. They're produced by `moments-ld/` and consumed by `simulations/` and `moments-sfs/`
(see the pipeline list below).

## Pipelines, in roughly the order they're used

**Local ancestry**
- [`local-ancestry/`](local-ancestry/) -- Local ancestry inference with [Gnomix](https://github.com/AI-sandbox/gnomix)
- [`lai-chromosome-x/`](lai-chromosome-x/) -- Chromosome X handling for local ancestry (converts genotype coding for hemizygous males)
- [`masking-vcf-local-ancestry/`](masking-vcf-local-ancestry/) -- Mask non-target-ancestry haplotypes in a VCF using Gnomix's local ancestry calls

**Population structure**
- [`population-structure/`](population-structure/) -- PCA, ADMIXTURE, UMAP
- [`admixture-visualization/`](admixture-visualization/) -- Formats ADMIXTURE Q-matrices for plotting with [pong](https://github.com/ramachandran-lab/pong)
- [`admixture_graphs/`](admixture_graphs/) -- f2-statistics from VCF genotypes via `admixtools2`

**Relatedness**
- [`ibd-detect/`](ibd-detect/) -- IBD segment detection and relatedness filtering

**ARG reconstruction and demographic inference**
- [`singer/`](singer/) -- Ancestral recombination graph (ARG) reconstruction with [SINGER](https://github.com/popgenmethods/SINGER)
- [`moments-ld/`](moments-ld/) -- Demographic inference from linkage-disequilibrium statistics with [`moments.LD`](https://github.com/MomentsLD/moments)
- [`moments-sfs/`](moments-sfs/) -- Demographic inference from the site frequency spectrum with `moments`
- [`simulations/`](simulations/) -- Migration-rate posterior predictive checks: simulate under an inferred model and compare to the empirical genealogical nearest-neighbor (GNN) statistic

**Utilities**
- [`lift-over/`](lift-over/) -- VCF coordinate liftover between genome builds
- [`profile/`](profile/) -- Shared Snakemake SLURM executor profile used by the pipelines above

## Environment

Base conda environment: [`env.yaml`](env.yaml) (bcftools, snakemake, pandas, plink, admixture,
etc.). Several pipelines layer additional tool-specific environments -- see each pipeline's own
README / `env.yaml`.

## Questions

Open an issue, or contact the corresponding authors listed in the paper.
