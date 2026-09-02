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

## Pipelines, in roughly the order they're used

**Local ancestry**
| Pipeline | What it does |
|---|---|
| [`local-ancestry/`](local-ancestry/) | Local ancestry inference with [Gnomix](https://github.com/AI-sandbox/gnomix) |
| [`lai-chromosome-x/`](lai-chromosome-x/) | Chromosome X handling for local ancestry (converts genotype coding for hemizygous males) |
| [`masking-vcf-local-ancestry/`](masking-vcf-local-ancestry/) | Mask non-target-ancestry haplotypes in a VCF using Gnomix's local ancestry calls |

**Population structure**
| Pipeline | What it does |
|---|---|
| [`population-structure/`](population-structure/) | PCA, ADMIXTURE, UMAP |
| [`admixture-visualization/`](admixture-visualization/) | Formats ADMIXTURE Q-matrices for plotting with [pong](https://github.com/ramachandran-lab/pong) |
| [`admixture_graphs/`](admixture_graphs/) | f2-statistics from VCF genotypes via `admixtools2` |

**Relatedness**
| Pipeline | What it does |
|---|---|
| [`ibd-detect/`](ibd-detect/) | IBD segment detection and relatedness filtering |

**ARG reconstruction and demographic inference**
| Pipeline | What it does |
|---|---|
| [`singer/`](singer/) | Ancestral recombination graph (ARG) reconstruction with [SINGER](https://github.com/popgenmethods/SINGER) |
| [`moments-ld/`](moments-ld/) | Demographic inference from linkage-disequilibrium statistics with [`moments.LD`](https://github.com/MomentsLD/moments) |
| [`moments-sfs/`](moments-sfs/) | Demographic inference from the site frequency spectrum with `moments` |
| [`simulations/`](simulations/) | Migration-rate posterior predictive checks: simulate under an inferred model and compare to the empirical genealogical nearest-neighbor (GNN) statistic |

**Utilities**
| Pipeline | What it does |
|---|---|
| [`lift-over/`](lift-over/) | VCF coordinate liftover between genome builds |
| [`profile/`](profile/) | Shared Snakemake SLURM executor profile used by the pipelines above |

## Fitted models

[`models/`](models/) holds the final demographic models (`demes` YAML) inferred with
`moments-ld/` and consumed by `simulations/` and `moments-sfs/` -- the exact parameter files
behind the paper's demographic results (also distributed as Supplementary Data S3-S5).

## Environment

Base conda environment: [`env.yaml`](env.yaml) (bcftools, snakemake, pandas, plink, admixture,
etc.). Several pipelines layer additional tool-specific environments -- see each pipeline's own
README / `env.yaml`.

## Questions

Open an issue, or contact the corresponding authors listed in the paper.
