# Demographic Inference Using LD-Statistics

**Author:** Santiago G. Medina-Muñoz  
📧 *santiago.medina@cinvestav.mx*

---

## Overview

This repository implements a pipeline for demographic inference based on
linkage disequilibrium (LD) statistics using the
[`moments.LD`](https://github.com/MomentsLD/moments) package.  Using moment
equations for the two-locus haplotype distribution, `moments.LD` allows
computation of a large family of LD statistics under demographic models with
arbitrary mutation and recombination rates, and with flexible histories
involving any number of populations.

If you use `moments.LD` in your research, please cite:

- [Ragsdale & Gravel
2019](https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1008204):
*Models of archaic admixture and recent history from two-locus statistics.*
**PLoS Genet.** 15(6): e1008204.  
- [Ragsdale & Gravel
2020](https://academic.oup.com/mbe/article/37/3/923/5614437): *Unbiased
estimation of linkage disequilibrium from unphased data.* **Mol. Biol. Evol.**
37(3): 923–932.

---

## Environment Setup

```bash
# create environment
mamba env create -f env.yaml
conda activate moments-ld

# install moments.LD from source
git clone https://github.com/MomentsLD/moments.git
cd moments/
pip install -r requirements.txt
python -m pip install -e .
```

---

## Pipeline Overview

### 1. Computing LD Statistics

**Files:**
- [Snakefile](Snakefile)
- [Config](configfiles/config-data.yaml)

This stage computes two-locus LD statistics from VCF data.

1. **VCF filtering**
   - Retain only samples listed in [`example-data/popfile.txt`](example-data/popfile.txt).  
   - Exclude variants outside the accessibility mask.  
   - Keep only biallelic SNPs.  

2. **Genome chunking**
   - The genome is divided into ~100 chunks (~32 Mb each) covering the autosomes.  
   - Each chunk is defined by a BED file, e.g. [`data/chunks_bed/chunk_20.bed`](data/chunks_bed/chunk_20.bed).  

3. **LD computation**
   - Compute LD statistics independently for each genomic chunk.  
   - Results are later aggregated across chunks.

```bash
snakemake  \
    --executor slurm  --default-resources slurm_partition=heavy \
    --keep-going \
    --configfile=/mnt/home_users/smedina/treesdemography/inference-moments-ld/models/251003-SouthAmericanBranch/guajira/config-data.yaml \
    -j80 all
---

### 2. Model Optimization

**Files:**
- [Snakefile](fine_tune/Snakefile)
- [Config](configfiles/config-optimization.yaml)

This stage searches for the set of demographic parameters that best fit the observed LD statistics.

Because the optimization surface can be highly multimodal, it is often necessary to launch **multiple independent optimizations** with different random seeds or perturbations.  
- Complex models (≈10–15 parameters) may require hundreds of runs.  
- Simpler models often converge with only a few replicates.

The best-fit model parameters are selected based on maximum log-likelihood (or minimum loss).

---

### 3. Confidence Intervals

**Files:**
- [Snakefile](confidence_intervals/Snakefile)
- [Config](configfiles/config-ci.yaml)

Once a well-fitting model is obtained, confidence intervals for parameter estimates are computed using **bootstrap resampling**.  
This step quantifies uncertainty in inferred parameters and provides 95 % confidence intervals for reporting.

---

## Notes

- Input data: high-quality phased genomes VCFs.  
- Outputs include fitted demographic parameters, likelihood scores, and bootstrap distributions.

---

## Citation

If you use this pipeline or adapt its structure, please cite the `moments.LD` papers above and acknowledge:

> Medina-Muñoz, S. G. (*in prep*, 2025). *Reconstructing Mesoamerican migrations with high coverage genomes from Mexico*

