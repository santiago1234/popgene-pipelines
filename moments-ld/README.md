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

## ⚠️ Recombination bins set the time scale: deep or recent history

**The recombination bins decide which period of history the LD statistics can see.** Choose them for the question, before you compute the data.

LD between two loci at recombination distance r decays at the rate r + 1/(2N) per generation (Ragsdale & Gravel 2019, Eq. 2).
Thus, as a rule of thumb, the LD at distance r gives information on approximately the last 1/(2r) to 1/r generations:

| r (bin) | Distance (approximately) | Generations | Years (29 years per generation) |
|---|---|---|---|
| 1e-5 | 1 kb | 50,000–100,000 | 1.5–2.9 Ma |
| 1e-4 | 10 kb | 5,000–10,000 | 145–290 ka |
| 1e-3 | 100 kb | 500–1,000 | 15–29 ka |
| 1e-2 | 1 Mb (approximately 1 cM) | 50–100 | 1.5–2.9 ka |

- **Short distances (small r) see deep history. Long distances (large r) see recent history.**
- **The largest bin sets the most recent period with time information.** With the default bins (r = 1e-6 to 1e-3), the data see mostly 15–30 ka and older.
  For events of the last ~15 ka (recent splits, migrations, bottlenecks), the data give the *quantity* of drift, but little information on *when* it occurred.
  Then the split times and the population sizes can make a ridge (an old split with a large Ne fits as well as a young split with a small Ne).
- **The default stops at 1e-3 for no biological or statistical reason.** It comes from the aims of the moments.LD examples (deep history) and from the parsing time
  (Aaron Ragsdale, 2026-12-18). For recent history, add bins up to r = 1e-2. The statistics are noisier, but they have signal.
- **Large r has costs:** more SNP pairs (longer parsing), more admixture LD (mainly in `Dz`), and more pairs lost at the edges of the chunks.
  See "Recombination bins and other details" below.
- Set the bins in the config (`r_bins`). The pickle stores them, and the inference reads them from the pickle.

The values are approximate. For small r, the drift term 1/(2N) dominates the decay, and the period depends on the population sizes.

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

| Folder | What it does |
|---|---|
| [`ld_stats/`](ld_stats) | LD statistics from the VCF: `bootstrapped_ld_stats.pkl` (and one pickle for each chunk) |
| [`inference/`](inference) | several optimizations for each model, the best fit, and its plots |
| [`fine_tune/`](fine_tune), [`likelihood_profile/`](likelihood_profile), [`confidence_intervals/`](confidence_intervals), [`modelcheck/`](modelcheck) | the other steps (see each folder) |
| [`scripts/`](scripts) | shared scripts: `inference.py` (one optimization), `vizualize_model.py`, `find_best_inference.py` |

Before 2026-12-18 (commit `236a4bd`), the LD statistics and the inference were one Snakefile at the top of `moments-ld/`.
Old configs still work: give `--snakefile ld_stats/Snakefile` for the data (the default `chunk_set` is the old `3mb`).

### 1. Computing LD Statistics

**Files:**
- [Snakefile](ld_stats/Snakefile)
- [Config](ld_stats/config/example.yaml)

This stage computes two-locus LD statistics from VCF data.

1. **VCF filtering**
   - Retain only samples listed in [`example-data/popfile.txt`](example-data/popfile.txt).  
   - Exclude variants outside the accessibility mask.  
   - Keep only biallelic SNPs.  

2. **Genome chunking**
   - The genome is divided into windows (chunk sets `3mb` and `5mb`). A window is kept if it has data (genome mask) and enough recombination.
   - See [`ld_stats/data/README.md`](ld_stats/data/README.md): the chunk sets, how to make them, and why.  

3. **LD computation**
   - Compute LD statistics independently for each genomic chunk.  
   - Results are later aggregated across chunks.

```bash
snakemake \
    --snakefile ld_stats/Snakefile \
    --configfile ld_stats/config/example.yaml \
    --executor slurm --default-resources slurm_partition=heavy \
    --keep-going \
    -j80
```

Then fit the models (config: [`inference/config/example.yaml`](inference/config/example.yaml), key `ld_stats` = the pickle):

```bash
snakemake --snakefile inference/Snakefile --configfile inference/config/example.yaml
```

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

## Recombination bins and other details (read before a new run)

Written on 2026-12-18, after the change of the bins (project `revision-nature-mxbgenomes`, experiment `261218-ld_long_bins`).

**Workflows**
- `ld_stats/Snakefile` computes only the LD statistics (`ld-stats/bootstrapped_ld_stats.pkl`).
- `inference/Snakefile` fits the models to a pickle (config keys `ld_stats`, `models`, `nruns`).

**Recombination bins**
- Set the bins in one place only: the config key `r_bins` (bin edges, raw r, not cM). Without the key, the bins are `np.logspace(-6, -3, 15)` (14 bins, r = 1e-6 to 1e-3).
- The pickle stores the bins (`bins` key). `inference.py`, `vizualize_model.py`, `confidence_intervals/scripts/bootstrap_inference.py`, and `fine_tune/scripts/confidence_intervals.py` read the edges from the pickle.
  Before 2026-12-18, the 5 scripts had the bins written in the code. If one script changed and another did not, the model used bins that were not the bins of the data, with no error.
- Write `1.0e-06` in the YAML, not `1e-06`: YAML 1.1 reads `1e-06` as text.
- The time scale of each bin, and why the default stops at 1e-3: see the section "Recombination bins set the time scale" at the top.
- To check new code against old LD statistics, keep the old edges, add the new edges after them, and use the same chunks (`3mb`). Then the old bins must give the same sums.
- More bins make each evaluation of the model slower (moments computes the model at each edge).

**Chunks** (details: [`ld_stats/data/README.md`](ld_stats/data/README.md))
- moments counts only the pairs of SNPs in the same chunk. A small chunk loses many pairs at long distances, and a chunk with little recombination has few pairs in the long bins.
- The chunks are also the blocks of the bootstrap. The number of blocks must be much larger than the number of statistics in a bin (210 for 5 populations).
- For r up to 1e-2, use `chunk_set: 5mb` (538 blocks of 5 Mb; Aaron Ragsdale: "fewer blocks and extend them a bit").
  With chunks other than `3mb`, the data of the old bins also change: the log-likelihoods cannot be compared with the old fits.
- With long bins, nearby blocks are more correlated. The variance can be a little too small.
- `chroms` and `chunk_ids` (optional config keys) select a subset for a pilot. The first chunk of the list runs alone: it makes the h5 file.

**Admixture LD**
- The LD from a recent admixture (for example, the European admixture approximately 400 years ago) decays slowly with r. In the long bins, it is a large part of the signal, mainly in `Dz`.
  An error in the model of the admixture, or an ancestry that is not in the model, shows mostly in the long bins.

**Resources (calibrate with the benchmarks, `{scratch}/logs/*.benchmark.tsv`)**
- r up to 1e-3 (2025): 30-95 minutes and 7 GB for each chunk. Approximately 1 minute counts the pairs; the rest computes the statistics.
- Config keys: `ld_mem_mb`, `ld_runtime` (minutes), `first_chunk_mem_mb`.

**Not fixed yet**
- `scripts/inference.py` uses `normalization=0` (the first population of the pickle) and `maxiter=5000`, written in the code.

## Notes

- Input data: high-quality phased genomes VCFs.  
- Outputs include fitted demographic parameters, likelihood scores, and bootstrap distributions.

---

## Citation

If you use this pipeline or adapt its structure, please cite the `moments.LD` papers above and acknowledge:

> Medina-Muñoz, S. G. (*in prep*, 2025). *Reconstructing Mesoamerican migrations with high coverage genomes from Mexico*

