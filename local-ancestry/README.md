# 🧬 Local Ancestry Pipeline with Gnomix

This is a [Snakemake](https://snakemake.readthedocs.io/) pipeline for running local ancestry inference using [Gnomix](https://github.com/AI-sandbox/gnomix). It automates data preprocessing, inference, and visualization of local ancestry karyograms.

---

## 🚀 Getting Started

### 1. **Activate Conda Environment**

Create (once) and activate the `local-ancestry` Conda environment (Python 3.13, Snakemake, bcftools and the Gnomix dependencies):

```bash
conda env create -f envs/local-ancestry.yaml
conda activate local-ancestry
```

[Check these notes](bin/README.md), as I have to change some parameters in the gnomix bin code,

### 2. **Configure Parameters**

Edit the pipeline parameters in the configuration file:

```yaml
config/config.yaml
```

This file defines input paths, model parameters, reference panels, and runtime options.

### 3. **Test on simulated data**

`test-data/simulate_test_data.py` simulates a toy chr22 under the
[`m2-Mexico-admixture.yml`](https://github.com/santiago1234/mxb-genomes/blob/main/models/m2-Mexico-admixture.yml)
model: 30 individuals each of IBS, CHB, YRI and MXB (reference panel) plus 30 MXL (query).
It also writes the true local ancestry tracts of every MXL haplotype (`truth_local_ancestry.tsv`).
To simulate (if needed) and run the whole pipeline on it as a Slurm job:

```bash
sbatch test-data/run_test.sbatch   # uses config/test.yaml + config/gnomix_test.yaml
```

Outputs go to `~/scratch/local-ancestry-test/`.

---

## 🗂 Output

The pipeline writes results to the following directories:

- `results/`: main output files (e.g., ancestry calls)
- `scratch/`: intermediate and temporary files

---

## 📊 Local Ancestry Visualization

To generate karyogram plots for local ancestry predictions:

```bash
Rscript scripts/plot-karyogram.R <haplotype0.bed> <haplotype1.bed>
```

**Example:**

```bash
Rscript scripts/plot-karyogram.R 4YUC_AT06_S4_0.bed 4YUC_AT06_S4_1.bed
```

The script produces a visual summary of local ancestry along chromosomes.

---

## ⚠️ Notes & Troubleshooting

### Performance warning for large chromosomes (chr1–2)

On large chromosomes, Gnomix may raise the following warning and crash due to memory or multiprocessing issues:

```
PerformanceWarning: DataFrame is highly fragmented...
struct.error: 'i' format requires -2147483648 <= number <= 2147483647
```

**Solution:** Increase the number of processing cores. For example:

```yaml
cores: 30
```

Using more than 10 cores typically prevents the crash.

---

### Config file location requirement

When using a **pretrained model** and processing **query samples in batches**, ensure that the config file remains in the default path:

```text
config/config.yaml
```

Otherwise, Gnomix will fail to load the pretrained model. If you're batching query data, keep all runs consistent with the same config file structure.

