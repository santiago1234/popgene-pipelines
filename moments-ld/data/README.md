# Bootstrapped Data Preparation

This directory contains files and scripts used to generate bootstrapped genomic
windows for LD statistics.

## Input: Human Autosomes Genome File

- **`human-autosomes.genome`**  This file contains the sizes of human autosomes
(GRCh38), and was obtained from the [bedtools2 GitHub
repository](https://github.com/arq5x/bedtools2/blob/master/genomes/human.hg38.genome).

> ⚠️ **Important:** Make sure to remove the header line from this file before
proceeding.

---

## Generate 3 Mb Genomic Windows

Use `bedtools` to split the genome into non-overlapping 3 Mb windows:

```bash # Generate 3 Mb windows bedtools makewindows -g human-autosomes.genome
-w 3000000 > genome_windows.bed

# Split each window into its own BED file mkdir -p chunks_bed awk '{ print >"chunks_bed/chunk_" NR ".bed" }' genome_windows.bed
```

---

## Why 3 Mb Windows?

When using four or more populations, the number of LD statistics increases
significantly. To compute the variance-covariance matrix, we need a
large number of datapoints (i.e., genomic windows) more than the number of statistics.  

You can estimate the number of statistics expected for a given number of
populations using `moments.LD`:

```python
import moments.LD
a, b = moments.LD.Util.moment_names(7)
print(len(a + b))
# Outputs ~700 
```

With ~700 statistics, 3 Mb windows across the genome provide a good balance
between resolution and sufficient variant counts per region.

---

## Filtering Low-Density Windows

In the example with Mayan samples, we removed ~70 genomic windows that had
fewer than 500 variants (non-variant or low-density regions). These were
excluded from the inference..
