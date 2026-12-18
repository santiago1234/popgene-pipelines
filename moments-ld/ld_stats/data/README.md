# Genome chunks for the LD statistics

The LD statistics are computed in each chunk (a window of the genome). The chunks are also the blocks of the bootstrap.
moments.LD counts only the SNP pairs in the same chunk.

## Files

- `human-autosomes.genome`: the lengths of the autosomes (GRCh38), from the
  [bedtools2 repository](https://github.com/arq5x/bedtools2/blob/master/genomes/human.hg38.genome), with no header.
- `chunks_<size>/chunks.csv`: one row for each window: `chunk`, `chrom`, `start`, `end`,
  `accessible_mb` (bases in the genome mask), `cM` (genetic length, SHAPEIT4 b38 map), `keep`.
- `chunks_<size>/beds/chunk_N.bed`: one BED for each window.
- The workflow uses the chunks with `keep = True` (config key `chunk_set`).

## Chunk sets

| Set | Windows | Kept | Rule to keep a window | Use |
|---|---|---|---|---|
| `chunks_3mb` | 969 | 909 | manual list (2025): windows with no data removed by hand | all the LD statistics before 2026-12; r up to 1e-3 |
| `chunks_5mb` | 587 | 538 | accessible ≥ 1 Mb and genetic length ≥ 1 cM | r up to 1e-2 (2026-12-18) |

## Make the chunks

```bash
python scripts/make_chunks.py \
    --genome data/human-autosomes.genome \
    --mask /data/data_vault/smedina/data/common-resources/1000_genomes_mask/20160622.allChr.mask.bed \
    --gmap /data/data_vault/smedina/data/common-resources/genetic_maps/shapeit4/{chrom}.b38.gmap \
    --window-mb 5 \
    --min-accessible-mb 1 \
    --min-cm 1 \
    --out-dir data/chunks_5mb
```

The windows are the same as `bedtools makewindows -g human-autosomes.genome -w <size>`
(checked for 3 Mb: the BEDs are identical to the old `chunks_bed/`).
For `chunks_3mb`, `accessible_mb` and `cM` come from the same script, and `keep` is the manual list of 2025.

## Why these rules (2026-12-18)

- **Accessible sequence.** The VCF filter keeps only the SNPs in the genome mask (1000 Genomes strict mask). A window outside the mask has no data.
  The 60 windows of 3 Mb that were removed by hand have 0–0.28 Mb in the mask. The 909 kept windows have a median of 2.5 Mb.
  Thus, the manual list was a mask rule. The rule "accessible ≥ 1 Mb" replaces it.
- **Genetic length.** The long bins (r up to 1e-2, approximately 1 cM) need SNP pairs at approximately 1 cM. A window with little recombination has few such pairs.
  Aaron Ragsdale (2026-12-18): "I would do fewer blocks and extend them a bit. You may run into cases where smaller blocks don't have enough recombination to get data in the larger bins".
  With 3 Mb, 17% of the windows have less than 2 cM. With 5 Mb, 6%.
- **Number of blocks.** The bootstrap estimates a covariance matrix for each bin. Its size is the number of statistics:
  210 for 5 populations (approximately 700 for 7 populations). The number of blocks must be much larger than this number.
  Larger windows give fewer blocks (10 Mb: approximately 280 blocks, too few for 210 statistics). 5 Mb gives 538 blocks.
  Use `moments.LD.Util.moment_names(n_pops)` to count the statistics before you choose a chunk set.

| Window | Windows | Median cM | 5th percentile cM | < 1 cM | < 2 cM |
|---|---|---|---|---|---|
| 3 Mb | 912 | 3.4 | 1.1 | 4.4% | 17.4% |
| 5 Mb | 552 | 5.8 | 1.7 | 2.4% | 6.2% |
| 6 Mb | 458 | 7.0 | 2.1 | 1.7% | 4.8% |
| 8 Mb | 345 | 9.2 | 4.1 | 1.2% | 3.2% |
| 10 Mb | 279 | 11.4 | 3.8 | 0.7% | 2.2% |

(Windows with map data, before the mask rule.)
