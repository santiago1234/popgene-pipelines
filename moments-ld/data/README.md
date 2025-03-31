# Data file for boostraped data

* __human-autosomes.genome |__* Human genome GRCh38 automose size. Obtained from here: https://github.com/arq5x/bedtools2/blob/master/genomes/human.hg38.genome

Then remove the header line of this file.

```bash
# make 100 windows
bedtools makewindows -g human-autosomes.genome -w 32750015 >genome_windows.bed
mkdir -p chunks_bed
awk '{ print > "chunks_bed/chunk_" NR ".bed" }' genome_windows.bed
```
