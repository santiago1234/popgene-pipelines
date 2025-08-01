# Demograhic inference using LD-statistics

Santiago G. Medina-Muñoz **santiago.medina@cinvestav.mx**

**Setting up the environment**

```bash
# make moments env
mamba env create -f env.yaml
conda activate moments-ld
git clone https://github.com/MomentsLD/moments.git
cd moments/
pip install -r requirements.txt
python -m pip install -e .
```

- Configure your analysis by editing the parameters in: [config.yaml](config.yaml)


## Computing LD statistics

1. Filter the VCF file:
    - Retain only the samples listed in the population file: [example-data/popfile.txt](example-data/popfile.txt)
    - Exclude variants outside the accessibility mask.
    - Keep only biallelic SNPs.
2. Chunk the genome:
    - The genome is divided into ~100 chunks, each approximately 32 Mb in size, covering the autosomes.
    - Each chunk is defined by a BED file (e.g., [chunk_20.bed](data/chunks_bed/chunk_20.bed).
3. Compute LD statistics per chunk:
    - LD statistics are computed separately for each genomic chunk.
