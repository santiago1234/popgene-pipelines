#!/bin/bash
#SBATCH --job-name=snakemake_ld
#SBATCH --partition=light
#SBATCH --cpus-per-task=30
#SBATCH --mem=310G
#SBATCH --time=48-00:00:00
#SBATCH --output=snakemake_ld_%j.log

snakemake \
  --executor local \
  --cores 30 \
  --keep-going \
  --configfile=/mnt/home_users/smedina/treesdemography/inference-moments-ld/models/260309-PacificConnectionFinal/nw-ticuna/config-data.yaml \
  all
