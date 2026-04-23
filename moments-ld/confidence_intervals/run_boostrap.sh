#!/bin/bash
#SBATCH --job-name=snakemake_bootstrap
#SBATCH --partition=light
#SBATCH --cpus-per-task=40
#SBATCH --time=48-00:00:00
#SBATCH --output=snakemake_bootstrap_%j.log

snakemake \
  --executor local \
  --rerun-incomplete \
  --cores 40 \
  --keep-going \
  --configfile=/mnt/home_users/smedina/treesdemography/inference-moments-ld/models/260309-PacificConnectionFinal/nw-colombian/results/specificity-test/config-ci_Tarahumara.yaml \
  all
