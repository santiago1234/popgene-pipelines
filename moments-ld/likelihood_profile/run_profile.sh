#!/bin/bash
#SBATCH --job-name=likelihood_profile
#SBATCH --partition=light
#SBATCH --cpus-per-task=25
#SBATCH --mem=200G
#SBATCH --time=2-00:00:00
#SBATCH --output=snakemake_profile_%j.log

snakemake \
  --executor local \
  --cores $SLURM_CPUS_PER_TASK \
  --keep-going \
  --rerun-incomplete \
  --configfile= /mnt/home_users/smedina/treesdemography/inference-moments-ld/models/260309-PacificConnectionFinal/nw-loja/config-profile-Hosler.yaml \
  all
