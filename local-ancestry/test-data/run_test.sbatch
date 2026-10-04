#!/bin/bash
#SBATCH --job-name=lai-test
#SBATCH --account=def-sgravel_cpu
#SBATCH --cpus-per-task=10
#SBATCH --mem=32G
#SBATCH --time=2:00:00
#SBATCH --output=/home/smedina/scratch/local-ancestry-test/slurm-%j.out
# End-to-end test of the pipeline on simulated chr22 (run from local-ancestry/):
#   sbatch test-data/run_test.sbatch
set -euo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate local-ancestry
[[ -f test-data/data/simulated_chr22.vcf.gz ]] || python test-data/simulate_test_data.py --outdir test-data/data
snakemake --configfile config/test.yaml --cores "$SLURM_CPUS_PER_TASK" --rerun-incomplete
