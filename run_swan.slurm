#!/bin/bash
#SBATCH --job-name=ewsr1_splicing
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --time=24:00:00
#SBATCH --output=ewsr1_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
# Activate your existing environment with pandas/numpy/scipy/matplotlib/requests first.
# Inputs are independently acquired before submission. Supply exact verified GTF if needed.
python analyze.py --inputs inputs/bulk --out "results_primary_${SLURM_JOB_ID:-local}"
# Explicit sensitivity run with provisional comparisons. Interpret cautiously.
# python analyze.py --inputs inputs/bulk --out "results_sensitivity_${SLURM_JOB_ID:-local}" --include-provisional
