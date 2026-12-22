#!/bin/bash
# EWSR1 knockdown splicing analysis. Inputs must already be in inputs/bulk with
# checksums recorded (see jobs/01_fetch_inputs.slurm). This job reads the archives
# chunked and never decompresses them to disk.
#SBATCH --job-name=ewsr1_splicing
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=4
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=logs/ewsr1_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p logs

PY=/home/ghosallab/aavash/.conda/envs/bioinfo/bin/python
"$PY" -c "import pandas,numpy,scipy,matplotlib" || { echo "environment missing packages" >&2; exit 1; }

ls inputs/bulk/*.csv.xz >/dev/null 2>&1 || { echo "no inputs in inputs/bulk" >&2; exit 1; }
test -s inputs/bulk/archive_checksums.sha256 || { echo "record checksums before analysis" >&2; exit 1; }

J="${SLURM_JOB_ID:-local}"

# Run A (primary): conserved signature across all non-Ewing models.
"$PY" analyze.py --inputs inputs/bulk --out "results_A_non_ewing_${J}" --groups non_ewing

# Run B (nested): CLIP-matched subset only. A subset of run A, not a replication.
"$PY" analyze.py --inputs inputs/bulk --out "results_B_clip_matched_${J}" \
  --groups non_ewing --models Perturb_7824,Perturb_10110

# Two-cohort comparison. Ewing rests on A673 alone; read the caveats in README.md
# before interpreting any selectivity call.
# "$PY" analyze.py --inputs inputs/bulk --out "results_C_both_${J}"
