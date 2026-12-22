#!/bin/bash
# Fetch the PerturbAtlas human splicing archives. Compute nodes on Swan have outbound
# internet (verified 2026-12-22, node c2005). Nothing downstream can run until this
# completes and the checksums are recorded.
#SBATCH --job-name=ewsr1_fetch
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=12:00:00
#SBATCH --output=logs/fetch_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
mkdir -p inputs/bulk logs

# The archives live in a Google Drive folder, which plain curl cannot traverse.
# Use the rclone environment already present in this account, or gdown.
#   https://drive.google.com/drive/folders/1KPKn_4zCsNRhEmBiQjuSY67vR5kautiA
# Expected: Homo_sapiens_axss.csv.xz (~1.17G), _mxe.csv.xz (~1.05G), _rise.csv.xz (~5.67G)
#
# Configure an rclone remote for the folder once, interactively, on the login node:
#   /home/ghosallab/aavash/.conda/envs/rclone_env/bin/rclone config
# then set REMOTE below and uncomment the copy.
#
# REMOTE=gdrive:PerturbAtlas
# /home/ghosallab/aavash/.conda/envs/rclone_env/bin/rclone copy -P \
#   "$REMOTE" inputs/bulk --include '*.csv.xz'

if ! ls inputs/bulk/*.csv.xz >/dev/null 2>&1; then
  echo "ERROR: no archives in inputs/bulk. Configure the rclone remote above first." >&2
  exit 1
fi

# Record provenance before anything reads these files.
sha256sum inputs/bulk/*.csv.xz | tee inputs/bulk/archive_checksums.sha256
date -Is > inputs/bulk/retrieved_at.txt
for f in inputs/bulk/*.csv.xz; do
  echo "== $f"; ls -l "$f"
  python3 -c "import lzma,sys;print(lzma.open(sys.argv[1],'rt').readline()[:400])" "$f"
done
echo "FETCH OK"
