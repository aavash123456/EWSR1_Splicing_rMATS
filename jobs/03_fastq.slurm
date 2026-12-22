#!/bin/bash
# Array job: fetch each run, hard-trim to a common length, subsample to matched depth.
# Submit with: sbatch --array=1-$(( $(wc -l < samples.tsv) - 1 )) jobs/03_fastq.slurm
#SBATCH --job-name=ewsr1_fq
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=12:00:00
#SBATCH --output=logs/fq_%A_%a.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source jobs/config.sh
mkdir -p "$FASTQ" logs
module load $MODULES_SRA $MODULES_FASTP

RUN=$(awk -v i="$((SLURM_ARRAY_TASK_ID+1))" 'NR==i{print $1}' samples.tsv)
[ -n "$RUN" ] || { echo "no run for array index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
echo "run=$RUN"

TMP=${SLURM_SUBMIT_DIR}/fastq/.tmp_$RUN; mkdir -p "$TMP"
if [ ! -s "$FASTQ/${RUN}_1.fastq.gz" ]; then
  parallel-fastq-dump --sra-id "$RUN" --threads "${SLURM_CPUS_PER_TASK:-8}" \
    --outdir "$TMP" --split-files --gzip
  # Hard-trim to TRIM_LEN and keep the first SUBSAMPLE_PAIRS pairs, so that every
  # dataset contributes the same read length and the same number of pairs. Without
  # this, deeper or longer libraries detect more junctions and the extra events
  # look like cell-type specificity.
  fastp -i "$TMP/${RUN}_1.fastq.gz" -I "$TMP/${RUN}_2.fastq.gz" \
        -o "$FASTQ/${RUN}_1.fastq.gz" -O "$FASTQ/${RUN}_2.fastq.gz" \
        --max_len1 "$TRIM_LEN" --max_len2 "$TRIM_LEN" \
        --reads_to_process "$SUBSAMPLE_PAIRS" \
        --disable_quality_filtering --disable_adapter_trimming \
        --thread "${SLURM_CPUS_PER_TASK:-8}" \
        --json "$FASTQ/${RUN}.fastp.json" --html "$FASTQ/${RUN}.fastp.html"
  rm -rf "$TMP"
fi
ls -l "$FASTQ/${RUN}"_[12].fastq.gz
echo "FASTQ OK $RUN"
