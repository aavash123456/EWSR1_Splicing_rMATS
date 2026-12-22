#!/bin/bash
# Array job: STAR two-pass-style alignment with one shared index and one GTF.
# Submit with: sbatch --array=1-$(( $(wc -l < samples.tsv) - 1 )) jobs/04_align.slurm
#SBATCH --job-name=ewsr1_star
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=12
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=logs/star_%A_%a.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source jobs/config.sh
mkdir -p "$BAM" logs
module load $MODULES_STAR

RUN=$(awk -v i="$((SLURM_ARRAY_TASK_ID+1))" 'NR==i{print $1}' samples.tsv)
[ -n "$RUN" ] || { echo "no run for array index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
test -s "$FASTQ/${RUN}_1.fastq.gz" || { echo "missing trimmed fastq for $RUN" >&2; exit 1; }

# --alignSJoverhangMin / --alignEndsType kept at defaults recommended for rMATS input.
STAR --runThreadN "${SLURM_CPUS_PER_TASK:-12}" \
     --genomeDir "$STAR_INDEX" \
     --readFilesIn "$FASTQ/${RUN}_1.fastq.gz" "$FASTQ/${RUN}_2.fastq.gz" \
     --readFilesCommand zcat \
     --outFileNamePrefix "$BAM/${RUN}." \
     --outSAMtype BAM SortedByCoordinate \
     --outSAMattributes All \
     --outFilterType BySJout \
     --alignSJDBoverhangMin 1 \
     --outSAMstrandField intronMotif \
     --quantMode GeneCounts \
     --twopassMode Basic
echo "ALIGN OK $RUN"
