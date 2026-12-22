#!/bin/bash
# One rMATS 4.3 run per cell model: KD (b1) versus control (b2).
# Submit with: sbatch --array=1-6 jobs/05_rmats.slurm   (6 cell models in samples.tsv)
#SBATCH --job-name=ewsr1_rmats
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=24:00:00
#SBATCH --output=logs/rmats_%A_%a.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source jobs/config.sh
mkdir -p "$RMATS" logs
module load $MODULES_RMATS

MODEL=$(awk -F'\t' 'NR>1{print $3}' samples.tsv | awk '!s[$0]++' | sed -n "${SLURM_ARRAY_TASK_ID}p")
[ -n "$MODEL" ] || { echo "no cell model for array index $SLURM_ARRAY_TASK_ID" >&2; exit 1; }
OUT=$RMATS/$MODEL; mkdir -p "$OUT"

# b1 = knockdown, b2 = control. analyze.py assumes IncLevel1 is the KD condition;
# reversing these silently flips the sign of every delta PSI.
for cond in kd control; do
  awk -F'\t' -v m="$MODEL" -v c="$cond" 'NR>1 && $3==m && $5==c{printf "%s%s", sep, $1; sep=","}' samples.tsv \
    | tr ',' '\n' | sed "s|^|$BAM/|; s|\$|.Aligned.sortedByCoord.out.bam|" | paste -sd, - > "$OUT/${cond}.txt"
  test -s "$OUT/${cond}.txt" || { echo "empty BAM list for $MODEL $cond" >&2; exit 1; }
done
echo "b1 (kd):      $(cat "$OUT/kd.txt")"
echo "b2 (control): $(cat "$OUT/control.txt")"

rmats.py --b1 "$OUT/kd.txt" --b2 "$OUT/control.txt" \
         --gtf "$GTF" -t paired --readLength "$TRIM_LEN" \
         --nthread "${SLURM_CPUS_PER_TASK:-8}" \
         --od "$OUT" --tmp "$OUT/tmp" --novelSS 0
echo "RMATS OK $MODEL"
