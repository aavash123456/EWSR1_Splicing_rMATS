#!/bin/bash
# Download GRCh38 + GENCODE and build one STAR index used by every sample.
#SBATCH --job-name=ewsr1_ref
#SBATCH --account=ghosallab
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=logs/ref_%j.log
set -euo pipefail
cd "${SLURM_SUBMIT_DIR:-$PWD}"
source jobs/config.sh
mkdir -p "$REF" logs
module load $MODULES_STAR

B=https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_${GENCODE_RELEASE}
cd "$REF"
[ -s "$(basename "$GTF")" ]      || { curl -fL -O "$B/$(basename "$GTF").gz" && gunzip -f "$(basename "$GTF").gz"; }
[ -s "$(basename "$GENOME_FA")" ]|| { curl -fL -O "$B/$(basename "$GENOME_FA").gz" && gunzip -f "$(basename "$GENOME_FA").gz"; }
sha256sum "$(basename "$GTF")" "$(basename "$GENOME_FA")" > reference_checksums.sha256
echo "GENCODE release $GENCODE_RELEASE, GRCh38 primary assembly, retrieved $(date -Is)" > reference_version.txt

cd "$PROJECT"
STAR --runMode genomeGenerate --runThreadN "${SLURM_CPUS_PER_TASK:-16}" \
     --genomeDir "$STAR_INDEX" --genomeFastaFiles "$GENOME_FA" \
     --sjdbGTFfile "$GTF" --sjdbOverhang "$SJDB_OVERHANG" \
     --outFileNamePrefix "$REF/star_build_"
echo "REFERENCE OK"
