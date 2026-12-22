# Single source of truth for the uniform reprocessing pipeline.
# Every job sources this. Change a value here, not inside a job script.
PROJECT=/work/ghosallab/aavash/Hypothesis_Development_Using_AI/ewsr1_perturbatlas
REF=$PROJECT/reference
FASTQ=$PROJECT/fastq
BAM=$PROJECT/bam
RMATS=$PROJECT/rmats

# Reference. Record these in every manuscript methods section.
GENCODE_RELEASE=50
GENOME_FA=$REF/GRCh38.primary_assembly.genome.fa
GTF=$REF/gencode.v${GENCODE_RELEASE}.primary_assembly.annotation.gtf
STAR_INDEX=$REF/star_GRCh38_v${GENCODE_RELEASE}_oh99

# Technical harmonization. Both values equalize junction-detection power across
# datasets; see README.md "Uniform reprocessing". Changing either invalidates
# cross-dataset comparison of event counts.
TRIM_LEN=100          # hard-trim every read to this length (shortest library is 100)
SUBSAMPLE_PAIRS=13000000   # matched depth; floor is FUS K562 control at 13.7M pairs
SJDB_OVERHANG=99      # TRIM_LEN - 1

MODULES_STAR="star/2.7.9a"
MODULES_RMATS="rmats/4.3"
MODULES_SRA="SRAtoolkit/2.11 parallel-fastq-dump/0.6"
MODULES_FASTP="fastp/0.23"
