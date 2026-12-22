# EWSR1 depletion — splicing across non-Ewing and Ewing sarcoma models

**Status (2026-12-22): planned analysis and tested software, not completed biological analysis.** The interactive PerturbAtlas results were accessible, but table export returned HTTP 500; the full study export and public cloud archive download also did not complete in the current environment. No real event-level comparisons, GO, CLIP or motifs were calculated. No fabricated data or synthetic outputs are included. The self-test generated temporary artificial data and verified the major workflow and a missing-event-class failure check.

## Scientific design

The four human non-Ewing models (HEK293T, HeLa, HepG2, K562) are transformed or malignancy-derived, not healthy controls. A673 GSE154944 is the verified wild-type-specific EWSR1 KD Ewing model. TC32 GSE103843 was designed to study the fusion; the "primary ewing sarcomas" SRP169096 identity and specificity have not been validated. They remain excluded from primary analysis; after obtaining source siRNA sequence and WT/fusion protein or junction evidence, edit the primary flags. The optional sensitivity analysis includes both but must not be called WT-specific. GSE154944 also provides separate fusion/dual KD controls: compare as a separate mechanistic benchmark after data acquisition; never pool into WT-only. A673 vs HEK293T from the same study is a valuable matched-study *descriptive* comparison, not a matched cell type experiment. Verify exact HeLa condition identities and whether two siRNA treatments should be reanalyzed separately.

## Data acquisition

1. Obtain three complete human splicing files from the official public [archive](https://drive.google.com/drive/folders/1KPKn_4zCsNRhEmBiQjuSY67vR5kautiA): `Homo_sapiens_axss.csv.xz` (A3SS/A5SS, ~1.17 GB), `Homo_sapiens_mxe.csv.xz` (MXE, ~1.05 GB), `Homo_sapiens_rise.csv.xz` (RI/SE, ~5.67 GB). Keep only one version of each; check whether a corrected archive supersedes them. Put these in `inputs/bulk/` untouched. Record source version, date, sha256 and reference build, e.g. `sha256sum inputs/bulk/* > archive_checksums.sha256`. No decompression on disk is needed. **Confirm dataset records and reference assembly/annotation from the actual files before cross-study matching.** Alternatively use the individual study links on [Download](https://perturbatlas.kratoss.site/#/download) or the downloader:
   
   ```bash
   python download_studies.py --all-candidates --out inputs/studies
   ```

   This uses the actual advertised study-level API. If it fails, use the bulk archives. If files are zipped, extract each into its respective Perturb_ID folder; avoid duplicate exports or mixing JC and JCEC tables. For standard rMATS outputs, each file must identify its event type and Perturb_ID in its name/path. The API/bulk export schema has not been validated on real downloaded files here; the script checks known header aliases and fails instead of guessing columns. If chr/strand is absent, supply the exact atlas reference GTF with `--gtf`. If using the standard rMATS files, verify that sample1 = KD and sample2 = control from job manifests. For atlas exports verify experiment accessions align with datasets.tsv and the actual source paper.

## Environment and run (SWAN)

```bash
# Use an environment containing these packages, or create one:
conda create -n ewsr1_splicing python=3.11 pandas numpy scipy matplotlib requests -y
conda activate ewsr1_splicing
python test_synthetic.py
mkdir -p inputs/bulk
# Copy the three downloaded .csv.xz files into inputs/bulk before submitting the job.
sbatch run_swan.slurm
# Or from an interactive compute allocation:
python analyze.py --inputs inputs/bulk --out results_primary
python analyze.py --inputs inputs/bulk --out results_sensitivity --include-provisional
# If coordinates lack chr/strand, supply --gtf /path/to/exact_reference.gtf.gz
```

### Run modes

`--groups` selects cohorts and `--models` restricts to named `perturb_id`s. One cohort disables the
cross-cohort comparison entirely: no `comparison/` directory is written, and nothing in that run
speaks to cohort selectivity.

```bash
# Run A (primary): conserved non-Ewing signature across all available non-Ewing models.
python analyze.py --inputs inputs/bulk --out results_A_non_ewing --groups non_ewing

# Run B (nested): CLIP-matched subset only (HeLa, K562), for a validation shortlist.
python analyze.py --inputs inputs/bulk --out results_B_clip_matched \
  --groups non_ewing --models Perturb_7824,Perturb_10110
```

Run B is a **subset of run A, not an independent replication**; report it as a confidence tier
within A. Both runs must use the same annotation, thresholds and rMATS version, or the overlap
between them is uninterpretable. Decide which run is primary before inspecting either.

With only two models, `recurrent_*` requires both to be significant with neither opposite. This is a
deliberately strict AND and is biased toward genes well covered in both; treat the short list as
conservative, not as the complete set.

24 GB memory and 24 hours are *starting* resource estimates, not benchmarked on the actual files. Initial archive sizes are large; use Lustre/work and adjust time as needed. Input parsing is chunked (100,000 rows), retaining only target comparisons. Each run must use a new output folder. Run in a compute allocation rather than on the login node.

## Analysis

- Preserve raw selected rows and manifest. Standardize Ensembl IDs, chromosome, strand, event type and all exon/flanking coordinates; do not match the rMATS numeric event ID across datasets.
- Require >=2 measured replicate PSI values per condition and valid PValue/FDR, PSI and ΔPSI. Verify ΔPSI roughly equals mean(PSI KD) minus mean(PSI control). Use within-comparison FDR <0.05 and |ΔPSI| >=0.10; positive means higher inclusion in KD (for MXE/alt splice sites interpret the rMATS inclusion form, not all exons). Counts are sensitive to expression, coverage, sequencing depth and annotation. Treat untested events as missing, never zero. Check read-level junction support later in selected events; export may not include IJC/SJC.
- Separate summaries: each group's event counts, direction, fraction of tested events, recurrent same-direction events (>=2 contrasts, none opposite at threshold), and independent-study consistency (>=2 source studies). A single A673 dataset cannot establish EwS recurrence. Median ΔPSI is a descriptive summary, not a pooled statistical estimate. Run sensitivity at `--fdr .01 --min-dpsi .2` and at .05/.05.
- Pairwise Spearman across commonly tested events, count shared universe, clustering only when pairwise correlations exist. UpSet-style intersection plot uses significant presence and is a detection pattern, not proof absent elsewhere. Gene overlap reported separately.
- Compare group medians of exact common events. Shared same/opposite direction, mixed and group-selective candidates: selectivity requires significant change in one cohort and small |ΔPSI| < half threshold in **every other-cohort model**. "Only detected" does not establish specificity. A group interaction test would require appropriately designed replication or raw reads and validated comparable perturbations; don't infer one from independent significant/non-significant lists, nor meta-analyze correlated study controls as independent.
- Enrichment optionally uses a local Ensembl-ID GO GMT and a gene list from EWSR1 CLIP target transcripts, with respective tested-gene backgrounds, Fisher one-sided and BH. For group comparison the background is common-tested genes. Because genes with more annotated exons are more likely detected, use GO results as exploratory; further match on exon count/expression for rigorous inference.
- CLIP gene-level overlap alone does not show direct exon regulation. Confirm with assembly-matched peaks overlapping the regulated exon or nearby introns (e.g. strand-aware bedtools intersect), relative binding topology and matched tested-event permutations.
- Optional SE motif screen: matched by length, GC, baseline PSI, measured model count and region length, one event per gene, strand-aware exon and neighboring intronic 100-nt sequences; paired exact k-mer enrichment with BH, plus sequences for independent motif discovery. This is exploratory, not direct binding evidence.

```bash
# Optional Ensembl-based input annotation files (obtain and validate before use):
python analyze.py --inputs inputs/bulk --out results_annotated \
  --go-gmt annotation/GO_ENSEMBL.gmt --clip-genes annotation/EWSR1_CLIP_ENSEMBL.txt
# Optional motif screen (one model allowed only for exploratory EwS A673)
conda install -c bioconda pyfaidx
python motif_se.py --events results_primary/harmonized_all_events.tsv \
  --group non_ewing --direction inclusion --min-models 2 \
  --fasta /path/to/verified_reference.fa --out motifs_non_ewing_inclusion
```

Repeat for exclusion and EwS with validated model count; if A673-only, use --min-models 1 and label single-model. The motif module was not tested end-to-end here on a reference genome; validate on actual FASTA and coordinate conventions before interpretation.

## Outputs

Each completed run contains `SUCCESS.txt`, manifest, parameters, input source list, raw selected events, harmonized event data, QC table with denominators, event counts figure, separate non-Ewing and Ewing tables and figures, comparison tables and candidate classes, ΔPSI plot, gene sets and tested backgrounds. Optional GO and CLIP output when annotation supplied. Prioritize POLQ exon 25 and genes in DNA repair/RNA processing (CHEK2, ABL1, MAP4K2, KHSRP, FUBP1, CPSF6, as applicable); evaluate exact events and validate CLIP support and RT-PCR.

## FET paralog specificity controls

EWSR1, FUS and TAF15 are structurally similar, bind overlapping RNAs and are partly
redundant. A splicing change after EWSR1 knockdown is only EWSR1-specific if the FUS and
TAF15 knockdowns do not reproduce it. ENCODE has shRNA RNA-seq for all three in both K562
and HepG2, each with its own matched non-targeting control, so the comparison runs through
the same pipeline, cells and annotation.

| Contrast | Cell | Series (KD / control) | Role |
| --- | --- | --- | --- |
| FUS_K562 | K562 | GSE88193 / GSE88016 | Paralog control |
| FUS_HepG2 | HepG2 | GSE80942 / GSE80892 | Paralog control |
| TAF15_K562 | K562 | GSE80910 / GSE80881 | Paralog control |
| TAF15_HepG2 | HepG2 | GSE80952 / GSE80908 | Paralog control |

These carry `group = fet_control` in `samples.tsv`. They are **not** EWSR1 perturbations and
must never enter the conserved-signature discovery set; they are used only to ask whether a
conserved event is reproduced by knocking down a different FET protein. An event that moves
on FUS or TAF15 knockdown in the same cell is FET-family, not EWSR1-specific.

Cell line and target for every series above were verified against the GEO sample records.
The ENCODE EWSR1 control pairings already in `datasets.tsv` were checked the same way and
match ENCODE's own designated controls.

## Additional candidate datasets (retrieved 2026-12-22; not yet downloaded or validated)

Verified against the GEO and ENCODE records, not against the source papers. Wild-type-specific
targeting must still be confirmed per dataset before any is promoted to primary.

| Accession | Model | Perturbation | Notes |
| --- | --- | --- | --- |
| GSE270149 | RPE1 *TP53*-/- | EWSR1 knockout, 3 vs 3 | Non-cancer-derived; KO not siRNA, keep perturbation type separate |
| ENCSR831YGP | K562 | shRNA EWSR1, 2 reps | Released files are gene/transcript quantifications only; no PSI or junction tables |
| ENCSR532ZPP | HepG2 | shRNA EWSR1, 2 reps | Same limitation |
| ENCSR887LPK | K562 | EWSR1 eCLIP, 2 reps | Peaks released in GRCh38 and hg19; control eCLIP ENCSR067UKU |
| ENCSR063HQO | in vitro | EWSR1 RNA Bind-n-Seq | Cell-free motif, independent of any knockdown |
| GSE318194 | A673 | EWS-FLI1 knockout, 3 vs 3 | Fusion removal, not wild-type KD; use to separate fusion presence from lineage |

ENCODE holds exactly one EWSR1 eCLIP experiment (K562). With GSE98836 HITS-CLIP in HeLa, only two
cell lines have both binding and knockdown data. That is enough to test whether conserved events are
enriched for EWSR1 binding, and not enough to establish conservation on its own.

To get ΔPSI from the ENCODE knockdowns, their BAM or FASTQ files must be reprocessed through rMATS;
the released quantifications do not contain splicing calls. Mixing PerturbAtlas event calls with a
local rMATS run under a different annotation produces apparent cell-type-specific events that are
pipeline artifacts.

## Sources

- PerturbAtlas: Zhang et al., NAR (2025), DOI 10.1093/nar/gkae851. https://doi.org/10.1093/nar/gkae851
- GSE154944: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154944 ; https://pmc.ncbi.nlm.nih.gov/articles/PMC8284321/ (wild-type-specific siRNA in 3' region; separate fusion and joint targeting)
- GSE103843: https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE103843 ; DOI 10.1002/mc.22849 (TC32, fusion-oriented study).
- GSE98836: https://www.omicsdi.org/dataset/geo/GSE98836 (HeLa EWSR1 RNA-seq and HITS-CLIP).
- Asada et al., Molecular Cell (2026), DOI 10.1016/j.molcel.2026.06.038: RPE1 TP53-null EWSR1 KO can provide independent non-Ewing validation; A673 EWS::FLI1 depletion is fusion-targeted, not WT KD. Keep KO separate from siRNA due different perturbation method.
- GSE270149 (RPE1 p53-/- EWSR1 KO) and GSE318194 (A673 EWS-FLI1 KO) accompany Asada et al. 2026, PMID 42480518.
- EWSR1 CLIP targets: Hassoun et al., NAR (2026), DOI 10.1093/nar/gkag1022 (consensus target list, supplementary table; map transcripts to unique genes on common annotation).
