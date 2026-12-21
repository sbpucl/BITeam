#!/usr/bin/env bash
# Settings read by every step. Edit the paths, then point the scripts at it with
#   export PIPELINE_CONFIG=/absolute/path/to/config.sh

# Joint-called family VCF (bgzipped), the sample sheet (see README) and the output folder
export FAM_VCF=${FAM_VCF:-/path/to/family_cohort.vcf.gz}
export SAMPLE_SHEET=${SAMPLE_SHEET:-/path/to/family_samples.tsv}
export OUT=${OUT:-/path/to/family_prs_out}
[[ "$FAM_VCF $SAMPLE_SHEET $OUT" != */path/to/* ]] || { echo "config.sh: set FAM_VCF, SAMPLE_SHEET and OUT first" >&2; return 1; }

export PLINK=${PLINK:-plink}      # PLINK 1.9, only used for clumping
export PLINK2=${PLINK2:-plink2}
export THREADS=${THREADS:-8}

# Case cohort of the main analysis, called with the same pipeline and after the same site QC
# (PLINK prefix, variant IDs chr:pos:ref:alt). The EUR subset is the LD panel for local clumping.
export COHORT_PLINK=/path/to/cohort_qc
export COHORT_EUR_PLINK=/path/to/cohort_qc_eur

# ancestry_inference run on the case cohort: the pipeline folder, and the output prefixes of
# 04_pca_gcta.sh and 05_ancestry_classifier.py
export ANC_DIR=/path/to/ancestry_inference
export ANC_PCA=/path/to/ancestry_out/pca
export ANC_CLASS=/path/to/ancestry_out/ancestry
export HIGH_LD=${ANC_DIR}/resources/high_ld_regions_hg38.txt

# Gene carrying the proband variants (SCN1A, GRCh38) and the table of those variants
export GENE_REGION=chr2:165980000-166200000
export PROBAND_VARIANTS=/path/to/proband_variants.tsv

# Individual scores from the main analysis (IID, cohort, PRS_<name>) and the cohort labels
# that file uses for cases and controls
export PRS_EXPORT=/path/to/main_prs_scores.tsv
export EXPORT_CASE=DS
export EXPORT_CONTROL=SCN1A

# weights_<name>.tsv, <name>.summary and stats_<name>.tsv per score, from re_export_weights.sh
# or 06_local_weights.sh. The base GWAS (CHR BP A1 A2 BETA P) are only needed for the latter.
export WEIGHTS_DIR=${WEIGHTS_DIR:-${OUT}/weights}
export PRS_LIST="epilepsy intelligence mvage"
export BASE_epilepsy=/path/to/epilepsy_gwas.tsv.gz
export BASE_intelligence=/path/to/intelligence_gwas.tsv.gz
export BASE_mvage=/path/to/mvage_gwas.tsv.gz

AUTOSOMES=$(seq 1 22 | sed 's/^/chr/' | paste -sd, -)
export AUTOSOMES
log() { echo "[$(date '+%Y-%m-%d %H:%M:%S')] $*"; }
