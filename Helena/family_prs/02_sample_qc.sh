#!/usr/bin/env bash
# Sample QC: call rate, heterozygosity F against the case cohort (same SNPs and frequencies),
# Ti/Tv, and KING kinship for all pairs against the recorded relations.
# Usage: bash 02_sample_qc.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/02_sample_qc"; mkdir -p "$D"
FAM="$OUT/01_site_qc/fam_qc"
[[ -s "$FAM.bed" ]] || { echo "run 01_site_qc.sh first"; exit 1; }

log "LD-pruned SNPs from the case cohort, among those that passed family QC"
cut -f2 "$FAM.bim" > "$D/fam_ids.txt"
"$PLINK2" --bfile "$COHORT_PLINK" --extract "$D/fam_ids.txt" --maf 0.05 \
    --exclude range "$HIGH_LD" \
    --indep-pairwise 200 50 0.25 --threads "$THREADS" --out "$D/prune" > /dev/null
"$PLINK2" --bfile "$COHORT_PLINK" --extract "$D/prune.prune.in" --freq --out "$D/cohort" > /dev/null
log "  pruned SNPs: $(wc -l < "$D/prune.prune.in" | tr -d ' ')"

log "call rate"
"$PLINK2" --bfile "$FAM" --missing sample-only --out "$D/fam" > /dev/null

log "heterozygosity, family and case cohort on the same SNPs and frequencies"
for X in fam cohort; do
    B="$FAM"; [[ $X == cohort ]] && B="$COHORT_PLINK"
    "$PLINK2" --bfile "$B" --extract "$D/prune.prune.in" --read-freq "$D/cohort.afreq" --het --out "$D/het_$X" > /dev/null
done

log "Ti/Tv per sample on the QC'd sites"
awk '{print "chr"$1"\t"$4}' "$FAM.bim" > "$D/targets.tsv"
bcftools stats -s - -T "$D/targets.tsv" "$OUT/01_site_qc/fam_snps.bcf" > "$D/bcftools_stats.txt"

log "KING kinship, all pairs"
"$PLINK2" --bfile "$FAM" --extract "$D/prune.prune.in" --make-king-table counts --king-table-filter -1 \
    --out "$D/king" > /dev/null

python3 -I "$HERE/helpers/sample_qc_report.py" "$D" "$OUT/00_inputs/sample_map.tsv" | tee "$D/sample_qc_report.txt"
