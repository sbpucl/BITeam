#!/usr/bin/env bash
# Genotype concordance of each family sample with every case-cohort sample. Probands should match
# their own cohort record (which also shows the two calling runs agree); relatives should match nobody.
# Usage: bash 03_identity_vs_cohort.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/03_identity"; mkdir -p "$D"
FAM="$OUT/01_site_qc/fam_qc"
PRUNE="$OUT/02_sample_qc/prune.prune.in"
[[ -s "$PRUNE" ]] || { echo "run 02_sample_qc.sh first"; exit 1; }

"$PLINK2" --bfile "$FAM" --extract "$PRUNE" --thin-count 30000 --seed 1 --write-snplist --out "$D/snps" > /dev/null
# count the same allele (ALT of chr:pos:ref:alt) in both files
awk -F: '{print $0"\t"$4}' "$D/snps.snplist" > "$D/alt_allele.txt"
for X in fam cohort; do
    B="$FAM"; [[ $X == cohort ]] && B="$COHORT_PLINK"
    "$PLINK2" --bfile "$B" --extract "$D/snps.snplist" --export A --export-allele "$D/alt_allele.txt" \
        --out "$D/$X" > /dev/null
done
python3 -I "$HERE/helpers/identity.py" "$D/fam.raw" "$D/cohort.raw" "$OUT/00_inputs/sample_map.tsv" "$D" \
    | tee "$D/identity_report.txt"
