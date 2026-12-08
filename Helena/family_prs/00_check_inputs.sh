#!/usr/bin/env bash
# Check the family VCF and build the sample map used by the later steps.
# Usage: bash 00_check_inputs.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/00_inputs"; mkdir -p "$D"

[[ -s "$FAM_VCF" ]] || { echo "VCF not found: $FAM_VCF"; exit 1; }
[[ -s "$FAM_VCF.tbi" || -s "$FAM_VCF.csi" ]] || { log "no index, building .tbi"; bcftools index -t --threads "$THREADS" "$FAM_VCF"; }

log "md5, to compare with the copy on the cluster"
if command -v md5sum > /dev/null; then md5sum "$FAM_VCF" | cut -d' ' -f1; else md5 -q "$FAM_VCF"; fi | tee "$D/vcf.md5"

bcftools query -l "$FAM_VCF" > "$D/vcf_samples.txt"
log "samples in VCF: $(wc -l < "$D/vcf_samples.txt" | tr -d ' ')"

bcftools view -h "$FAM_VCF" > "$D/header.txt"
for tag in 'INFO=<ID=MEDIAN_DP' 'INFO=<ID=MEDIAN_GQ' 'FORMAT=<ID=AD' 'FORMAT=<ID=DP' 'FORMAT=<ID=GQ'; do
    printf '  %-22s %s\n' "$tag" "$(grep -c "##$tag" "$D/header.txt" || true)"
done
grep '^##bcftools_normCommand' "$D/header.txt" | cut -c1-200 || true

log "records per contig"
bcftools index -s "$FAM_VCF" | tee "$D/contig_counts.txt" | head -25
log "chr22: multiallelic records $(bcftools view -H -r chr22 -m3 "$FAM_VCF" | wc -l | tr -d ' '), positions with more than one record $(bcftools query -r chr22 -f '%POS\n' "$FAM_VCF" | uniq -d | wc -l | tr -d ' ')"

python3 -I "$HERE/helpers/sample_map.py" "$SAMPLE_SHEET" "$D/vcf_samples.txt" "$COHORT_PLINK.fam" "$PRS_EXPORT" "$D" \
    | tee "$D/sample_map_report.txt"
