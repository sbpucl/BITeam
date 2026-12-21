#!/usr/bin/env bash
# Genotype each proband's variant in every member of the family. Many variants are de novo, so
# relatives often do not carry it. CNVs cannot be checked here and keep the sample sheet label.
# Usage: bash 05_variant_carriers.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/05_carriers"; mkdir -p "$D"

bcftools view -r "$GENE_REGION" "$FAM_VCF" -Ou | bcftools norm -m -any -Oz -o "$D/region.vcf.gz"
bcftools index -t -f "$D/region.vcf.gz"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%SAMPLE=%GT:%AD]\n' "$D/region.vcf.gz" > "$D/region_gts.tsv"

python3 -I "$HERE/helpers/variant_carriers.py" "$PROBAND_VARIANTS" "$D/region_gts.tsv" "$OUT/00_inputs/sample_map.tsv" "$D" \
    | tee "$D/carrier_report.txt"
