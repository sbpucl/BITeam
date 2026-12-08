#!/usr/bin/env bash
# Site QC with the case cohort's thresholds (median DP >= 10, GQ >= 15, DP=0 missingness <= 5%,
# completeness >= 50%, AB ratio >= 0.25, --geno 0.01, AT/GC removed). No MAF or HWE filter:
# related samples give no usable frequencies, and the score SNPs come from the main analysis.
# Usage: bash 01_site_qc.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/01_site_qc"; mkdir -p "$D"
P="$D/fam"
KEEP="$OUT/00_inputs/keep_vcf_ids.txt"
[[ -s "$KEEP" ]] || { echo "run 00_check_inputs.sh first"; exit 1; }

# every position in the VCF, so scoring can tell a SNP nobody carries (absent, so hom-ref)
# from one that failed QC
log "all autosomal positions -> all_sites.tsv.gz"
bcftools query -t "$AUTOSOMES" -f '%CHROM\t%POS\t%REF\t%ALT\n' "$FAM_VCF" | sed 's/^chr//' | gzip > "$D/all_sites.tsv.gz"

log "PASS biallelic autosomal SNPs, $(wc -l < "$KEEP" | tr -d ' ') samples that passed alignment QC"
bcftools view --no-version -t "$AUTOSOMES" -f PASS -v snps -m2 -M2 --threads "$THREADS" -Ou "$FAM_VCF" \
  | bcftools view --no-version -S "$KEEP" --force-samples -Ob -o "${P}_snps.bcf" --threads "$THREADS"
bcftools index -f "${P}_snps.bcf"
N0=$(bcftools index -n "${P}_snps.bcf")
log "  sites: $N0"

log "median DP/GQ, missingness, completeness, AB"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT;%DP;%AD;%GQ]\n' "${P}_snps.bcf" \
  | python3 -I "$HERE/helpers/site_qc.py" "${P}_site_qc.tsv" "${P}_fail_sites.bed" 2>&1 | tee "${P}_site_qc_summary.txt"
N_FAIL=$(wc -l < "${P}_fail_sites.bed" | tr -d ' ')

# a multiallelic site split into biallelic records codes the carriers of the other alleles as REF
bcftools query -f '%CHROM\t%POS\n' "${P}_snps.bcf" | uniq -d | awk -v OFS='\t' '{print $1, $2 - 1, $2}' > "${P}_multi.bed"
N_MULTI=$(wc -l < "${P}_multi.bed" | tr -d ' ')
cat "${P}_multi.bed" >> "${P}_fail_sites.bed"

log "PLINK conversion without the failed sites, --geno 0.01, chr:pos:ref:alt IDs"
EXC=""; [[ -s "${P}_fail_sites.bed" ]] && EXC="--exclude bed1 ${P}_fail_sites.bed"
# shellcheck disable=SC2086
"$PLINK2" --bcf "${P}_snps.bcf" $EXC \
    --snps-only just-acgt --max-alleles 2 --autosome --geno 0.01 \
    --set-all-var-ids '@:#:$r:$a' --new-id-max-allele-len 200 \
    --threads "$THREADS" --make-bed --out "${P}_tmp"

awk '($5=="A"&&$6=="T")||($5=="T"&&$6=="A")||($5=="C"&&$6=="G")||($5=="G"&&$6=="C"){print $2}' "${P}_tmp.bim" > "${P}_atgc.txt"
"$PLINK2" --bfile "${P}_tmp" --exclude "${P}_atgc.txt" --threads "$THREADS" --make-bed --out "${P}_qc"
rm -f "${P}_tmp".{bed,bim,fam,log}

cat > "$D/site_qc_summary.txt" <<EOF
Family VCF site QC ($(date '+%Y-%m-%d'))
  PASS biallelic autosomal SNPs  : $N0
  failed DP/GQ/miss/comp/AB      : $N_FAIL
  split multiallelic positions   : $N_MULTI
  AT/GC removed                  : $(wc -l < "${P}_atgc.txt" | tr -d ' ')
  final variants                 : $(wc -l < "${P}_qc.bim" | tr -d ' ')
  final samples                  : $(wc -l < "${P}_qc.fam" | tr -d ' ')
EOF
cat "$D/site_qc_summary.txt"
