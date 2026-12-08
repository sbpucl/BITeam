#!/usr/bin/env bash
# Estimate how many alleles 'bcftools norm -d both' removed from a joint-called VCF. After a multiallelic
# split, -d both keeps one SNP record per position and codes carriers of the dropped allele as REF; their
# reads are still in FORMAT/DP but not in AD, so DP - (AD_ref + AD_alt) >= 5 reads and >= 30% of DP flags them.
# Usage: bash check_dedup_loss.sh COHORT.vcf.gz [REGION ...]   (default: chr22 and SCN1A)
set -euo pipefail
VCF=$1; shift
if [ $# -gt 0 ]; then REGIONS=("$@"); else REGIONS=(chr22 chr2:165984000-166150000); fi
OUT=$(basename "$VCF" .vcf.gz).dedup_check; mkdir -p "$OUT"
bcftools view -h "$VCF" | grep "^##bcftools_normCommand" > "$OUT/norm_commands.txt" || true

# positions that still have two records (SNP and '*') are reported apart, as a positive control
cat > "$OUT/gap.awk" <<'EOF'
BEGIN{OFS="\t"}
{ key=$1":"$2; n[key]++; line[NR]=$0; k[NR]=key }
END{
  for(i=1;i<=NR;i++){ split(line[i],f,"\t"); if(!(length(f[3])==1 && length(f[4])==1 && f[4]!="*")) continue
    multi=(n[k[i]]>1)?"multi":"single"; fl=0; hom=0; het0=0; hetalt=0
    for(j=6;j<=length(f);j++){ split(f[j],g,":"); split(g[2],ad,","); dp=g[3]+0; gap=dp-(ad[1]+ad[2])
      if(dp>=10 && gap>=5 && gap>=0.3*dp){ fl++
        if(g[1]~/^0[\/|]0$/){ if(ad[1]+ad[2]==0) hom++; else het0++ } else hetalt++ } }
    tot[multi]++
    if(fl){ site[multi]++; if(multi=="single"){ H+=hom; Z+=het0; A+=hetalt
      print f[1],f[2],f[3]">"f[4],"AC="f[5],"samples="fl > "/dev/stderr" } } }
  for(m in tot) printf "%s SNP sites: %d | with reads for an allele without a record: %d (%.2f%%)\n", m, tot[m], site[m]+0, 100*(site[m]+0)/tot[m]
  printf "genotypes affected at single-record sites: hom for dropped allele coded 0/0 = %d; ref/dropped coded 0/0 = %d; alt/dropped coded ref/alt = %d\n", H, Z, A
}
EOF

for R in "${REGIONS[@]}"; do
  tag=$(echo "$R" | tr ':-' '__')
  echo "== $R" | tee "$OUT/summary_$tag.txt"
  bcftools query -r "$R" -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/AC[\t%GT:%AD:%DP]\n' "$VCF" \
    | awk -F'\t' -f "$OUT/gap.awk" 2> "$OUT/flagged_$tag.tsv" | tee -a "$OUT/summary_$tag.txt"
done
echo "Done: $OUT"
