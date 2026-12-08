#!/usr/bin/env bash
# In the GEL RE: export the summary-level files the family scoring needs from a case-control PRSice
# run, for Airlock. Per score: clumped SNPs with their base GWAS weights, the PRSice summary, and the
# case and control mean and SD of the raw score at every Pt. Usage: set the paths, then bsub < re_export_weights.sh
#BSUB -P re_gecip_neurology
#BSUB -q short -M 8000 -n 1 -R "rusage[mem=8000]"
#BSUB -J famw -o logs/%J_famw.out -e logs/%J_famw.err
set -euo pipefail

# PRSice outputs are ${RES}/PRS_<name>${SUFFIX}.snp, .summary, .log and .all_score
RES=/re_gecip/<your_gecip>/<project>/results
SUFFIX=""
# phenotype file given to PRSice (phenotype in the last column) and its case and control codes
PHENO=/re_gecip/<your_gecip>/<project>/pheno.txt
CASE_CODE=1
CONTROL_CODE=0
PRS_LIST="epilepsy intelligence mvage"
OUT=/re_gecip/<your_gecip>/<project>/for_family_prs
[[ "$RES$PHENO$OUT" != *"<"* ]] || { echo "set RES, PHENO and OUT first" >&2; exit 1; }
mkdir -p "$OUT"

for name in $PRS_LIST; do
    P="${RES}/PRS_${name}${SUFFIX}"
    [[ -s "${P}.snp" && -s "${P}.summary" ]] || { echo "skip ${name}: no ${P}.snp/.summary"; continue; }

    # base file and column names as PRSice was called, from its log
    LOG="${P}.log"
    arg() { local v; v=$(grep -m1 -i -E -- "--$1 " "$LOG" | awk '{print $2}'); echo "${v:-$2}"; }
    BASE=$(arg base ""); SNPC=$(arg snp SNP); A1C=$(arg a1 A1); A2C=$(arg a2 A2); BC=$(arg stat BETA)
    PC=$(arg pvalue P); CHRC=$(arg chr CHR); BPC=$(arg bp BP)
    [[ -s "$BASE" ]] || { echo "  cannot read the base file from ${LOG}"; continue; }
    echo "${name}: base=${BASE}"
    CAT=cat; [[ $BASE == *.gz ]] && CAT=zcat

    $CAT "$BASE" | awk -v snpf="${P}.snp" -v s="$SNPC" -v a1="$A1C" -v a2="$A2C" -v b="$BC" -v p="$PC" \
        -v c="$CHRC" -v bp="$BPC" '
        BEGIN { while ((getline l < snpf) > 0) { split(l, f, /[ \t]+/); if (f[2] != "SNP") keep[f[2]] = 1 }
                OFS = "\t"; print "SNP", "CHR", "BP", "A1", "A2", "BETA", "P" }
        NR == 1 { for (i = 1; i <= NF; i++) col[$i] = i; next }
        ($col[s] in keep) { print $col[s], $col[c], $col[bp], toupper($col[a1]), toupper($col[a2]), $col[b], $col[p] }
        ' > "$OUT/weights_${name}.tsv"
    echo "  clumped SNPs in .snp: $(($(wc -l < "${P}.snp") - 1)) | written: $(($(wc -l < "$OUT/weights_${name}.tsv") - 1))"
    cp "${P}.summary" "$OUT/${name}.summary"

    SCORE="${P}.all_score"; [[ -s "$SCORE" ]] || SCORE="${P}.all.score"
    [[ -s "$SCORE" ]] || { echo "  WARNING: no .all_score for ${name}"; continue; }
    awk -v ph="$PHENO" -v cs="$CASE_CODE" -v ct="$CONTROL_CODE" '
        BEGIN { while ((getline l < ph) > 0) { nf = split(l, f, /[ \t]+/); g[f[2]] = f[nf] }
                OFS = "\t"; print "Pt", "group", "n", "mean", "sd" }
        NR == 1 { for (i = 3; i <= NF; i++) pt[i] = $i; nc = NF; next }
        ($2 in g) && (g[$2] == cs || g[$2] == ct) {
            k = (g[$2] == cs ? "case" : "control")
            for (i = 3; i <= nc; i++) { s[i, k] += $i; ss[i, k] += $i * $i }; n[k]++ }
        END { for (i = 3; i <= nc; i++) for (k in n) {
                  m = s[i, k] / n[k]; v = (ss[i, k] - n[k] * m * m) / (n[k] - 1)
                  print pt[i], k, n[k], sprintf("%.10g", m), sprintf("%.10g", sqrt(v > 0 ? v : 0)) } }
        ' "$SCORE" > "$OUT/stats_${name}.tsv"
    echo "  group sizes: $(awk 'NR>1{print $2}' "$OUT/stats_${name}.tsv" | sort | uniq -c | tr '\n' ' ')"
done
ls -la "$OUT"
echo "Request Airlock export of $OUT (summary level only: public GWAS weights, PRSice summaries, group means and SDs)"
