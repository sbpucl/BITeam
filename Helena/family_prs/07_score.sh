#!/usr/bin/env bash
# Score everyone with the main-analysis SNPs and weights at two fixed thresholds: the best one of the
# main analysis and P < 0.5. The threshold is never searched in the families.
# Usage: bash 07_score.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/07_scores"; mkdir -p "$D"
FAM="$OUT/01_site_qc/fam_qc"
ls "$WEIGHTS_DIR"/weights_*.tsv > /dev/null 2>&1 || { echo "no weights in $WEIGHTS_DIR"; exit 1; }

for W in "$WEIGHTS_DIR"/weights_*.tsv; do
    prs=$(basename "$W" .tsv); prs=${prs#weights_}
    BEST=$(awk -F'\t' 'NR==1{for(i=1;i<=NF;i++) if($i=="Threshold") c=i} NR==2{print $c}' "$WEIGHTS_DIR/${prs}.summary")
    log "${prs}: best Pt ${BEST} (main), 0.5 (sensitivity)"
    PTS="${BEST},0.5"; [[ "$BEST" == "0.5" ]] && PTS="0.5"
    python3 -I "$HERE/helpers/score.py" --bfile "$COHORT_PLINK" --cohort "$COHORT_PLINK" --weights "$W" --pts "$PTS" \
        --out "$D/${prs}_cohort" --plink2 "$PLINK2" | sed 's/^/  [cohort] /'
    python3 -I "$HERE/helpers/score.py" --bfile "$FAM" --cohort "$COHORT_PLINK" --weights "$W" --pts "$PTS" \
        --all-sites "$OUT/01_site_qc/all_sites.tsv.gz" --out "$D/${prs}_fam" --plink2 "$PLINK2" | sed 's/^/  [family] /'
done
python3 -I "$HERE/helpers/calibrate.py" "$D" "$WEIGHTS_DIR" "$PRS_EXPORT" "$OUT/00_inputs/sample_map.tsv" \
    | tee "$D/score_checks.txt"
