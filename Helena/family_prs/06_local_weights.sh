#!/usr/bin/env bash
# Optional, when the weights cannot be exported with re_export_weights.sh: clump each base GWAS on the
# cohort's EUR samples and find the main analysis threshold by matching the exported scores.
# Usage: bash 06_local_weights.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
mkdir -p "$WEIGHTS_DIR"

for prs in $PRS_LIST; do
    v="BASE_${prs}"; base=${!v:-}
    [[ -s "$base" ]] || { echo "no base GWAS for $prs: set BASE_$prs in the config"; exit 1; }
    log "$prs: clumping $base"
    python3 -I "$HERE/helpers/local_clump.py" "$base" "$COHORT_PLINK" "$COHORT_EUR_PLINK" \
        "$WEIGHTS_DIR/weights_${prs}.tsv" "$PLINK"
done

log "main analysis threshold from the exported scores"
python3 -I "$HERE/helpers/match_re.py" "$WEIGHTS_DIR" "$COHORT_PLINK" "$PRS_EXPORT" "$HERE/helpers/score.py" "$PLINK2" \
    | tee "$WEIGHTS_DIR/threshold_match.txt"
