#!/usr/bin/env bash
# Localised PRS: every score in LOCUS_PRS_LIST rebuilt from the base GWAS twice,
#   <name>_<LOCUS>only : --extract the base SNPs in the locus
#   <name>_no<LOCUS>   : --exclude them
# Each set gets its own clumping and best threshold. The full score is the core run
# (results/PRS_<name>), and the PRSice options are the same as in 06_run_prsice.sh, so the
# locus is the only difference.
# Usage: bsub < 01_prsice_locus.sh
#BSUB -P re_gecip_neurology
#BSUB -q long -M 16000 -n 2 -R "rusage[mem=16000]"
#BSUB -J locus01 -o logs/%J_locus01.out -e logs/%J_locus01.err
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"

LOCUS=${LOCUS_NAME:-SCN1A}
OUT_DIR=${WORKDIR}/locus_${LOCUS}
mkdir -p "${OUT_DIR}"
cd "${WORKDIR}"

run_prsice() {    # run_prsice <base> <out prefix> [--extract / --exclude file]
    local base=$1 out=$2; shift 2
    "${PRSICE}" \
        --A1 A1 --A2 A2 \
        --all-score \
        --bar-levels 0.0001,0.001,0.01,0.05,0.1,0.5,1 \
        --base "${base}" \
        --binary-target T \
        --bp BP --chr CHR \
        --fastscore \
        --ignore-fid \
        --model add \
        --pvalue P --se SE \
        --snp SNP --stat BETA \
        --cov-file cov.txt \
        --pheno-file pheno.txt \
        --target merged/case-HC-DEE-EPI.QC \
        --thread 2 \
        --print-snp \
        --out "${out}" "$@"
}

for phe in ${LOCUS_PRS_LIST:-${PRS_LIST}}; do
    var=GWAS_${phe}
    BASE="${!var:?no ${var} in config.sh}"
    IDS=${OUT_DIR}/${phe}_${LOCUS}_base_snps.txt

    # base SNPs in the locus, by CHR/BP
    zcat -f "${BASE}" | awk -v FS='[ \t]+' -v chr="${LOCUS_CHR}" -v s="${LOCUS_START}" -v e="${LOCUS_END}" '
        NR==1 {for (i=1; i<=NF; i++) col[$i]=i; next}
        {c=$col["CHR"]; sub(/^chr/, "", c); if (c==chr && $col["BP"]>=s && $col["BP"]<=e) print $col["SNP"]}' > "${IDS}"
    echo "[$(date)] ${phe}: $(wc -l < "${IDS}") base SNPs in ${LOCUS} (chr${LOCUS_CHR}:${LOCUS_START}-${LOCUS_END})"
    [[ -s ${IDS} ]] || { echo "  none: check the build / CHR-BP columns, skipping ${phe}"; continue; }

    for set in only no; do
        if [[ ${set} == only ]]; then out=${OUT_DIR}/PRS_${phe}_${LOCUS}only; flag=--extract
        else                          out=${OUT_DIR}/PRS_${phe}_no${LOCUS};   flag=--exclude; fi
        run_prsice "${BASE}" "${out}" ${flag} "${IDS}" || true

        # PRSice stops on duplicated / invalid SNPs and writes <out>.valid: rerun on the valid SNPs
        if [[ ! -s ${out}.summary && -s ${out}.valid ]]; then
            if [[ ${set} == only ]]; then grep -Fxf "${IDS}" "${out}.valid" > "${out}.keep" || true
            else                          grep -vFxf "${IDS}" "${out}.valid" > "${out}.keep" || true; fi
            echo "  rerun on $(wc -l < "${out}.keep") valid SNPs"
            run_prsice "${BASE}" "${out}" --extract "${out}.keep" || true
        fi
        [[ -s ${out}.summary ]] && echo "  done: $(basename "${out}")" || echo "  FAILED: $(basename "${out}") (see ${out}.log)"
    done
done
echo "outputs in ${OUT_DIR}"
