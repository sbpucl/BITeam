#!/usr/bin/env bash
# Ancestry of every family member on the same footing as the case cohort: projected onto the same
# 1000 Genomes PCs and classified with the same random forest (8 PCs, 400 trees, P >= 0.8).
# Usage: bash 04_ancestry.sh
set -euo pipefail
source "${PIPELINE_CONFIG:?export PIPELINE_CONFIG=/path/to/config.sh}"
HERE=$(cd "$(dirname "$0")" && pwd)
D="$OUT/04_ancestry"; mkdir -p "$D"
FAM="$OUT/01_site_qc/fam_qc"
[[ -s "$FAM.bed" ]] || { echo "run 01_site_qc.sh first"; exit 1; }
PCA_REF="${ANC_PCA}_ref_pca"

log "map family SNPs to the IDs of the PCA panel (chr, pos, allele pair)"
python3 -I - "$FAM.bim" "${ANC_PCA}_study_for_proj.bim" "$D/rename.tsv" <<'PY'
import sys
fam, ref, out = sys.argv[1:4]
key = {}
for l in open(ref):
    c, rs, _, p, a1, a2 = l.split()
    key[(c.replace("chr", ""), p, frozenset((a1, a2)))] = rs
n = 0
with open(out, "w") as o:
    for l in open(fam):
        c, vid, _, p, a1, a2 = l.split()
        rs = key.get((c, p, frozenset((a1, a2))))
        if rs:
            o.write(f"{vid}\t{rs}\n"); n += 1
print(f"  panel SNPs: {len(key):,} | found in the family QC'd data: {n:,}")
PY
cut -f1 "$D/rename.tsv" > "$D/keep_ids.txt"
"$PLINK2" --bfile "$FAM" --extract "$D/keep_ids.txt" --make-bed --out "$D/fam_panel_tmp" > /dev/null
"$PLINK2" --bfile "$D/fam_panel_tmp" --update-name "$D/rename.tsv" --make-bed --out "$D/fam_panel" > /dev/null
rm -f "$D"/fam_panel_tmp.*

log "project onto the 1KG PCs (same allele weights and 1KG frequencies as the cohort)"
"$ANC_DIR/bin/gcta64" --bfile "$D/fam_panel" --project-loading "$PCA_REF" 20 \
    --thread-num "$THREADS" --out "$D/fam_projected"

# a panel SNP absent from the VCF has no ALT allele in any sample, so it is hom-ref, not missing
log "add panel SNPs absent from the VCF as hom-ref"
python3 -I - "${ANC_PCA}_study_for_proj.bim" "$OUT/01_site_qc/all_sites.tsv.gz" "$PCA_REF.eigenvec.allele.score" \
    "$PCA_REF.afreq" "$D/fam_projected.proj.eigenvec" "$D/fam_panel.bim" <<'PY'
import gzip, sys
import numpy as np, pandas as pd
pbim, sites, wf, ff, ev, fbim = sys.argv[1:7]
present = set()
with gzip.open(sites, "rt") as fh:
    for l in fh:
        c, p = l.split("\t", 2)[:2]; present.add((c, p))
b = pd.read_csv(pbim, sep=r"\s+", header=None, names=["chr", "ID", "cm", "pos", "alt", "ref"], dtype=str)
geno = set(pd.read_csv(fbim, sep=r"\s+", header=None, dtype=str)[1])
b["cls"] = ["genotyped" if i in geno else ("failed" if (c, p) in present else "absent")
            for i, c, p in zip(b.ID, b.chr, b.pos)]
w = pd.read_csv(wf, sep="\t"); f = pd.read_csv(ff, sep="\t")
a = b[b.cls == "absent"].merge(w, on="ID").merge(f[["ID", "REF", "ALT", "ALT_FREQS"]], on="ID")
agree = (a.ref == a.REF).mean() if len(a) else 1.0
pA1 = np.where(a.A1 == a.ALT, a.ALT_FREQS, 1 - a.ALT_FREQS)
g0 = np.where(a.A1 == a.ref, 2.0, 0.0)
std = (g0 - 2 * pA1) / np.sqrt(2 * pA1 * (1 - pA1))
pcs = [c for c in w.columns if c.startswith("PC")]
add = (a[pcs].to_numpy() * std[:, None]).sum(0)
e = pd.read_csv(ev, sep=r"\s+", header=None, dtype={0: str, 1: str})
e.iloc[:, 2:2 + len(pcs)] = e.iloc[:, 2:2 + len(pcs)].to_numpy() + add[: e.shape[1] - 2]
e.to_csv(ev, sep="\t", header=False, index=False)
n = b.cls.value_counts().to_dict()
print(f"  panel SNPs: genotyped {n.get('genotyped', 0):,}, absent -> hom-ref {n.get('absent', 0):,}, "
      f"failed QC -> mean {n.get('failed', 0):,} (panel REF agrees with 1KG REF for {agree:.1%} of absent SNPs)")
if n.get("genotyped", 0) < 0.9 * len(b):
    print("  WARNING: fewer than 90% of panel SNPs genotyped; projected PCs shrink towards 0")
PY

log "random forest, as for the cohort"
python3 -I - "${ANC_PCA}_all_pcs.tsv" "$D/fam_projected.proj.eigenvec" "${ANC_CLASS}_reference_predictions.tsv" "$D" <<'PY'
import sys
import pandas as pd
allpcs, proj, refpred, d = sys.argv[1:5]
ref = pd.read_csv(allpcs, sep="\t")
ref = ref[ref.source == "reference_1KGP3"]
fam = pd.read_csv(proj, sep=r"\s+", header=None, dtype={0: str, 1: str})
fam.columns = ["FID", "IID"] + [f"PC{i}" for i in range(1, fam.shape[1] - 1)]
fam["source"] = "study"
pd.concat([ref, fam], ignore_index=True).to_csv(f"{d}/_all_pcs.tsv", sep="\t", index=False)
lab = pd.read_csv(refpred, sep="\t")[["IID", "TrueLabel"]].rename(columns={"TrueLabel": "SuperPop"})
lab.to_csv(f"{d}/1kg_labels.tsv", sep="\t", index=False)
PY
python3 "$ANC_DIR/scripts/05_ancestry_classifier.py" --pcs "$D/_all_pcs.tsv" --labels "$D/1kg_labels.tsv" \
    --n-pcs 8 --n-trees 400 --threshold 0.8 --knn-k 0 --out-prefix "$D/ancestry" > "$D/classifier.log" 2>&1

python3 -I "$HERE/helpers/ancestry_report.py" "$D" "$OUT/00_inputs/sample_map.tsv" "${ANC_CLASS}_ancestry_assignments.tsv" \
    | tee "$D/ancestry_report.txt"
