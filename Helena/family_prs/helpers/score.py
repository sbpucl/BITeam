#!/usr/bin/env python3
"""Score PLINK genotypes with the main-analysis weights as PRSice 'avg': sum(BETA x dosage of A1) / M,
M = weight SNPs at P <= Pt present in the case cohort. In the family data a SNP is genotyped (missing
calls mean-imputed with cohort frequencies), absent from the VCF (nobody carries ALT, so hom-ref), or
failed QC (2 x cohort frequency for everyone, so it cancels within families).
Usage: score.py --bfile PREFIX --cohort PREFIX --weights F --pts 0.01,0.5 --out PREFIX [--all-sites F] [--plink2 BIN]"""
import argparse
import gzip
import subprocess
from pathlib import Path

import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--bfile", required=True)
ap.add_argument("--cohort", required=True)
ap.add_argument("--weights", required=True)
ap.add_argument("--pts", required=True)
ap.add_argument("--out", required=True)
ap.add_argument("--all-sites", default="")
ap.add_argument("--plink2", default="plink2")
a = ap.parse_args()
pts = [float(x) for x in a.pts.split(",")]
out = Path(a.out)


def bim(prefix):
    b = pd.read_csv(f"{prefix}.bim", sep="\t", header=None, names=["chr", "id", "cm", "pos", "b1", "b2"],
                    dtype={"chr": str, "id": str})
    b["chr"] = b.chr.str.replace("chr", "", regex=False)
    p = b.id.str.split(":", expand=True)
    b["ref"], b["alt"] = p[2], p[3]
    return b


w = pd.read_csv(a.weights, sep="\t", dtype={"CHR": str, "SNP": str})
w["CHR"] = w.CHR.str.replace("chr", "", regex=False)
w["A1"], w["A2"] = w.A1.str.upper(), w.A2.str.upper()
w = w[w.P <= max(pts)].copy()

ds = bim(a.cohort)
ds["key"] = ds.chr + ":" + ds.pos.astype(str)
w["key"] = w.CHR + ":" + w.BP.astype(str)
m = w.merge(ds[["key", "id", "ref", "alt"]], on="key", how="left")
m = m[(m.id.notna()) & (((m.A1 == m.ref) & (m.A2 == m.alt)) | ((m.A1 == m.alt) & (m.A2 == m.ref)))]
m = m.drop_duplicates("SNP")
n_lost = len(w) - len(m)

ids = out.with_suffix(".ids.txt"); m.id.to_csv(ids, index=False, header=False)
subprocess.run([a.plink2, "--bfile", a.cohort, "--extract", str(ids), "--freq", "--out", str(out) + ".cohort"],
               check=True, stdout=subprocess.DEVNULL)
fq = pd.read_csv(str(out) + ".cohort.afreq", sep="\t").rename(columns={"#CHROM": "CHROM"})
m = m.merge(fq[["ID", "ALT_FREQS"]], left_on="id", right_on="ID", how="left")
m["fA1"] = m.ALT_FREQS.where(m.A1 == m.alt, 1 - m.ALT_FREQS)

g = bim(a.bfile)
gids = set(g.id)
if a.bfile == a.cohort or not a.all_sites:
    m["cls"] = m.id.map(lambda x: "genotyped" if x in gids else "failed")
else:
    present = set()
    with gzip.open(a.all_sites, "rt") as fh:
        for l in fh:
            c, p = l.split("\t", 2)[:2]
            present.add(f"{c}:{p}")
    m["cls"] = [("genotyped" if i in gids else ("failed" if k in present else "absent"))
                for i, k in zip(m.id, m.key)]

gt = m[m.cls == "genotyped"].copy()
cols = []
for pt in pts:
    c = f"Pt_{pt:g}"
    gt[c] = gt.BETA.where(gt.P <= pt, 0.0)
    cols.append(c)
sf = str(out) + ".scorefile"
gt[["id", "A1"] + cols].to_csv(sf, sep="\t", index=False)
fq[fq.ID.isin(gt.id)].rename(columns={"CHROM": "#CHROM"}).to_csv(str(out) + ".freq_for_impute.afreq",
                                                                 sep="\t", index=False)
gt.id.to_csv(str(out) + ".gt_ids.txt", index=False, header=False)
subprocess.run([a.plink2, "--bfile", a.bfile, "--extract", str(out) + ".gt_ids.txt",
                "--read-freq", str(out) + ".freq_for_impute.afreq",
                "--score", sf, "1", "2", "header-read", "cols=+scoresums", "list-variants",
                "--score-col-nums", f"3-{2 + len(cols)}" if len(cols) > 1 else "3", "--out", str(out)], check=True, stdout=subprocess.DEVNULL)
s = pd.read_csv(str(out) + ".sscore", sep="\t", dtype={"IID": str, "#IID": str})
s.columns = [c.lstrip("#") for c in s.columns]

res, summ = [], []
for pt, c in zip(pts, cols):
    sel = m[m.P <= pt]
    M = len(sel)
    absent = sel[sel.cls == "absent"]
    failed = sel[sel.cls == "failed"]
    const = (absent.BETA * absent.A1.eq(absent.ref).astype(float) * 2).sum() + (failed.BETA * 2 * failed.fA1).sum()
    sumcol = f"{c}_SUM" if f"{c}_SUM" in s.columns else [x for x in s.columns if x.startswith(c) and x.endswith("SUM")][0]
    raw = (s[sumcol] + const) / M   # PRSice avg divides by the number of SNPs, not 2M
    res.append(pd.DataFrame({"IID": s.IID, "Pt": pt, "raw": raw}))
    summ.append(dict(Pt=pt, M=M, genotyped=int((sel.cls == "genotyped").sum()), absent_homref=len(absent),
                     failed_imputed=len(failed)))
r = pd.concat(res)
r.to_csv(str(out) + ".scores.tsv", sep="\t", index=False, float_format="%.10g")
sm = pd.DataFrame(summ)
sm.to_csv(str(out) + ".snp_classes.tsv", sep="\t", index=False)
print(f"weights: {len(w):,} SNPs at P <= {max(pts):g}; not in the cohort (dropped): {n_lost:,}")
print(sm.to_string(index=False))
