#!/usr/bin/env python3
"""Rebuild the PRSice clumped SNP list locally: match the base GWAS to the cohort SNPs by chr, pos and
allele pair, drop the extended MHC (chr6:25,726,063-33,400,644), clump with PRSice defaults
(r2 0.1, 250 kb, p1 = p2 = 1) on the EUR LD panel, and write weights in the format score.py reads.
Usage: local_clump.py BASE_FILE COHORT_PREFIX LD_PREFIX OUT_WEIGHTS PLINK"""
import subprocess
import sys

import pandas as pd

base_f, ds_pref, ld_pref, out_f, plink = sys.argv[1:6]
b = pd.read_csv(base_f, sep="\t", dtype={"CHR": str}, usecols=["CHR", "BP", "A1", "A2", "BETA", "P"])
b["CHR"] = b.CHR.str.replace("chr", "", regex=False)
b = b.dropna(subset=["BP", "BETA", "P"])
b["BP"] = b.BP.astype(int)
b["A1"], b["A2"] = b.A1.str.upper(), b.A2.str.upper()
n0 = len(b)

ds = pd.read_csv(f"{ds_pref}.bim", sep="\t", header=None, names=["CHR", "SNP", "cm", "BP", "x1", "x2"],
                 dtype={"CHR": str})
p = ds.SNP.str.split(":", expand=True)
ds["ref"], ds["alt"] = p[2], p[3]
m = b.merge(ds[["CHR", "BP", "SNP", "ref", "alt"]], on=["CHR", "BP"])
m = m[((m.A1 == m.ref) & (m.A2 == m.alt)) | ((m.A1 == m.alt) & (m.A2 == m.ref))]
m = m[~((m.CHR == "6") & (m.BP >= 25726063) & (m.BP <= 33400644))]
m = m.sort_values("P").drop_duplicates("SNP").drop_duplicates(["CHR", "BP"])
print(f"base rows {n0:,} | matched to cohort SNPs (MHC removed) {len(m):,}")

tmp = out_f + ".clump_in"
m[["SNP", "P"]].to_csv(tmp, sep="\t", index=False)
subprocess.run([plink, "--bfile", ld_pref, "--clump", tmp, "--clump-p1", "1", "--clump-p2", "1",
                "--clump-r2", "0.1", "--clump-kb", "250", "--clump-snp-field", "SNP", "--clump-field", "P",
                "--allow-no-sex", "--out", out_f + ".clump"], check=True, stdout=subprocess.DEVNULL)
idx = pd.read_csv(out_f + ".clump.clumped", sep=r"\s+", usecols=["SNP"])
w = m[m.SNP.isin(set(idx.SNP))][["SNP", "CHR", "BP", "A1", "A2", "BETA", "P"]]
w.to_csv(out_f, sep="\t", index=False)
print(f"clumped index SNPs: {len(w):,} | P < 0.05: {(w.P < 0.05).sum():,} | P < 0.5: {(w.P < 0.5).sum():,}")
