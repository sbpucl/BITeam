#!/usr/bin/env python3
"""Per-sample QC table and relationship check for the family samples.
Usage: sample_qc_report.py STEP2_DIR SAMPLE_MAP"""
import sys
from pathlib import Path

import pandas as pd

D, smap = Path(sys.argv[1]), pd.read_csv(sys.argv[2], sep="\t", dtype=str).fillna("")
smap = smap[smap.vcf_id != ""].set_index("vcf_id")


def read_plink(f):
    df = pd.read_csv(f, sep=r"\s+", dtype=str)
    df.columns = [c.lstrip("#") for c in df.columns]
    for c in df.columns:
        if "ID" not in c:
            df[c] = pd.to_numeric(df[c])
    return df


miss = read_plink(D / "fam.smiss")[["IID", "F_MISS"]]
het_f, het_r = read_plink(D / "het_fam.het"), read_plink(D / "het_cohort.het")
m, sd = het_r.F.mean(), het_r.F.std(ddof=0)
psc = [l.rstrip("\n").split("\t") for l in open(D / "bcftools_stats.txt") if l.startswith("PSC\t")]
titv = pd.DataFrame({"IID": [p[2] for p in psc],
                     "titv": [int(p[6]) / int(p[7]) if int(p[7]) else float("nan") for p in psc]})
t = miss.merge(het_f[["IID", "F"]], on="IID").merge(titv, on="IID", how="left")
t["call_rate"] = 1 - t.F_MISS
t["F_z_vs_cohort"] = (t.F - m) / sd
t["family"] = t.IID.map(smap.family)
t["relation"] = t.IID.map(smap.relation)
flags = []
for _, r in t.iterrows():
    f = []
    if r.call_rate < 0.99: f.append("call rate < 99%")
    if abs(r.F_z_vs_cohort) > 3: f.append("het F outside cohort mean +/- 3 SD")
    if abs(r.titv / t.titv.median() - 1) > 0.05: f.append("Ti/Tv >5% from the family median")
    flags.append("; ".join(f) or "OK")
t["flag"] = flags
t = t[["family", "relation", "IID", "call_rate", "F", "F_z_vs_cohort", "titv", "flag"]].sort_values(["family", "IID"])
t.to_csv(D / "sample_qc_table.tsv", sep="\t", index=False, float_format="%.4f")
print("Ti/Tv is on the QC'd sites with AT/GC removed, so it is higher than a genome-wide value; "
      "only differences between samples matter.")
print(f"Case cohort het F on the same SNPs: mean {m:.4f}, SD {sd:.4f} (flag outside {m - 3*sd:.4f} to {m + 3*sd:.4f})")
print(t.to_string(index=False, float_format=lambda x: f"{x:.4f}"))

k = read_plink(D / "king.kin0")
k["ibs0_frac"] = k.IBS0 / k.NSNP


def degree(kin, ibs0):
    if kin > 0.354: return "duplicate/MZ"
    if kin > 0.177: return "1st (PO)" if ibs0 < 0.002 else "1st (FS)"
    if kin > 0.0884: return "2nd"
    if kin > 0.0442: return "3rd"
    return "unrelated"


def rel_class(r):
    r = r.lower()
    if r in ("mother", "father") or r.startswith(("trio relative", "duo relative")): return "parent"
    if r in ("brother", "sister"): return "sib"
    if r == "twin": return "twin"
    if "grand" in r or "2nd degree" in r: return "2nd"
    if r.startswith("proband") or r.endswith("proband"): return "proband"
    return "other"


def expected(a, b):
    ca, cb = rel_class(smap.relation[a]), rel_class(smap.relation[b])
    pair = {ca, cb}
    if "proband" in pair:
        o = (pair - {"proband"} or {"proband"}).pop()
        return {"parent": "1st (PO)", "sib": "1st (FS)", "twin": "duplicate/MZ or 1st (FS)",
                "2nd": "2nd"}.get(o, "?")
    ra, rb = smap.relation[a].lower(), smap.relation[b].lower()
    if ra.startswith("trio relative") and rb.startswith("trio relative"): return "unrelated"
    if pair == {"parent", "sib"}: return "1st (PO)"
    if pair == {"parent", "2nd"}:
        gp, par = (ra, rb) if ca == "2nd" else (rb, ra)
        if ("paternal" in gp and par == "father") or ("maternal" in gp and par == "mother"):
            return "1st (PO)"
    return "?"


rows = []
for _, r in k.iterrows():
    a, b = r.IID1, r.IID2
    if a not in smap.index or b not in smap.index:
        continue
    obs = degree(r.KINSHIP, r.ibs0_frac)
    if smap.family[a] == smap.family[b]:
        exp = expected(a, b)
        ok = exp == "?" or obs in exp.split(" or ")
        rows.append(dict(scope="within family", family=smap.family[a], sample1=a, rel1=smap.relation[a],
                         sample2=b, rel2=smap.relation[b], kinship=r.KINSHIP, ibs0=r.ibs0_frac,
                         observed=obs, expected=exp, status="OK" if ok else "CHECK"))
    elif r.KINSHIP > 0.0442:
        rows.append(dict(scope="BETWEEN families", family=f"{smap.family[a]} / {smap.family[b]}", sample1=a,
                         rel1=smap.relation[a], sample2=b, rel2=smap.relation[b], kinship=r.KINSHIP,
                         ibs0=r.ibs0_frac, observed=obs, expected="unrelated", status="CHECK"))
rel = pd.DataFrame(rows, columns=["scope", "family", "sample1", "rel1", "sample2", "rel2", "kinship", "ibs0",
                                  "observed", "expected", "status"]).sort_values(["scope", "family"], ascending=[False, True])
rel.to_csv(D / "relationship_check.tsv", sep="\t", index=False, float_format="%.4f")
print("\nRelationship check (KING-robust kinship; PO = parent-offspring, FS = full sibs):")
print(rel.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
n_bad = (rel.status == "CHECK").sum()
print(f"\n{n_bad} pair(s) to check." if n_bad else "\nAll recorded relations confirmed; no relatedness between families.")
