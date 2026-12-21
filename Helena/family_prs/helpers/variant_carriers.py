#!/usr/bin/env python3
"""Genotype each proband's variant in all members of the family.
PROBAND_VARIANTS: tab-separated with header sample_id, pos, ref, alt, label (pos empty for CNVs).
Usage: variant_carriers.py PROBAND_VARIANTS REGION_GTS SAMPLE_MAP OUT_DIR"""
import sys
from pathlib import Path

import pandas as pd

var_f, gts_f, smap_f, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
smap = pd.read_csv(smap_f, sep="\t", dtype=str).fillna("")
car = pd.read_csv(var_f, sep="\t", dtype=str).fillna("")

gts = {}
for l in open(gts_f):
    f = l.rstrip("\n").split("\t")
    d = {}
    for x in f[4:]:
        s, v = x.split("=", 1)
        gt, _, ad = v.partition(":")
        d[s] = (gt, ad)
    gts[(int(f[1]), f[2], f[3])] = d


def call(gt):
    g = gt.replace("|", "/")
    if g in ("./.", "."): return "no call"
    return "carrier" if "1" in g.split("/") else "non-carrier"


res = []
for fam, g in smap[smap.in_vcf == "yes"].groupby("family"):
    pr = g[g.role == "Proband"]
    if pr.empty:
        continue
    pr = pr.iloc[0]
    v = car[car.sample_id == pr.sample_id]
    if v.empty:
        res.append(dict(family=fam, proband=pr.sample_id, variant="(proband not in the variant table)",
                        member=pr.vcf_id, relation=pr.relation, metadata=pr.carrier, vcf_call="", AD=""))
        continue
    for _, var in v.iterrows():
        if not var.pos:
            for _, m in g.iterrows():
                res.append(dict(family=fam, proband=pr.sample_id, variant=f"{var.label} (cannot check in VCF)",
                                member=m.vcf_id, relation=m.relation, metadata=m.carrier, vcf_call="CNV", AD=""))
            continue
        lab = var.label or f"{var.pos}:{var.ref}>{var.alt}"
        site = gts.get((int(float(var.pos)), var.ref, var.alt))
        for _, m in g.iterrows():
            if site is None:
                c, ad = "variant not in family VCF", ""
            else:
                gt, ad = site.get(m.vcf_id, (".", ""))
                c = call(gt)
            res.append(dict(family=fam, proband=pr.sample_id, variant=lab, member=m.vcf_id,
                            relation=m.relation, metadata=m.carrier, vcf_call=c, AD=ad))
r = pd.DataFrame(res)
r.to_csv(out / "carrier_status.tsv", sep="\t", index=False)
print(r.to_string(index=False))
bad = r[(r.relation.str.lower().str.contains("proband")) & (r.vcf_call == "non-carrier")]
if len(bad):
    print("\nWARNING: probands that do NOT carry their own listed variant in the family VCF:")
    print(bad.to_string(index=False))
rel = r[~r.relation.str.lower().str.contains("proband")]
print("\nRelatives by VCF call:", rel.vcf_call.value_counts().to_dict())
