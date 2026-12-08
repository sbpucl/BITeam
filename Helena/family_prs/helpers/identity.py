#!/usr/bin/env python3
"""Genotype concordance of every family sample against every case-cohort sample.
Usage: identity.py FAM_RAW COHORT_RAW SAMPLE_MAP OUT_DIR"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

fam_raw, coh_raw, smap_f, out = sys.argv[1], sys.argv[2], sys.argv[3], Path(sys.argv[4])
smap = pd.read_csv(smap_f, sep="\t", dtype=str).fillna("")
smap = smap[smap.vcf_id != ""].set_index("vcf_id")


def load(f):
    df = pd.read_csv(f, sep=r"\s+", dtype={"IID": str, "FID": str})
    ids = df.IID.tolist()
    g = df.iloc[:, 6:]
    g.columns = [c.rsplit("_", 1)[0] for c in g.columns]
    return ids, g


fi, fg = load(fam_raw)
ci, cg = load(coh_raw)
snps = [s for s in fg.columns if s in set(cg.columns)]
F = fg[snps].to_numpy(dtype=float)
G = cg[snps].to_numpy(dtype=float)
print(f"Shared SNPs: {len(snps):,} | family samples: {len(fi)} | cohort samples: {len(ci)}")

fo, go = ~np.isnan(F), ~np.isnan(G)
Fz, Gz = np.nan_to_num(F, nan=-9), np.nan_to_num(G, nan=-9)
rows = []
for i, s in enumerate(fi):
    both = fo[i] & go
    conc = ((Fz[i] == Gz) & both).sum(1) / np.maximum(both.sum(1), 1)
    order = np.argsort(-conc)
    best, second = order[0], order[1]
    sid = smap.sample_id.get(s, "")
    in_coh = sid in ci
    own = conc[ci.index(sid)] if in_coh else np.nan
    if in_coh:
        status = "OK" if ci[best] == sid and own > 0.98 else "CHECK: does not match its cohort record"
    else:
        fam_pr = smap[(smap.family == smap.family.get(s)) & (smap.role == "Proband")].sample_id
        if conc[best] < 0.98:
            status = "OK (not in cohort)"
        elif "twin" in smap.relation.get(s, "").lower() and ci[best] in set(fam_pr):
            status = "OK (identical to the proband: MZ twin)"
        else:
            status = f"CHECK: matches cohort sample {ci[best]}"
    rows.append(dict(family=smap.family.get(s, "?"), relation=smap.relation.get(s, "?"), vcf_id=s,
                     sample_id=sid, in_cohort="yes" if in_coh else "no", conc_with_own_record=own,
                     best_match=ci[best], best_conc=conc[best], second_match=ci[second],
                     second_conc=conc[second], n_snps=int(both[best].sum()), status=status))
r = pd.DataFrame(rows).sort_values(["family", "relation"])
r.to_csv(out / "identity_vs_cohort.tsv", sep="\t", index=False, float_format="%.4f")
print(r.to_string(index=False, float_format=lambda x: f"{x:.4f}"))
own = r.conc_with_own_record.dropna()
if len(own):
    print(f"\nSamples called in both runs: {len(own)}, concordance with their cohort genotypes "
          f"median {own.median():.4f} (min {own.min():.4f}). Above ~0.99 means the two runs agree.")
n_bad = r.status.str.startswith("CHECK").sum()
print(f"{n_bad} sample(s) to check." if n_bad else "All identities confirmed.")
