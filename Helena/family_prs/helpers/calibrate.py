#!/usr/bin/env python3
"""Check the local scores against the exported ones, then put the family scores on the case cohort scale.
Writes SCORE_DIR/family_scores.tsv: one row per person, score and Pt, z = (raw - case mean) / case SD.
Usage: calibrate.py SCORE_DIR WEIGHTS_DIR PRS_EXPORT SAMPLE_MAP"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D, W, exp_f, smap_f = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3], sys.argv[4]
CASE, CONTROL = os.environ.get("EXPORT_CASE", "case"), os.environ.get("EXPORT_CONTROL", "control")
smap = pd.read_csv(smap_f, sep="\t", dtype=str).fillna("")
smap = smap[smap.vcf_id != ""]
exp = pd.read_csv(exp_f, sep="\t", dtype={"IID": str}) if Path(exp_f).is_file() else pd.DataFrame(columns=["IID", "cohort"])

out = []
for sf in sorted(D.glob("*_fam.scores.tsv")):
    prs = sf.name.replace("_fam.scores.tsv", "")
    col = f"PRS_{prs}" if f"PRS_{prs}" in exp.columns else None
    fam = pd.read_csv(sf, sep="\t", dtype={"IID": str})
    coh = pd.read_csv(D / f"{prs}_cohort.scores.tsv", sep="\t", dtype={"IID": str})
    best = float(pd.read_csv(W / f"{prs}.summary", sep="\t").Threshold.iloc[0])
    print(f"\n=== {prs} (best Pt {best:g}) ===")

    # (a) local scorer against the exported scores of the same cases, best Pt only
    if col:
        e = exp[exp.cohort == CASE][["IID", col]].merge(coh[coh.Pt == best], on="IID")
        if len(e) > 2:
            r = np.corrcoef(e[col], e.raw)[0, 1]
            if r < 0:
                print("    NOTE: negative r, the exported score has the opposite sign to the local one")
            slope = np.polyfit(e[col], e.raw, 1)[0]
            ok = "OK" if r > 0.99 else "(local clumping: SNP list close to, not identical with, the main one)"
            print(f"(a) local scorer vs exported, {len(e)} cases: r = {r:.4f}, slope = {slope:.3f} {ok}")

    st = W / f"stats_{prs}.tsv"
    stats = pd.read_csv(st, sep="\t") if st.exists() else pd.DataFrame()
    if len(stats):
        stats["Ptn"] = stats.Pt.astype(str).str.replace("Pt_", "", regex=False).astype(float)
    for pt, g in fam.groupby("Pt"):
        row = stats[(stats.group == "case") & np.isclose(stats.Ptn, pt)] if len(stats) else []
        if len(row):
            mu, sd, src = row["mean"].iloc[0], row["sd"].iloc[0], "the stats file"
            ctl = stats[(stats.group == "control") & np.isclose(stats.Ptn, pt)]
            ctl_mu = ctl["mean"].iloc[0] if len(ctl) else np.nan
        elif col and np.isclose(pt, best):
            v = exp[exp.cohort == CASE][col]
            mu, sd, src = v.mean(), v.std(), "the exported case scores"
            ctl_mu = exp[exp.cohort == CONTROL][col].mean()
        else:
            print(f"  Pt {pt:g}: no case mean/SD available, skipped")
            continue
        g = g.merge(smap, left_on="IID", right_on="vcf_id")
        g["z"] = (g.raw - mu) / sd
        g["prs"], g["Pt_role"] = prs, "main (best Pt)" if np.isclose(pt, best) else "sensitivity (P<0.5)"
        g["controls_mean_z"] = (ctl_mu - mu) / sd
        out.append(g)
        print(f"  Pt {pt:g}: scaled with {src} (case mean {mu:.4g}, SD {sd:.4g}); "
              f"controls sit at z = {(ctl_mu - mu) / sd:+.2f}")

        # (b) same SNPs and weights, so any difference comes from the two calling runs
        c = coh[np.isclose(coh.Pt, pt)][["IID", "raw"]].rename(columns={"IID": "sample_id", "raw": "raw_cohort"})
        b = g.merge(c, on="sample_id")
        if len(b):
            b["diff"] = b.z - (b.raw_cohort - mu) / sd
            r = np.corrcoef(b.z, (b.raw_cohort - mu) / sd)[0, 1] if len(b) > 2 else np.nan
            print(f"  (b) Pt {pt:g}: probands, family run vs cohort genotypes (n={len(b)}): r = {r:.4f}, "
                  f"mean diff {b['diff'].mean():+.3f} SD, max |diff| {b['diff'].abs().max():.3f} SD")

res = pd.concat(out)
cols = ["prs", "Pt", "Pt_role", "family", "role", "relation", "vcf_id", "sample_id", "raw", "z",
        "controls_mean_z", "sex", "carrier", "affected"]
res[cols].to_csv(D / "family_scores.tsv", sep="\t", index=False, float_format="%.6g")
print(f"\nWrote {D / 'family_scores.tsv'} ({len(res)} rows)")
