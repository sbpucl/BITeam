#!/usr/bin/env python3
"""Find the main analysis threshold for locally clumped weights and write the summary and stats files.
Scores the cohort at the PRSice bar levels and correlates each level with the exported scores of the
cases; the best match is taken as the main analysis threshold. Case mean/SD per level come from the
local scores, and the controls' exported mean is moved to the local scale with the fitted line.
Scores without exported values get P < 0.5.
Usage: match_re.py WEIGHTS_DIR COHORT_PREFIX PRS_EXPORT SCORE_PY PLINK2"""
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

W, coh, exp_f, score_py, plink2 = Path(sys.argv[1]), sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5]
CASE, CONTROL = os.environ.get("EXPORT_CASE", "case"), os.environ.get("EXPORT_CONTROL", "control")
LEVELS = [0.0001, 0.001, 0.01, 0.05, 0.1, 0.5, 1]
exp = pd.read_csv(exp_f, sep="\t", dtype={"IID": str})
for wf in sorted(W.glob("weights_*.tsv")):
    prs = wf.stem.replace("weights_", "")
    col = f"PRS_{prs}"
    out = W / f"_cohort_{prs}"
    subprocess.run(["python3", "-I", score_py, "--bfile", coh, "--cohort", coh, "--weights", str(wf),
                    "--pts", ",".join(map(str, LEVELS)), "--out", str(out), "--plink2", plink2],
                   check=True, stdout=subprocess.DEVNULL)
    sc = pd.read_csv(f"{out}.scores.tsv", sep="\t", dtype={"IID": str})
    nsnp = pd.read_csv(f"{out}.snp_classes.tsv", sep="\t").set_index("Pt").M
    case_ids = exp[exp.cohort == CASE].IID
    best, note = 0.5, "no exported scores: P < 0.5, not checked"
    if col in exp.columns:
        e = exp[["IID", "cohort", col]]
        r = {}
        for pt in LEVELS:
            m = e[e.cohort == CASE].merge(sc[sc.Pt == pt], on="IID")
            r[pt] = np.corrcoef(m[col], m.raw)[0, 1]
        # |r|, because a negative r only means the two scores have opposite signs
        best = max(r, key=lambda k: abs(r[k]))
        m = e[e.cohort == CASE].merge(sc[sc.Pt == best], on="IID")
        slope, icpt = np.polyfit(m[col], m.raw, 1)
        flip = " SIGN OPPOSITE TO THE EXPORTED SCORE, check the A1/A2 orientation;" if r[best] < 0 else ""
        note = (f"main analysis Pt = {best:g} (r = {r[best]:.3f}, slope {slope:.2f});{flip} r by Pt: "
                + ", ".join(f"{k:g}:{v:.2f}" for k, v in r.items()))
        ctl_local = icpt + slope * e[e.cohort == CONTROL][col]
    st = []
    for pt in LEVELS:
        v = sc[(sc.Pt == pt) & sc.IID.isin(case_ids)].raw
        st.append(dict(Pt=f"Pt_{pt:g}", group="case", n=len(v), mean=v.mean(), sd=v.std()))
        if col in exp.columns and pt == best:
            st.append(dict(Pt=f"Pt_{pt:g}", group="control", n=len(ctl_local), mean=ctl_local.mean(),
                           sd=ctl_local.std()))
    pd.DataFrame(st).to_csv(W / f"stats_{prs}.tsv", sep="\t", index=False, float_format="%.10g")
    (W / f"{prs}.summary").write_text("Phenotype\tSet\tThreshold\tNum_SNP\tNote\n"
                                      f"-\tBase\t{best:g}\t{int(nsnp.get(best, 0))}\t{note}\n")
    print(f"{prs:13s} Pt {best:g} ({int(nsnp.get(best, 0)):,} SNPs) | {note}")
