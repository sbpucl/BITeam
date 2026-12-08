#!/usr/bin/env python3
"""Family ancestry table and a PC1/PC2 plot over the 1KG reference and the case cohort.
Usage: ancestry_report.py STEP4_DIR SAMPLE_MAP COHORT_ASSIGNMENTS"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

D = Path(sys.argv[1])
smap = pd.read_csv(sys.argv[2], sep="\t", dtype=str).fillna("")
coh = pd.read_csv(sys.argv[3], sep="\t", dtype={"IID": str})
a = pd.read_csv(D / "ancestry_ancestry_assignments.tsv", sep="\t", dtype={"IID": str})
t = smap[smap.vcf_id != ""].merge(a[["IID", "AFR", "AMR", "EAS", "EUR", "SAS", "PC1", "PC2", "MaxProb", "AncestryGEL"]],
                                  left_on="vcf_id", right_on="IID", how="inner")
t["ancestry_cohort_run"] = t.sample_id.map(coh.set_index("IID").AncestryGEL)
t["family_ancestry_consistent"] = t.groupby("family").AncestryGEL.transform(lambda s: "yes" if s.nunique() == 1 else "MIXED")
cols = ["family", "relation", "vcf_id", "sample_id", "AncestryGEL", "EUR", "MaxProb", "ancestry_cohort_run",
        "family_ancestry_consistent"]
t[cols + ["PC1", "PC2"]].sort_values(["family", "relation"]).to_csv(D / "family_ancestry.tsv", sep="\t", index=False)
print(t[cols].sort_values(["family", "relation"]).to_string(index=False))
chk = t[t.ancestry_cohort_run.notna() & (t.ancestry_cohort_run != t.AncestryGEL)]
print(f"\nProbands whose call here differs from their cohort call: {len(chk)}")
print(f"EUR (P >= 0.8): {(t.AncestryGEL == 'EUR').sum()} of {len(t)}; families with mixed calls: "
      f"{t.loc[t.family_ancestry_consistent == 'MIXED', 'family'].nunique()}")

allpcs = pd.read_csv(D / "_all_pcs.tsv", sep="\t")
ref = allpcs[allpcs.source == "reference_1KGP3"].merge(pd.read_csv(D / "1kg_labels.tsv", sep="\t"), on="IID")
fig, ax = plt.subplots(figsize=(7, 6))
cols_pop = {"AFR": "#E69F00", "AMR": "#CC79A7", "EAS": "#009E73", "EUR": "#0072B2", "SAS": "#D55E00"}
for p, g in ref.groupby("SuperPop"):
    ax.scatter(g.PC1, g.PC2, s=6, alpha=0.25, color=cols_pop.get(p, "grey"), label=f"1KG {p}")
ax.scatter(coh.PC1, coh.PC2, s=8, color="lightgrey", edgecolor="grey", lw=0.3, label="case cohort")
pr, rel = t[t.role == "Proband"], t[t.role == "Relative"]
ax.scatter(rel.PC1, rel.PC2, s=40, marker="^", color="black", label="relatives")
ax.scatter(pr.PC1, pr.PC2, s=40, marker="o", facecolor="white", edgecolor="#332288", lw=1.5, label="probands")
ax.set_xlabel("PC1"); ax.set_ylabel("PC2"); ax.legend(fontsize=7, markerscale=1.5, frameon=False)
ax.set_title("Families projected onto the 1KG PCs")
fig.tight_layout(); fig.savefig(D / "family_ancestry_PC1_PC2.png", dpi=200)
print(f"Plot: {D / 'family_ancestry_PC1_PC2.png'}")
