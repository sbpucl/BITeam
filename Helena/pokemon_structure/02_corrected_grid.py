#!/usr/bin/env python3
"""Bonferroni-corrected P grid from 01_pairwise_tests.py, each pair shown once, with the GRID_EXCLUDE
groups left out. The correction counts the comparisons that remain.
Usage: source config.sh && python 02_corrected_grid.py"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "helpers"))
import common as C

excl = {C.label(g) for g in os.environ.get("GRID_EXCLUDE", "").split()}
t = pd.read_csv(os.path.join(C.OUT, "pokemon_pvalues.tsv"), sep="\t")
t.columns = ["weighting", "g1", "g2", "n1", "n2", "P"]
t = t[~t.g1.isin(excl) & ~t.g2.isin(excl)].copy()
ncomp = t.groupby("weighting").size().max()
t["Pc"] = (t.P * ncomp).clip(upper=1)
t.to_csv(os.path.join(C.OUT, f"pokemon_pvalues_bonferroni{ncomp}.tsv"), sep="\t", index=False)

order = ["Control"] + [g for g in dict.fromkeys(t.g1) if g != "Control"]
bounds = [0, 0.001, 0.01, 0.05, 0.1, 0.5, 1.0001]
cmap = ListedColormap(["#67000D", "#CB181D", "#FB6A4A", "#FCBBA1", "#FEE0D2", "#FFF5F0"])
norm = BoundaryNorm(bounds, cmap.N)
n = len(order)
rows, cols = order[:-1], order[1:]
fig, axes = plt.subplots(1, 2, figsize=(13, 5.2), gridspec_kw={"wspace": 0.55})
for ax, w, ttl in zip(axes, ["frequency ON", "frequency OFF"], ["Frequency weighting on", "Frequency weighting off"]):
    M = np.full((n - 1, n - 1), np.nan)
    for _, r in t[t.weighting == w].iterrows():
        i, j = sorted((order.index(r.g1), order.index(r.g2)))
        M[i, j - 1] = r.Pc
    ax.imshow(np.ma.masked_invalid(M), cmap=cmap, norm=norm)
    for i in range(n - 1):
        for j in range(n - 1):
            if np.isnan(M[i, j]):
                continue
            v = M[i, j]
            s = ("<0.001" if v < 0.001 else (f"{v:.3f}" if v < 0.1 else (f"{v:.2f}" if v < 1 else "1"))) + ("*" if v < 0.05 else "")
            ax.text(j, i, s, ha="center", va="center", fontsize=11, color="white" if v < 0.01 else "#303030",
                    fontweight="bold" if v < 0.05 else "normal")
    ax.set_xticks(range(n - 1)); ax.set_yticks(range(n - 1))
    ax.xaxis.tick_top()
    ax.set_xticklabels(cols, fontsize=11, rotation=30, ha="left")
    ax.set_yticklabels(rows, fontsize=11)
    ax.set_title(ttl, fontsize=13, fontweight="bold", y=-0.12)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=cmap), ax=axes, shrink=0.8, ticks=[0.001, 0.01, 0.05, 0.1, 0.5, 1])
cb.set_label(f"Bonferroni-corrected P ({ncomp} comparisons)")
fig.savefig(os.path.join(C.OUT, "pvalue_grid_corrected.png"), dpi=220, facecolor="white", bbox_inches="tight")
print(t.to_string(index=False))
