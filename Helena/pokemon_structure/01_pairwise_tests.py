#!/usr/bin/env python3
"""POKEMON on the protein structure: new case groups are added to the bundle's groups and controls,
allele counts are recounted over all case alleles, and every pair of groups is tested with and without
frequency weighting. Usage: source config.sh && python 01_pairwise_tests.py"""
import os
import sys
import warnings

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "helpers"))
import common as C

sys.path.insert(0, os.path.join(C.BUNDLE, "POKEMON"))
from POKEMON import PokemonAssociation
from VCT import VCT
from extract_filter_df import extract_filter_df

warnings.filterwarnings("ignore")
cols = ["locus", "alleles", "AC_alt", "gene_symbol", "hgvsp", "carrier", "MPC",
        "aa1", "aa2", "uniprot", "uniprot_pos", "cc", "chain", "x", "y", "z"]
aa1to3 = dict(A="Ala", R="Arg", N="Asn", D="Asp", C="Cys", Q="Gln", E="Glu", G="Gly", H="His", I="Ile",
              L="Leu", K="Lys", M="Met", F="Phe", P="Pro", S="Ser", T="Thr", W="Trp", Y="Tyr", V="Val")

atom = pd.read_csv(C.ATOM_MAP, sep="\t")
chain = atom[atom.chain == C.CHAIN].set_index("uniprot_pos")
aa_by_pos = chain["Amino acid"].to_dict()


def build_table(src):
    """One row per allele in the bundle's table format; positions not resolved in the structure are dropped."""
    keep = src[src.uniprot_position.isin(aa_by_pos)].reset_index(drop=True)
    bad = keep[[aa_by_pos[p] != a for p, a in zip(keep.uniprot_position, keep.ref_aa)]]
    assert bad.empty, f"reference amino acid does not match the structure:\n{bad}"
    rows = []
    for _, r in keep.iterrows():
        pos = int(r.uniprot_position)
        hgvsp = f"{C.ENSP}:p.{aa1to3[r.ref_aa]}{pos}{aa1to3[r.alt_aa]}"
        hit = chain.loc[pos]
        # MPC is not used here; 5 passes the min_MPC filter
        rows.append({"locus": hgvsp, "alleles": [r.ref_aa, r.alt_aa], "AC_alt": 1, "gene_symbol": C.GENE,
                     "hgvsp": hgvsp, "carrier": str(r.PatientID), "MPC": 5, "aa1": r.ref_aa, "aa2": r.alt_aa,
                     "uniprot": C.UNIPROT, "uniprot_pos": pos, "cc": 1, "chain": C.CHAIN,
                     "x": hit.x, "y": hit.y, "z": hit.z})
    return pd.DataFrame(rows)[cols], len(src) - len(keep)


new = {}
for g in C.NEW_GROUPS:
    new[g], n_out = build_table(C.variants(g))
    print(f"{g}: {len(new[g])} variants mapped, {n_out} outside the resolved structure")

controls = pd.read_csv(C.table(C.CONTROLS_FROM), sep="\t")
controls = controls[controls.cc == 0]
tables = {name: pd.read_csv(C.table(name), sep="\t") for name in C.BUNDLE_GROUPS + [C.AC_FROM]}
for g, df in new.items():
    tables[g] = pd.concat([df, controls], ignore_index=True)[cols]

ac_src = tables[C.AC_FROM].drop_duplicates(subset=["locus", "alleles"])
ac_by_hgvsp = pd.concat([ac_src] + list(new.values()), ignore_index=True).groupby("hgvsp")["AC_alt"].sum().to_dict()
for name, df in tables.items():
    df = df.copy()
    df["AC_alt"] = df["hgvsp"].map(ac_by_hgvsp)
    df.to_csv(C.table(name, updated=True), sep="\t", index=False)
    tables[name] = df

groups = list(C.NEW_GROUPS) + C.BUNDLE_GROUPS
for i, a in enumerate(groups):
    for b in groups[i + 1:]:
        x = tables[a].query("cc == 1").copy()
        y = tables[b].query("cc == 1").copy()
        x["cc"], y["cc"] = 1, 0
        pd.concat([x, y], ignore_index=True)[cols].to_csv(C.table(f"{a}vs{b}", updated=True), sep="\t", index=False)

ind_list = C.individuals()
PARAMS = dict(min_variants=2, min_cases=3, min_controls=3, min_MPC=0.0, sep_mode="pdb", SNV_mix_thres=2)


def run(fname, pk):
    """P value and the numbers of cases and controls tested for one comparison file."""
    dd = extract_filter_df(fname, ind_list=ind_list, common_level=C.AC_THRESHOLD, min_MPC=PARAMS["min_MPC"],
                           sep_mode=PARAMS["sep_mode"], SNV_mix_thres=PARAMS["SNV_mix_thres"])
    for protein, df in dd.items():
        if len(df) == 0 or len(pk.calculate_SNV_frequency_dict(df)) < PARAMS["min_variants"]:
            continue
        pheno = pk.calculate_pheno_dict(df)
        u, c = np.unique(np.array(list(pheno.values())), return_counts=True)
        cd = dict(zip(u, c))
        if len(cd) <= 1 or cd.get(0, 0) < PARAMS["min_controls"] or cd.get(1, 0) < PARAMS["min_cases"]:
            continue
        carriers, loci, snv, ind = pk.calculate_ind_similarity(df)
        ph = np.array([pheno[k] for k in carriers])
        vct = VCT(is_binary=True, phenotypes=ph, covariates=None, ind_similarity_matrix=ind)
        return vct.davies(), int(cd.get(1, 0)), int(cd.get(0, 0))
    return np.nan, 0, 0


labels = ["Control"] + [C.label(g) for g in groups]
long_rows = []


def build_matrix(no_freq):
    pk = PokemonAssociation(t=14, beta_a=1, beta_b=25, alpha=0.5, use_BLOSUM62=True, no_frequency=no_freq)
    M = pd.DataFrame(np.nan, index=labels, columns=labels)
    tag = "frequency OFF" if no_freq else "frequency ON"
    for g in groups:
        v, n1, n0 = run(C.table(g, updated=True), pk)
        M.loc["Control", C.label(g)] = M.loc[C.label(g), "Control"] = v
        long_rows.append((tag, C.label(g), "Control", n1, n0, v))
    for i, a in enumerate(groups):
        for b in groups[i + 1:]:
            v, n1, n0 = run(C.table(f"{a}vs{b}", updated=True), pk)
            M.loc[C.label(a), C.label(b)] = M.loc[C.label(b), C.label(a)] = v
            long_rows.append((tag, C.label(a), C.label(b), n1, n0, v))
    return M


bounds = [0, 0.001, 0.01, 0.05, 0.1, 0.5, 1.0]
cmap = ListedColormap(["#67000d", "#cb181d", "#fb6a4a", "#fc9272", "#fcbba1", "#fff5f0"])
cmap.set_bad("white")
norm = BoundaryNorm(bounds, cmap.N)


def heat(ax, M, title):
    A = M.values.astype(float)
    im = ax.imshow(np.ma.masked_invalid(A), cmap=cmap, norm=norm, aspect="equal")
    ax.set_xticks(range(len(labels)))
    ax.set_yticks(range(len(labels)))
    ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=8)
    ax.set_yticklabels(labels, fontsize=8)
    for i in range(len(labels)):
        for j in range(len(labels)):
            if not np.isnan(A[i, j]):
                txt = f"{A[i, j]:.3f}" if A[i, j] >= 0.001 else f"{A[i, j]:.0e}"
                ax.text(j, i, txt, ha="center", va="center", fontsize=6.5, color="white" if A[i, j] < 0.01 else "black")
    ax.set_title(title, fontsize=9)
    return im


mats = {}
fig, axes = plt.subplots(1, 2, figsize=(12.5, 6))
for ax, (no_freq, lbl) in zip(axes, [(False, "frequency ON"), (True, "frequency OFF")]):
    mats[lbl] = build_matrix(no_freq)
    im = heat(ax, mats[lbl], lbl)
fig.suptitle(f"POKEMON on {C.GENE} ({C.PDB_ID}): pairwise P values", fontsize=12, y=1.02)
cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.04, boundaries=bounds, ticks=bounds)
cb.set_label("P value")
fig.savefig(os.path.join(C.OUT, "pairwise_pvalue_grid.png"), dpi=150, bbox_inches="tight")

res = pd.DataFrame(long_rows, columns=["weighting", "group_1 (cc=1)", "group_2 (cc=0)", "n_1_tested", "n_2_tested", "P"])
res.to_csv(os.path.join(C.OUT, "pokemon_pvalues.tsv"), sep="\t", index=False)
for lbl, M in mats.items():
    print(f"\n{lbl}\n" + M.to_string(float_format=lambda v: f"{v:.3g}"))
print(f"\nwrote pokemon_pvalues.tsv and pairwise_pvalue_grid.png in {C.OUT}")
