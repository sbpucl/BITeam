#!/usr/bin/env python3
"""Residue labels and PyMOL sessions for the STRUCTURES comparisons, with the same variant filters as the
tests: 1 = residue hit only in the first group, -1 = only in the second (controls for a single group),
0.5 = both. Usage: source config.sh && python 03_structure_labels.py"""
import os
import subprocess
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "helpers"))
import common as C

pdb = os.path.join(C.OUT, f"{C.PDB_ID}.pdb")
if not os.path.exists(pdb):
    url = f"https://files.rcsb.org/download/{C.PDB_ID}.pdb1.gz"
    subprocess.run(["curl", "-sf", "-o", pdb + "1.gz", url], check=True)
    subprocess.run(["gunzip", "-f", pdb + "1.gz"], check=True)
    os.replace(pdb + "1", pdb)

ind_list = set(C.individuals())
atom = pd.read_csv(C.ATOM_MAP, sep="\t")
for name in os.environ.get("STRUCTURES", "").split():
    df = pd.read_csv(C.table(name, updated=True), sep="\t", dtype={"carrier": str})
    df = df.dropna(subset=["aa1", "aa2"])
    df = df[(df.aa1 != df.aa2) & (df.MPC >= 0) & (df.AC_alt < C.AC_THRESHOLD) & df.carrier.isin(ind_list)]
    lab = df[["uniprot", "uniprot_pos", "cc"]].drop_duplicates()
    lab["label"] = lab.cc.map({1: 1, 0: -1})
    m = lab.merge(atom[["uniprot", "uniprot_pos", "chain", "residue_num"]].drop_duplicates(), on=["uniprot", "uniprot_pos"])
    m = m.groupby(["uniprot", "chain", "residue_num"])["label"].sum().reset_index()
    m["label"] = m.label.apply(lambda x: 0.5 if x == 0 else (1 if x > 0 else -1))
    lf = os.path.join(C.OUT, f"{C.PDB_ID}_{name}_labels.tsv")
    m[["chain", "residue_num", "label"]].to_csv(lf, sep="\t", index=False, header=False)
    pse = os.path.join(C.OUT, f"{name}_{C.POP}.pse")
    subprocess.run([sys.executable, os.path.join(C.BUNDLE, "color_pdb_2.py"), "-pdb", pdb, "-res", lf,
                    "-cmap", "RdBu_r", "-out", pse], check=True)
    print(name, "residues:", m.label.value_counts().to_dict(), "->", pse)
