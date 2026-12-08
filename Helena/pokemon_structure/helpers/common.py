"""Settings and shared steps for the POKEMON scripts. Values come from the environment (config.sh)."""
import os
import sys

import pandas as pd


def env(name, default=None):
    v = os.environ.get(name, default)
    if v is None or "/path/to/" in v:
        sys.exit(f"set {name} in config.sh and source it first")
    return v


BUNDLE = env("POK_BUNDLE")
DATA = os.path.join(BUNDLE, "data")
ATOM_MAP = env("ATOM_MAP")
OUT = env("OUT")
GENE, UNIPROT, ENSP = env("GENE"), env("UNIPROT"), env("ENSP")
PDB_ID, CHAIN = env("PDB_ID"), env("CHAIN", "A")
POP = env("POP", "eur")
NEW_GROUPS = dict(x.split("=", 1) for x in env("NEW_GROUPS").split())
BUNDLE_GROUPS = env("BUNDLE_GROUPS", "EE GGE NAFE").split()
CONTROLS_FROM, AC_FROM = env("CONTROLS_FROM", "EE"), env("AC_FROM", "EPI")
LABELS = dict(x.split("=", 1) for x in env("LABELS", "").split(";") if x)
AC_THRESHOLD = 10
os.makedirs(OUT, exist_ok=True)


def label(name):
    return LABELS.get(name, name)


def table(name, updated=False):
    if updated:
        return os.path.join(OUT, f"12_postQC_table.mis_all_{name}.{PDB_ID}_coordinate_mapped_ACupdated.tsv")
    return os.path.join(DATA, f"12_postQC_table.mis_all_{name}.{PDB_ID}_coordinate_mapped.tsv")


def variants(name):
    return pd.read_csv(NEW_GROUPS[name], sep="\t", dtype={"PatientID": str})


def individuals():
    """Samples kept in the tests: the bundle's population file plus the new groups, EUR only if POP=eur."""
    cov = pd.read_csv(os.path.join(DATA, "population.tsv"), sep="\t", dtype={"sample": "string"})
    ids = (cov[cov["pop"] == "eur"] if POP == "eur" else cov)["sample"].tolist()
    for g in NEW_GROUPS:
        v = variants(g)
        ids += (v[v.EUR == "Yes"] if POP == "eur" else v).PatientID.tolist()
    return ids
