#!/usr/bin/env python3
"""Check the sample sheet against the family VCF and write OUT_DIR/sample_map.tsv and
OUT_DIR/keep_vcf_ids.txt (in the VCF and passing alignment QC). Prints every problem found.
Usage: sample_map.py SAMPLE_SHEET VCF_SAMPLES COHORT_FAM PRS_EXPORT OUT_DIR"""
import csv
import sys
from collections import defaultdict
from pathlib import Path

sheet_f, vcf_samples_f, cohort_fam_f, prs_f, out_dir = sys.argv[1:6]
out_dir = Path(out_dir)
COLS = ["family", "role", "relation", "vcf_id", "sample_id", "sex", "bam_qc", "carrier", "affected"]

rows = list(csv.DictReader(open(sheet_f), delimiter="\t"))
missing = [c for c in COLS if c not in rows[0]]
if missing:
    sys.exit(f"sample sheet lacks column(s): {', '.join(missing)}")
vcf_ids = [l.strip() for l in open(vcf_samples_f) if l.strip()]
cohort = {l.split()[1] for l in open(cohort_fam_f)}
prs = {r["IID"] for r in csv.DictReader(open(prs_f), delimiter="\t")} if Path(prs_f).is_file() else set()

problems, people = [], []
for r in rows:
    if r["role"] not in ("Proband", "Relative"):
        continue
    p = {c: (r[c] or "").strip() for c in COLS}
    p["sex"] = p["sex"] if p["sex"] in ("M", "F") else "NA"
    p["note"] = ""
    vid = p["vcf_id"]
    # spreadsheets drop the leading zeros of numeric IDs
    if vid and vid not in vcf_ids:
        z = [v for v in vcf_ids if v.lstrip("0") == vid.lstrip("0")]
        if len(z) == 1:
            p["note"] = f"VCF ID {vid} matched to {z[0]} (leading zero lost)"
            p["vcf_id"] = vid = z[0]
    p["in_vcf"] = "yes" if vid in vcf_ids else "no"
    p["in_cohort"] = "yes" if p["sample_id"] in cohort else "no"
    p["in_prs_export"] = "yes" if p["sample_id"] in prs else "no"
    people.append(p)

listed = [p["vcf_id"] for p in people if p["vcf_id"]]
for v in sorted(set(listed)):
    if listed.count(v) > 1:
        problems.append(f"VCF ID {v} is listed {listed.count(v)} times")
for v in vcf_ids:
    if v not in listed:
        problems.append(f"VCF sample {v} is not in the sample sheet")
for p in people:
    if p["vcf_id"] and p["in_vcf"] == "no":
        problems.append(f"{p['family']} {p['relation']} ({p['vcf_id']}) is listed but not in the VCF")
    if not p["vcf_id"]:
        problems.append(f"{p['family']} {p['relation']} ({p['sample_id']}): no genome in the VCF")
sids = defaultdict(list)
for p in people:
    sids[p["sample_id"]].append(p["family"])
for s, fams in sids.items():
    if len(fams) > 1:
        problems.append(f"sample ID {s} appears in {fams}")

out_dir.mkdir(parents=True, exist_ok=True)
cols = COLS + ["in_vcf", "in_cohort", "in_prs_export", "note"]
with open(out_dir / "sample_map.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for p in people:
        fh.write("\t".join(p[k] for k in cols) + "\n")
keep = [p["vcf_id"] for p in people if p["in_vcf"] == "yes" and p["bam_qc"] == "PASS"]
(out_dir / "keep_vcf_ids.txt").write_text("\n".join(keep) + "\n")

fail = [f"{p['family']} {p['relation']} {p['vcf_id']}" for p in people if p["in_vcf"] == "yes" and p["bam_qc"] != "PASS"]
print(f"listed people: {len(people)} | in VCF: {sum(p['in_vcf'] == 'yes' for p in people)} "
      f"| VCF samples: {len(vcf_ids)} | kept (alignment QC PASS): {len(keep)}")
print("dropped for alignment QC: " + ("; ".join(fail) if fail else "none"))
print(f"in the case cohort: {sum(p['in_cohort'] == 'yes' for p in people)} "
      f"| with exported PRS: {sum(p['in_prs_export'] == 'yes' for p in people)}")
for p in people:
    if p["note"]:
        print("NOTE:", p["family"], p["note"])
print(f"\n{len(problems)} problem(s):" if problems else "\nNo problems found.")
for x in problems:
    print("  -", x)
