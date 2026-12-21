#!/usr/bin/env python3
"""Per-site QC of the family VCF with the case cohort's thresholds: median DP >= 10 and GQ >= 15
(from FORMAT, missing = 0), DP=0 missingness <= 5%, completeness >= 50%, AB ratio >= 0.25
(share of hets not imbalanced at two-sided binomial p < 0.01).
stdin: bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT;%DP;%AD;%GQ]\n'
Usage: site_qc.py STATS_TSV FAIL_BED"""
import math
import statistics
import sys

MIN_MED_DP, MIN_MED_GQ = 10, 15
MISSING_MAX, COMPLETE_MIN, AB_RATIO_MIN, AB_P = 0.05, 0.50, 0.25, 0.01

# exact two-sided binomial thresholds: smallest minor count that is NOT significant
N_MAX = 1000
thresh = [0] * (N_MAX + 1)
for n in range(1, N_MAX + 1):
    cutoff, c, cum = AB_P * (1 << n) / 2.0, 1, 1
    if cum >= cutoff:
        continue
    thresh[n] = n // 2 + 1
    for m in range(1, n // 2 + 1):
        c = c * (n - m + 1) // m
        cum += c
        if cum >= cutoff:
            thresh[n] = m
            break
Z = 2.5758293035489004


def balanced(alt, tot):
    if tot > N_MAX:
        return abs(alt / tot - 0.5) <= Z * 0.5 / math.sqrt(tot)
    return min(alt, tot - alt) >= thresh[tot]


def num(x):
    try:
        return int(x)
    except ValueError:
        return 0


stats = open(sys.argv[1], "w")
bed = open(sys.argv[2], "w")
stats.write("CHROM\tPOS\tREF\tALT\tmed_dp\tmed_gq\tmiss_rate\tcomplete_rate\tn_het\tab_ratio\tfilter\n")
n = {"total": 0, "pass": 0, "dp": 0, "gq": 0, "miss": 0, "comp": 0, "ab": 0}
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    chrom, pos, ref, alt, gts = f[0], f[1], f[2], f[3], f[4:]
    ns = len(gts)
    dps, gqs = [], []
    called = dp0 = het = bal = 0
    for s in gts:
        gt, dp, ad, gq = (s.split(";") + ["."] * 4)[:4]
        d, q = num(dp), num(gq)
        dps.append(d); gqs.append(q)
        if d == 0:
            dp0 += 1
        g = gt.replace("|", "/")
        if g in ("./.", ".", ""):
            continue
        called += 1
        a = g.split("/")
        if len(a) == 2 and a[0] != a[1] and "." not in a and "," in ad and "." not in ad:
            r_, a_ = (num(x) for x in ad.split(",")[:2])
            if r_ + a_ > 0:
                het += 1
                bal += balanced(a_, r_ + a_)
    med_dp, med_gq = statistics.median(dps), statistics.median(gqs)
    miss, comp = dp0 / ns, called / ns
    abr = bal / het if het else 1.0
    fr = []
    if med_dp < MIN_MED_DP: fr.append("dp")
    if med_gq < MIN_MED_GQ: fr.append("gq")
    if miss > MISSING_MAX: fr.append("miss")
    if comp < COMPLETE_MIN: fr.append("comp")
    if het and abr < AB_RATIO_MIN: fr.append("ab")
    n["total"] += 1
    for k in fr:
        n[k] += 1
    if fr:
        bed.write(f"{chrom}\t{int(pos) - 1}\t{pos}\n")
    else:
        n["pass"] += 1
    stats.write(f"{chrom}\t{pos}\t{ref}\t{alt}\t{med_dp}\t{med_gq}\t{miss:.4f}\t{comp:.4f}\t{het}\t{abr:.4f}\t"
                f"{'PASS' if not fr else ','.join(fr)}\n")
stats.close(); bed.close()
print(f"sites {n['total']:,} | PASS {n['pass']:,} | fail medDP {n['dp']:,}, medGQ {n['gq']:,}, "
      f"DP0-missing {n['miss']:,}, completeness {n['comp']:,}, AB {n['ab']:,}", file=sys.stderr)
