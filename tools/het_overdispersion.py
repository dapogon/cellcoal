#!/usr/bin/env python3
"""Allelic imbalance of single-cell data at heterozygous sites: beta-binomial overdispersion (rho) of the allele counts.

For every cell and heterozygous site with n >= MIN_DEPTH reads of the two alleles (k of them of the alternative allele) the counts are compared
with a fair binomial: E[(k - n/2)^2] = n/4 * (1 + (n - 1) * rho), so rho = (S - sum n/4) / sum n(n-1)/4 with S = sum (k - n/2)^2
(a moment estimator for a Beta(a, a) allele fraction, rho = 1 / (2a + 1) = 4 Var(fraction); rho = 0 is a binomial, 0.1 an SD of the allele fraction of about 0.16
besides the sampling noise). Sites where an allele is lost (allele fraction below DROPOUT or above 1 - DROPOUT) are not used for rho and are reported as 'dropout-like'.

Two inputs:
  CellCoal VCF with read counts (-C) and germline SNPs (-c):  het_overdispersion.py vcf RESULTS/vcf
        (the germline sites are the ones with INFO/GERMLINE; their alternative allele is the non-reference allele with most reads)
  Table of counts, tab separated, optionally gzipped, one line per cell and site: sample, position, reads of REF, reads of ALT, (other reads)
        het_overdispersion.py counts counts.tsv.gz
Real data: allele counts at the heterozygous sites of a truth set (for NA12878, GIAB HG001 v4.2.1; the cesga-box job hetvaf_counts makes that table
with samtools mpileup). The values used to calibrate `--wga pta` are in data/wga/pta_uniformity.md."""
import sys, gzip, math, re, statistics as st, collections

MIN_DEPTH = 10
DROPOUT = 0.03

def from_vcf(path, minn=MIN_DEPTH):
    per = collections.defaultdict(list); H = None
    for l in open(path):
        if l.startswith("#CHROM"):
            H = l.rstrip("\n").split("\t"); continue
        if l.startswith("#") or H is None or l.count("\t") < 9:
            continue
        q = l.rstrip("\n").split("\t")
        if "GERMLINE" not in q[7]:
            continue
        irc = q[8].split(":").index("RC"); ref = "ACGT".index(q[3]); rcs = {}
        for ci in range(9, len(H)):
            if re.match(r"^(cell|tumcell|tumor|healthy|healthycell)\d{4}$", H[ci]):          # the cells (not the outgroup cell, nor the bulk samples)
                rcs[H[ci]] = [int(x) for x in q[ci].split(":")[irc].split(",")]
        tot = [sum(v[a] for v in rcs.values()) for a in range(4)]
        alt = max((a for a in range(4) if a != ref), key=lambda a: tot[a])      # ALT can list error alleles first
        for c, rc in rcs.items():
            n = rc[ref] + rc[alt]
            if n >= minn:
                per[c].append((rc[alt], n))
    return per

def from_counts(path, minn=MIN_DEPTH):
    per = collections.defaultdict(list)
    for l in (gzip.open(path, "rt") if path.endswith(".gz") else open(path)):
        q = l.rstrip("\n").split("\t")
        nr, na = int(q[2]), int(q[3]); n = nr + na
        if n >= minn:
            per[q[0]].append((na, n))
    return per

def rho_mom(obs, lo=DROPOUT):
    o = [(k, n) for k, n in obs if lo <= k / n <= 1 - lo]
    S = sum((k - n / 2) ** 2 for k, n in o); A = sum(n / 4 for k, n in o); B = sum(n * (n - 1) / 4 for k, n in o)
    return (S - A) / B, len(o), len(obs)

if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("vcf", "counts"):
        sys.exit(__doc__)
    per = (from_vcf if sys.argv[1] == "vcf" else from_counts)(sys.argv[2])
    rows = []
    print("%-20s %6s %8s %12s %9s" % ("cell", "sites", "rho", "dropout-like", "sd(AF)"))
    for c in sorted(per):
        r, m, t = rho_mom(per[c])
        sd = math.sqrt(sum((k / n - 0.5) ** 2 for k, n in per[c] if DROPOUT <= k / n <= 1 - DROPOUT) / m)
        rows.append((r, 1 - m / t)); print("%-20s %6d %8.3f %12.3f %9.3f" % (c, t, r, 1 - m / t, sd))
    if len(rows) > 1:
        print("median rho %.3f (min %.3f, max %.3f); median dropout-like %.3f" % (st.median(r for r, d in rows), min(r for r, d in rows), max(r for r, d in rows), st.median(d for r, d in rows)))
