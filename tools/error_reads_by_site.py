#!/usr/bin/env python3
"""error_reads_by_site.py: rate of error reads in the cells that do not carry a mutation, by the mutation status of the site.

It reads a VCF written with --vcf-all-sites (plain or .gz) that has the fields RC and TG (for example --vcf-fields GT:DP:RC:TG),
and for every site and every tumor cell that has no non-reference allele (TG) and has reads, it looks at the bases that are neither
the reference nor an allele of any cell at that site (the "third" bases).  For each class of site it writes the fraction of
cell-bases with at least one read, and the number of such reads per 1000 reads.

Classes: no mutation (no cell has a non-reference allele), 1-2 carriers, 3 or more carriers.

Usage:
  cellcoal -n1 -s100 -l25000 -j20000 -e1000 -g1e-4 -C10 --wga pta --vcf-all-sites --vcf-fields GT:DP:RC:TG -o run
  python3 tools/error_reads_by_site.py run/vcf [--cells-prefix tumor]
"""
import argparse
import gzip
import sys

BASES = "ACGT"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("vcf", help="VCF written with --vcf-all-sites (plain or gz)")
    ap.add_argument("--cells-prefix", default="tumor", help="only the samples whose name starts with this are used (default tumor)")
    args = ap.parse_args()

    opener = gzip.open if args.vcf.endswith(".gz") else open
    names = []
    use = []
    # class -> [cell-bases, cell-bases with >= 1 read, third-base reads, reads of the cells]
    acc = {"no mutation": [0, 0, 0, 0], "1-2 carriers": [0, 0, 0, 0], "3 or more carriers": [0, 0, 0, 0]}
    nsites = 0
    with opener(args.vcf, "rt") as f:
        for line in f:
            if line.startswith("##"):
                continue
            p = line.rstrip("\n").split("\t")
            if line.startswith("#CHROM"):
                names = p[9:]
                use = [i for i, n in enumerate(names) if n.startswith(args.cells_prefix)]
                continue
            if len(p) < 10:
                continue
            fmt = p[8].split(":")
            if "RC" not in fmt or "TG" not in fmt:
                sys.exit("the VCF needs the fields RC and TG (use --vcf-fields GT:DP:RC:TG)")
            irc, itg = fmt.index("RC"), fmt.index("TG")
            ref = BASES.index(p[3])
            cells = []
            derived = set()
            ncar = 0
            for i in use:
                x = p[9 + i].split(":")
                alleles = [BASES.index(a) for a in x[itg].split("|") if a in BASES]
                carrier = any(a != ref for a in alleles)
                derived.update(a for a in alleles if a != ref)
                ncar += carrier
                cells.append((carrier, x[irc]))
            cls = "no mutation" if ncar == 0 else ("1-2 carriers" if ncar < 3 else "3 or more carriers")
            a = acc[cls]
            third = [b for b in range(4) if b != ref and b not in derived]
            for carrier, rc in cells:
                if carrier or rc in (".", ""):
                    continue
                counts = [int(v) for v in rc.split(",")]
                depth = sum(counts)
                if depth == 0:
                    continue
                for b in third:
                    a[0] += 1
                    a[1] += counts[b] > 0
                    a[2] += counts[b]
                    a[3] += depth
            nsites += 1

    print("sites: %d; cells used: %d" % (nsites, len(use)))
    print("%-20s %14s %22s %26s" % ("site class", "cell-bases", "P(>= 1 third-base read)", "third-base reads / 1000 reads"))
    for cls, (n, h, r, d) in acc.items():
        if n:
            print("%-20s %14d %22.5f %26.3f" % (cls, n, h / n, 1000.0 * r / d))


if __name__ == "__main__":
    main()
