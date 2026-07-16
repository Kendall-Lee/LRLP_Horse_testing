#!/usr/bin/env python3
"""Split genome-wide truth-vs-lowpass comparison by truth zygosity (het vs hom-alt)."""
import sys, subprocess
from collections import defaultdict

def first_allele(gt):
    gt = gt.replace('|', '/')
    a = gt.split('/')[0]
    return '0' if a == '.' else a

def main():
    merged_vcf, label = sys.argv[1], sys.argv[2]
    proc = subprocess.Popen(
        ["bcftools", "query", "-f", "%CHROM\t%POS[\t%GT]\n", merged_vcf],
        stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
    )
    stats = defaultdict(lambda: defaultdict(int))  # keyed by 'het' or 'hom'
    for line in proc.stdout:
        parts = line.rstrip('\n').split('\t')
        hap1_gt, hap2_gt, lp_gt = parts[2], parts[3], parts[4]
        a1 = first_allele(hap1_gt)
        a2 = first_allele(hap2_gt)
        truth_het = a1 != a2
        truth_is_altalt = (a1 == a2) and a1 != '0'  # homozygous ALT (both haplotypes carry the alt)
        if not truth_het and not truth_is_altalt:
            continue  # skip 0/0 (not a truth variant site)
        cat = 'het' if truth_het else 'hom_alt'
        truth_set = frozenset([a1, a2])
        stats[cat]['truth_total'] += 1
        if lp_gt.replace('|', '/') == './.':
            stats[cat]['missed'] += 1
            continue
        lp_alleles = [x if x != '.' else '0' for x in lp_gt.replace('|', '/').split('/')]
        lp_set = frozenset(lp_alleles)
        stats[cat]['called'] += 1
        if truth_set == lp_set:
            stats[cat]['concordant'] += 1
        else:
            stats[cat]['wrong'] += 1

    print(f"\n=== {label} ===")
    print(f"{'ZYGOSITY':10}{'TRUTH':>10}{'CALLED':>10}{'CONCORD':>10}{'WRONG':>8}{'MISSED':>8}{'CALLABILITY':>13}{'CONCORDANCE':>13}")
    for cat in ['hom_alt', 'het']:
        s = stats[cat]
        t, c, conc = s['truth_total'], s['called'], s['concordant']
        callability = c/t*100 if t else 0
        concordance = conc/c*100 if c else 0
        print(f"{cat:10}{t:>10,}{c:>10,}{conc:>10,}{s['wrong']:>8,}{s['missed']:>8,}{callability:>12.1f}%{concordance:>12.1f}%")

if __name__ == "__main__":
    main()
