#!/usr/bin/env python3
"""Compare a low-pass VCF against the assembly-based truth VCF at known loci.

Usage: compare_to_truth.py <lowpass_loci.tsv> <label>
  lowpass_loci.tsv produced via:
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT{0}\t[%GT]\t[%DP]\n' -R known_loci.bed lowpass.vcf.gz
Truth is read from truth_loci.tsv (fixed, produced once from the merged hap1/hap2 truth VCF):
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT{0}\t[%GT\t]\n' loci_truth_diploid.vcf.gz
"""
import sys
from collections import defaultdict

LOCI = [
    ("NC091686.1", 36307491, 36308444, "MC1R"),
    ("NC091686.1", 83605556, 83724425, "KIT"),
    ("NC091701.1", 67216074, 67242060, "MSTN"),
    ("NC091705.1", 26086385, 26203671, "ASIP"),
]

def locus_of(chrom, pos):
    pos = int(pos)
    for c, s, e, name in LOCI:
        if chrom == c and s <= pos <= e:
            return name
    return None

def allele_base(idx, ref, alt):
    if idx == '.':
        return ref
    return ref if idx == '0' else alt

def load_truth(path):
    truth = {}
    with open(path) as f:
        for line in f:
            parts = line.rstrip("\n").split("\t")
            chrom, pos, ref, alt, gt1, gt2 = parts[0], parts[1], parts[2], parts[3], parts[4], parts[5]
            a1 = gt1.split("/")[0]
            a2 = gt2.split("/")[0]
            b1 = allele_base(a1, ref, alt)
            b2 = allele_base(a2, ref, alt)
            truth[(chrom, pos)] = tuple(sorted([b1, b2]))
    return truth

def load_lowpass(path):
    lowpass = {}
    with open(path) as f:
        for line in f:
            chrom, pos, ref, alt, gt, dp = line.rstrip("\n").split("\t")
            alleles = gt.replace("|", "/").split("/")
            bases = tuple(sorted(allele_base(a, ref, alt) for a in alleles))
            lowpass[(chrom, pos)] = (bases, dp)
    return lowpass

def main():
    lowpass_path, label = sys.argv[1], sys.argv[2]
    truth = load_truth("truth_loci.tsv")
    lowpass = load_lowpass(lowpass_path)

    stats = defaultdict(lambda: defaultdict(int))
    for key, tbases in truth.items():
        chrom, pos = key
        locus = locus_of(chrom, pos)
        t_het = tbases[0] != tbases[1]
        stats[locus]["truth_total"] += 1
        if key in lowpass:
            lbases, dp = lowpass[key]
            l_het = lbases[0] != lbases[1]
            stats[locus]["called"] += 1
            if tbases == lbases:
                stats[locus]["concordant"] += 1
            elif t_het and not l_het:
                stats[locus]["dropout"] += 1
            elif not t_het and l_het:
                stats[locus]["overcall"] += 1
            else:
                stats[locus]["wrong_allele"] += 1
        else:
            stats[locus]["missed"] += 1

    cols = ["truth_total", "called", "concordant", "dropout", "overcall", "wrong_allele", "missed"]
    print(f"\n=== {label} ===")
    print(f"{'LOCUS':8}" + "".join(f"{c.upper():>13}" for c in cols))
    tot = defaultdict(int)
    for locus in ["MC1R", "KIT", "MSTN", "ASIP"]:
        s = stats[locus]
        print(f"{locus:8}" + "".join(f"{s[c]:>13}" for c in cols))
        for c in cols:
            tot[c] += s[c]
    print(f"{'TOTAL':8}" + "".join(f"{tot[c]:>13}" for c in cols))
    callability = tot["called"] / tot["truth_total"] * 100
    concordance = tot["concordant"] / tot["called"] * 100 if tot["called"] else 0
    dropout_rate = tot["dropout"] / tot["called"] * 100 if tot["called"] else 0
    print(f"\nCallability: {callability:.1f}%  Concordance(of called): {concordance:.1f}%  Dropout(of called): {dropout_rate:.1f}%")

if __name__ == "__main__":
    main()
