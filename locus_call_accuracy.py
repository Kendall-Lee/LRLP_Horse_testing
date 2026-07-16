#!/usr/bin/env python3
"""For each locus, how well does each depth correctly detect heterozygosity
at truth-heterozygous sites -- i.e. 'would this depth tell you the horse
carries this allele.'"""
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
            lowpass[(chrom, pos)] = bases
    return lowpass

def main():
    truth = load_truth("truth_loci.tsv")
    depth_files = sys.argv[1:]  # pairs: path,label

    het_sites = {k: v for k, v in truth.items() if v[0] != v[1]}

    results = {}
    for arg in depth_files:
        path, label = arg.split(",")
        lp = load_lowpass(path)
        per_locus = defaultdict(lambda: defaultdict(int))
        for key, tbases in het_sites.items():
            locus = locus_of(*key)
            per_locus[locus]["total_het"] += 1
            if key not in lp:
                per_locus[locus]["missed"] += 1
            else:
                lbases = lp[key]
                if lbases[0] != lbases[1]:
                    if lbases == tbases:
                        per_locus[locus]["correctly_het_exact"] += 1
                    else:
                        per_locus[locus]["het_wrong_alleles"] += 1
                else:
                    per_locus[locus]["called_hom_wrong"] += 1
        results[label] = per_locus

    print(f"{'LOCUS':8}{'DEPTH':>10}{'TOTAL_HET':>11}{'DETECTED_HET':>14}{'MISSED_HOM':>12}{'NO_CALL':>10}{'%DETECTED':>11}")
    for locus_name in ["MC1R", "KIT", "MSTN", "ASIP"]:
        for label in results:
            s = results[label][locus_name]
            total = s["total_het"]
            detected = s["correctly_het_exact"] + s["het_wrong_alleles"]  # detected AS het, regardless of exact allele match
            wrong_hom = s["called_hom_wrong"]
            missed = s["missed"]
            pct = detected/total*100 if total else 0
            print(f"{locus_name:8}{label:>10}{total:>11}{detected:>14}{wrong_hom:>12}{missed:>10}{pct:>10.1f}%")

if __name__ == "__main__":
    main()
