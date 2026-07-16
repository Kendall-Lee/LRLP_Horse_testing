#!/bin/bash
# Usage: compare_genomewide.sh <lowpass.vcf.gz> <label>
set -euo pipefail
source "$HOME/miniconda3/etc/profile.d/conda.sh"; conda activate horse_lrlp
W="$HOME/Horse_LRLP_work"
LOWPASS="$1"
LABEL="$2"
MERGED="$W/results/merged_${LABEL}.vcf.gz"

bcftools merge "$W/truth/truth_genomewide.vcf.gz" "$LOWPASS" -Oz -o "$MERGED" 2>/dev/null
bcftools query -f '%CHROM\t%POS[\t%GT]\n' "$MERGED" 2>/dev/null | python3 -c "
import sys
from collections import defaultdict

def first_allele(gt):
    gt = gt.replace('|','/')
    a = gt.split('/')[0]
    return '0' if a=='.' else a

stats = defaultdict(int)
for line in sys.stdin:
    parts = line.rstrip('\n').split('\t')
    hap1_gt, hap2_gt, lp_gt = parts[2], parts[3], parts[4]
    a1 = first_allele(hap1_gt)
    a2 = first_allele(hap2_gt)
    truth_set = frozenset([a1,a2])
    truth_het = a1 != a2
    stats['truth_total'] += 1
    if lp_gt.replace('|','/') == './.':
        stats['missed'] += 1
        continue
    lp_alleles = [x if x!='.' else '0' for x in lp_gt.replace('|','/').split('/')]
    lp_set = frozenset(lp_alleles)
    lp_het = lp_alleles[0] != lp_alleles[1]
    stats['called'] += 1
    if truth_set == lp_set:
        stats['concordant'] += 1
    elif truth_het and not lp_het:
        stats['dropout'] += 1
    elif not truth_het and lp_het:
        stats['overcall'] += 1
    else:
        stats['wrong_allele'] += 1

print(f\"\n=== $LABEL (genome-wide) ===\")
for k in ['truth_total','called','concordant','dropout','overcall','wrong_allele','missed']:
    print(f'{k:15}{stats[k]:>12,}')
called = stats['called']
if called:
    print(f\"\nCallability: {called/stats['truth_total']*100:.1f}%  Concordance: {stats['concordant']/called*100:.1f}%  Dropout: {stats['dropout']/called*100:.1f}%  WrongAllele: {stats['wrong_allele']/called*100:.1f}%\")
"
