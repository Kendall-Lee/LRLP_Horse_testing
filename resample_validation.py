#!/usr/bin/env python3
"""
Empirical validation of the Poisson sampling model at the MSTN insertion site.

Takes the independently-assembled pool of reads spanning the MSTN breakpoint
(read_pool.json: read IDs classified as supporting the insertion ["alt"] or
the reference allele ["ref"], via anchor-sequence extraction from the raw
HiFi FASTQ — see Methods), and resamples it at each tested depth to ask how
often a random draw would contain evidence of both alleles.

At each depth D, n ~ Poisson(D) reads are drawn without replacement from the
pool (capped at the pool size) and checked for the presence of both labels;
this is repeated N_REPS times per depth. Depth D is used directly as the
Poisson mean, consistent with the theoretical model (each haplotype receives
Poisson(D/2) reads, so D is the expected total read count at the site).

Usage:
    python3 resample_validation.py

Inputs:
    read_pool.json   {"alt": [read_id, ...], "ref": [read_id, ...]}
Outputs:
    Prints P(both alleles sampled) per depth, matching curve_data.json's
    "empirical_pts" (Figure 3).
"""
import json
import random
import numpy as np

READ_POOL = "data/read_pool.json"
TESTED_DEPTHS = [1.33, 2.09, 5.48, 10.30]
N_REPS = 5000
SEED = 42


def load_pool(path):
    with open(path) as f:
        d = json.load(f)
    return [("alt", r) for r in d["alt"]] + [("ref", r) for r in d["ref"]]


def p_both_alleles_sampled(pool, depth, n_reps=N_REPS):
    n_pool = len(pool)
    hits = 0
    for _ in range(n_reps):
        n = min(n_pool, np.random.poisson(depth))
        if n == 0:
            continue
        sample = random.sample(pool, n)
        labels = {x[0] for x in sample}
        if "alt" in labels and "ref" in labels:
            hits += 1
    return 100 * hits / n_reps


def theoretical_p_both(depth):
    """Poisson model: each haplotype gets Poisson(depth/2) reads."""
    return (1 - np.exp(-depth / 2)) ** 2 * 100


def main():
    random.seed(SEED)
    np.random.seed(SEED)
    pool = load_pool(READ_POOL)
    print(f"Pool: {len(pool)} reads "
          f"({sum(1 for x in pool if x[0]=='alt')} alt / "
          f"{sum(1 for x in pool if x[0]=='ref')} ref)")
    print(f"{'depth':>8}  {'empirical':>10}  {'theoretical':>12}")
    for depth in TESTED_DEPTHS:
        emp = p_both_alleles_sampled(pool, depth)
        theo = theoretical_p_both(depth)
        print(f"{depth:8.2f}  {emp:9.2f}%  {theo:11.2f}%")


if __name__ == "__main__":
    main()
