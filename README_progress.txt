2x_real (2.09x measured): callability 39.2%, concordance 68.4%, dropout 28.1% (see compare_to_truth.py output)
5x (5.48x measured): callability 74.9%, concordance 85.8%, dropout 5.5%

=== Genome-wide comparison (5.8-6.2M truth sites) ===
1.33x: callability 58.3%, concordance 55.8%, dropout 24.3%, wrong_allele 10.1%
2.09x: callability 60.9%, concordance 57.2%, dropout 23.2%, wrong_allele 9.3%
5.48x: callability 82.0%, concordance 69.3%, dropout 9.3%, wrong_allele 5.9%

10.30x (measured at loci): 
  loci: callability 97.3%, concordance 87.3%, dropout 0.7%
  genome-wide: callability 93.1%, concordance 72.9%, dropout 4.8%, wrong_allele 5.1%
  zygosity: hom_alt concordance 97.2% (callability 97.7%), het concordance 90.4% (callability 88.7%)
  per-locus het detection: MSTN 98.2%, ASIP 96.2%, KIT 95.6%, MC1R 100% (n=1, resolved)
  MSTN SINE insertion Sniffles: detected, GT=0/1 (correct), GQ=11, VAF=0.40 (2/5 reads)
  MSTN SINE insertion bcftools: DETECTED at 10.3x too (GT=0/1, correct) - corrected earlier claim that bcftools "never" calls it; actually bcftools succeeded at 1.33x AND 10.3x, missed at 2.09x/5.48x (same Poisson noise pattern)

=== Short-read (SRR25223000) MSTN insertion site check ===
Coverage at NC091701.1:67221525: 9-16x (raw BAM depth, matches expected ~14x subset coverage)
Read CIGARs spanning the breakpoint show soft-clipping exactly at 67221525/67221526:
  39M112S, 11S140M, 101S50M, 78S73M, 82S69M, 23S128M, 113S38M, 9S142M
This is the classic short-read SV breakpoint signature - reads align cleanly up to the insertion
then get soft-clipped because the remainder doesn't match reference (it should match the inserted
227bp sequence, absent from reference). Reads that don't overlap the breakpoint show clean 151M.
This requires a dedicated SV caller (Manta/Delly/LUMPY, split-read+discordant-pair analysis) to
interpret as evidence of an insertion - NOT resolvable by bcftools mpileup/call the way a single
HiFi read directly showed the full 227I CIGAR in one molecule.

=== FINAL: short-read comparison complete (2026-07-11) ===
sr_full.vcf.gz: 5,043,340 variants, ~13.45x full-depth (own-consensus truth)
MSTN insertion (NC091701.1:67221525): ZERO calls at 1.3x/2x/5x/10x downsampled depths - confirms
architectural limitation (150bp reads can't span 227bp insertion), not a depth problem.
Locus callability (self-recall vs own full-depth): KIT 40.7/56.5/74.2/95.2%, MSTN 61.5/80.8/100/100%,
ASIP 25.6/34.1/70.5/93.0% (1.3x/2x/5x/10x)
Report finalized: https://claude.ai/code/artifact/6949a767-58cf-416f-b0db-ef90a0eaaf96
ALL TASKS COMPLETE.
