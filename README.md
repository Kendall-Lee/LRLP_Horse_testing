# LRLP_Horse_testing

Analysis code for a long-read low-pass (LRLP) sequencing ground-truth study
in a Thoroughbred horse: using a haplotype-resolved hifiasm assembly (built
from ~27x PacBio HiFi reads) as truth, we evaluate whether known genomic
loci (*MC1R*, *KIT*, *MSTN*, *ASIP*) can be correctly identified from
downsampled reads at 1.33x-10.30x, and compare long-read vs. short-read
low-pass performance at a structural variant in *MSTN*.

The flagship finding: a 227 bp SINE insertion in the *MSTN* promoter is
detected by long-read low-pass sequencing at every tested depth (a single
spanning HiFi read is sufficient), but is undetectable by short-read
low-pass at any depth, because no 150 bp fragment can span the insertion.

## Contents

- `compare_to_truth.py`, `locus_call_accuracy.py` — per-locus concordance
  of downsampled calls against the assembly-based truth VCF.
- `compare_genomewide.sh`, `compare_by_zygosity.py` — genome-wide and
  zygosity-stratified concordance analysis.
- `resample_validation.py` — empirical validation of the Poisson sampling
  model: resamples an independently-assembled pool of 31 reads spanning the
  *MSTN* breakpoint (`data/read_pool.json`) at each tested depth to show
  that the depth-dependent detection pattern reflects sampling variance,
  not systematic error.
- `make_figures.py` — generates Figure 1 (locus schematic) and Figure 2
  (detection-by-depth matrix).
- `make_figure3.py` — generates Figure 3 (theoretical vs. empirical
  sampling validation curve) from `data/curve_data.json`.
- `data/` — small supporting files: locus coordinates (`known_loci.bed`,
  `mstn_window.bed`), the classified read pool (`read_pool.json`), and
  precomputed curve data (`curve_data.json`).
- `figures/` — publication figures (300 dpi PNG + vector PDF).
- `README_progress.txt` — raw working log of numeric results across depths,
  kept for full transparency/traceability of every number quoted in the
  manuscript.

## Requirements

```
python >= 3.9
numpy
matplotlib
```

Plus standard bioinformatics tools used upstream (not invoked by the
scripts here directly): `minimap2`, `samtools`, `bcftools`, `sniffles2`,
`rasusa`, `paftools.js` (from minimap2).

## Reproducing the figures

```
pip install -r requirements.txt
python3 make_figures.py       # Figure 1, Figure 2
python3 resample_validation.py  # verify empirical probabilities
python3 make_figure3.py       # Figure 3
```

## Data availability

Raw PacBio HiFi reads and the hifiasm assembly for the study animal are
being deposited at NCBI (BioProject / SRA / GenBank accessions to follow).
The reference genome is available under NCBI accession GCF_041296265.1.
The short-read comparison dataset is available under NCBI SRA accession
SRR25223000 (BioProject PRJNA993255).

`compare_to_truth.py`, `compare_genomewide.sh`, `compare_by_zygosity.py`,
and `locus_call_accuracy.py` expect local paths to alignments/VCFs from the
full pipeline (not included here due to size — full HiFi read set alone is
~75 Gb); see script headers for expected input layout.

## Citation

Manuscript in preparation (Kendall Lee, Veil Genomics). This repository
will be updated with a DOI/citation once submitted.
