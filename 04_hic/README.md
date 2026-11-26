# Module 4 — Coronary artery Hi-C, regulatory mosaics and CTCF

Genome-wide Hi-C in 15 coronary arteries (Arima, ^GATC and G^ANTC), processed with nf-core/hic, analysed
for loops, TADs and regulatory "mosaics", and used to connect CAD variants to distal genes.

Produces: Fig. 4, Fig. 5a–b; ED Fig. 10.

| Step | Directory | Status | What it does |
|---|---|---|---|
| 1 | `01_nfcore_hic/` | external | [nf-core/hic](https://github.com/nf-core/hic) 2.0.0 run configuration (`nfcore_hic_nextflow.config`, `conf/`); 5 kb matrices, cooltools 0.7.1 |
| 2 | `02_resolution_inference/` | original | Nextflow workflow that merges per-sample BAMs and runs HiCRes 2.0 resolution inference |
| 3 | `03_loop_calling/cooltools/` | original | `Loop_Calls.ipynb`, `Loop_Calls_Tissues_10kb.ipynb` — cooltools dot calling |
| 3 | `03_loop_calling/fithic2/` | original | FitHiC2 container definition, array jobs, HiC-Pro → FitHiC conversion, nearby-interaction merging and filtering |
| 4 | `04_qc_and_comparisons/` | original | `Coronary_QC_figures.ipynb`, `HiC_meta_comparisons.Rmd`, `TADs_Loops_Sizes_Counts.Rmd`, `intersect_plotting.R` — loop/TAD counts and sizes, power-law QC, FitHiC2-vs-HiCCUPS overlap (ED Fig. 10b–f) |
| 5 | `05_mosaics/` | **missing** | Mosaic construction with AQuA Tools, mosaic annotation, genotype-stratified loop strength, distal gene mapping. Only reference skeletons are present |
| 6 | `06_ctcf/` | mixed | CTCF ChIP-seq processing, CAD-variant/CTCF-peak circular-permutation enrichment (reference, tested), allelic control-SNP screen and masked primer design for haplotype ChIP-qPCR |
| 7 | `07_hichip/` | reference | HiCUP 0.7.4 → Juicer pre → FitHiChIP v11.0 peak-to-all at 5 kb; locuszoomr panel for rs9876658 (Fig. 5b) |
