# Module 2 — Single-cell caQTL discovery

Pseudobulk caQTLs in SMC, endothelium, fibroblast and myeloid cells, and single-cell dynamic caQTLs that
depend on SMC state. The single-cell snATAC data cover 88 donors (245,562 nuclei); caQTL mapping uses the 79
genotyped donors, or fewer per cell type depending on the exclusion criteria.

Produces: Fig. 2; ED Fig. 3, 4, 6.

## Order of execution

| Step | Directory | Status | What it does |
|---|---|---|---|
| 1 | `01_genotypes/` | original | `array_qc_plink.sh`: PLINK QC of the GSA-24v3 array genotypes (sample/variant call rate, sex check, duplicates), genotype PCs, strand correction and VCFs for TOPMed imputation. Imputation, post-imputation filtering, cohort merge and RFMix were run on the server or interactively (Methods) |
| 2 | `02_pseudobulk_bams/` | original | Per-sample, per-cell-type BAM subsetting and indexing for RASQUAL |
| 3 | `03_asvcf/` | original | Allele-specific VCFs (`createASVCF`), sample subsetting, chromosome renaming |
| 4 | `04_rasqual_inputs/` | original | Offsets (`4_makeOffsets.R`), feature/SNP parameter files (`5_createParam.R`, ±10 kb; `5_createParam_100kb.R` is a ±50 kb window restricted to colocalising GWAS peaks), covariate matrix (`6_generate_cvrt_matrix.R`: 4 genotype PCs, age, sex, site; a second file also appends count covariates), text→binary conversion (`7_txt2bin.R`) |
| 5 | `05_rasqual_run/` | original | RASQUAL v1.1 lead-SNP (`-t`) jobs: full model (`rasqual_sub_top.sh`), `--population-only` and `--as-only`, each with a matching `--random-permutation` run (4 permutations). Runs differ only in the model flag and output file (`caQTL_<cell type>_original_cov_full_test[_pop_only\|_as_only].txt`, `caQTL_<cell type>_perm_cov_full[_pop_only\|_as_only].txt`). Pseudobulk models use 7 covariates (`-p 7`: 4 genotype PCs, age, sex, site) and no count covariates; a secondary analysis confirmed that adding count covariates did not change the results. Outputs go to `benchmark_qtl/pseudobulk/rasqual_qtl/results/<cell type>/` |
| 6 | `06_multiple_testing/` | original | `10_Multiple_Testing.R` calibrates lead-SNP RASQUAL Q-values against the mean of 4 permutation runs (`getFDR`) and writes caQTLs at 1/5/10% genome-wide FDR plus full-locus significant SNPs; `Qtlizer_GWAS.R` adds GTEx v8 artery eQTL and GWAS-peak annotation. Inputs and outputs are under `benchmark_qtl/pseudobulk/rasqual_qtl/results/`. |
| 7 | `07_dynamic_caqtl/` | original | Single-cell Poisson mixed-model test of genotype × FMC-score interaction at the lead SNP of each SMC pseudobulk caQTL; Storey q-values; plots. See `07_dynamic_caqtl/README.md` |
