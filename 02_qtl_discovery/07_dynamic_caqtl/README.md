# Single-cell dynamic caQTLs (SMC)

Tests whether the effect of each SMC pseudobulk caQTL lead SNP (RASQUAL, 5% FDR) on single-cell
accessibility depends on the cell's fibromyocyte (FMC) score. The model is a Poisson mixed model adapted
from Nathan et al. 2021 (single-cell eQTL). SMCs from the genotyped donors that pass the SMC exclusion
criteria are used (79 or fewer of the 88 snATAC donors). Unlike the pseudobulk RASQUAL models, this model
includes accessibility (count) PCs. Produces Fig. 2i–k and ED Fig. 6.

## Model

```
full: E ~ G + (1|S) + (1|IND) + AGE + SEX + nFrags + TSS + PC1-4 + count_PC1-4 + cov + G:cov
null: E ~ G + (1|S) + (1|IND) + AGE + SEX + nFrags + TSS + PC1-4 + count_PC1-4 + cov
lme4::glmer(family = poisson, nAGQ = 0, optimizer = nloptwrap); LRT = anova(null, full)
```

`E` = per-cell counts in the peak; `G` = donor dosage of the lead SNP; `S` = site; `IND` = donor;
`PC1-4` = genotype PCs; `count_PC1-4` = Harmony-corrected (by donor) accessibility PCs; `cov` = FMC score.

## Order of execution

| Step | Script | What it does | Main output |
|---|---|---|---|
| 1 | `01_merge_counts_meta_pca.R` | Merge per-sample SMC count matrices, harmonise WUSTL cell IDs, per-cell QC metadata, accessibility PCA (top 100k variable peaks), cells per donor | `Merged_SMC_sc_count_mtx.rds`, `merged_meta.rds`, `pca_atac_100k_counts.rds`, `SMC_cell_numbers.rds` |
| 2 | `02_covariate_matrix.R` | Expand donor covariates to cells, Harmony-correct accessibility PCs, dump the count matrix as text | `SMC_covariates_batch_correct.fst`, `SMC_sc_count_mtx.txt` |
| 3 | `03_chunk_param_files.R` | Cis-SNP (±10 kb) index ranges for each peak chunk | `chunk_params_pb_hits/<chunk>.txt` |
| 4 | `04_submit_chunks.sh` → `04_poisson_interaction.lsf.sh` → `04_poisson_interaction.R` | One LSF job per chunk; fits the model at each caQTL peak's lead SNP | `interaction_test_scores_lead_only.txt` |
| 5 | `05_multiple_testing.R` | BH and Storey q-values on the interaction LRT; GWAS-peak annotation at q < 0.05 and q < 0.10 | `interaction_pb_hits_*` |
| 6 | `06_plot_scores_betas.R` | UMAPs of FMC score, score tertiles and per-cell dynamic effects (COL4A1/2, MYO9B, HSD52) | figures |
| 7 | `07_plot_accessibility_tertiles.R` | Accessibility by genotype within FMC-score tertiles (COL4A1, MYO9B, HSD52, MRAS, FGGY-DT) | figures |

Run the step-4 shell scripts from this directory.
