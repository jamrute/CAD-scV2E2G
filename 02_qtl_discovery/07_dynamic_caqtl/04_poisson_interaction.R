# Step 4: single-cell Poisson mixed-effects caQTL model with a 1-df test for the genotype x FMC-score
# interaction, run on the lead SNP of each SMC pseudobulk caQTL (RASQUAL, 5% FDR).
# Modified from Nathan et al. 2021 (https://github.com/immunogenomics/sceQTL/blob/main/scripts/singlecell/poisson_univariate.R)
#
# Usage: R --vanilla --quiet --args <chunk> < 04_poisson_interaction.R   (submitted by 04_submit_chunks.sh)
#
# full: E ~ G + (1|S) + (1|IND) + AGE + SEX + nFrags + TSS + PC1-4 + count_PC1-4 + cov + G:cov
# null: same without G:cov; LRT = anova(null, full)
# Output rows (appended, no header): peak, snp, term (G, cov, G:cov), Estimate, Std.Error, zvalue,
# wald_pval, X2, lrt_pval
#
# Test loci used during development:
#   chr5-174549175-174549675 / chr5_174549461 (chunk00027, row 8)
#   COL4A1/2 chr13-110388102-110388602 / chr13_110388334 (chunk059, row 49)

library(lme4)
library(Matrix)
library(fst)
library(parallel)
library(data.table)
library(stringr)
library(dplyr)

args <- commandArgs(trailingOnly = TRUE)
chunk <- args[1]

out_file <- "/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/interaction_test_scores_lead_only.txt"

expand <- function(col, counts) {
  expanded <- mapply(rep, col, counts)
  expanded <- do.call(c, expanded)
  expanded
}

# Per-cell covariates (step 2) and the FMC score: Wirka et al. fibromyocyte marker module score on
# WUSTL + UVA ATAC gene scores (see 01_merge_counts_meta_pca.R header for where it is made)
cov <- read.fst("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/covariates_final/SMC_covariates_batch_correct.fst")
predictions <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/cell_covariates/Wirka_fmc_marker_score_prediction_combined.rds")
cov$cov <- predictions$fibromyocyte_marker1

counts <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/SMC_cell_numbers.rds")

# Chunk parameters (step 3)
chunk_param <- fread(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/chunk_params_pb_hits/", chunk, ".txt"))
colnames(chunk_param) <- c("peak_id", "peak_name", "cis_name", "counts", "chrom", "snp_id_start", "snp_id_end")

# Keep peaks that are SMC pseudobulk caQTLs and attach their lead SNP
rasqual_smc <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/benchmark_qtl/pseudobulk/rasqual_qtl/results/SMC/SMC_caQTL_FDR_005_Perm5.txt", sep = "\t", header = TRUE)
rasqual_smc <- rasqual_smc %>% mutate(snp = str_replace(rsID, "^(chr[0-9XY]+):([0-9]+):.*$", "\\1_\\2"))
rasqual_smc <- rasqual_smc %>% mutate(peak_name = str_replace_all(fID, "_", "-"))
chunk_param <- merge(chunk_param, rasqual_smc, by = "peak_name")
chunk_param <- chunk_param[order(chunk_param$peak_id), ]

variant_test <- function(geno_row, peak, peak_id) {
  geno <- expand(as.numeric(geno_row), counts)
  geno_id <- rownames(geno_row)
  data <- cbind(cov, data.frame(G = geno, E = peak))

  full_model <- lme4::glmer(formula = E ~ G + (1 | S) + (1 | IND) + AGE + SEX + nFrags + TSS + PC1 + PC2 + PC3 + PC4 + count_PC1 + count_PC2 + count_PC3 + count_PC4 + cov + G*cov,
                            family = "poisson", nAGQ = 0, data = data, control = glmerControl(optimizer = "nloptwrap"))
  null_model <- lme4::glmer(formula = E ~ G + (1 | S) + (1 | IND) + AGE + SEX + nFrags + TSS + PC1 + PC2 + PC3 + PC4 + count_PC1 + count_PC2 + count_PC3 + count_PC4 + cov,
                            family = "poisson", nAGQ = 0, data = data, control = glmerControl(optimizer = "nloptwrap"))
  model_lrt <- anova(null_model, full_model)

  out <- summary(full_model)$coefficients
  colnames(out) <- c("Estimate", "Std.Error", "zvalue", "pval")
  data.frame(peak = peak_id, snp = geno_id, term = row.names(out), out,
             X2 = model_lrt$Chisq[2], lrt_pval = model_lrt$`Pr(>Chisq)`[2])[c("G", "cov", "G:cov"), ]
}

res <- mclapply(chunk_param$peak_id, function(id) {
  # Peak row: peak ID followed by per-cell counts
  peak_cmd <- paste0("sed -n '", id, "p' /ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/chunks_pb_hits/", chunk, ".txt")
  peak <- unlist(strsplit(system(peak_cmd, intern = TRUE), "\t"))
  peak_id <- as.character(peak[1])
  print(peak_id)
  peak <- as.numeric(peak[-1])

  # Lead SNP dosage row (chrom.x is the chunk-param chromosome after the merge)
  this <- chunk_param[chunk_param$peak_id == id, ]
  geno_cmd <- paste0("grep -w ", this$snp, " /ccdg/Active/analysis/l.paullee/multiome_qtl/genotyping/genotyping_combined/genotype_matrix/SMC_split_by_chr/", this$chrom.x, ".txt")
  geno_row <- read.table(text = system(geno_cmd, intern = TRUE), sep = "\t", header = FALSE, row.names = 1)

  variant_test(geno_row, peak, peak_id)
}, mc.cores = 5)

res <- do.call(rbind, res)
fwrite(res, file = out_file, sep = "\t", append = TRUE, row.names = FALSE, col.names = FALSE, quote = FALSE)
