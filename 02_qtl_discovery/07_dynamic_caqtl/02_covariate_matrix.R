# Step 2: build the per-cell covariate table for the Poisson mixed-effects caQTL model,
# and write the SMC count matrix as text (input to the per-chunk peak files).
# Modified from Nathan et al. 2021 (https://github.com/immunogenomics/sceQTL/blob/main/scripts/singlecell/poisson_univariate.R)
#
# Covariates: donor (IND, random), site (S, random), age, sex, log nFrags, TSS enrichment,
# 4 genotype PCs and 4 Harmony-corrected (by donor) accessibility PCs.

library(fst)
library(harmony)

SMC_sc_count_mtx <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/Merged_SMC_sc_count_mtx.rds")

# Donor-level covariates from the pseudobulk RASQUAL run (rows in the same donor order as the count matrix)
cov <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/covariates/SMC_cvrts_counts.txt")
colnames(cov) <- c("ancestry_pc1", "ancestry_pc2", "ancestry_pc3", "ancestry_pc4", "Age", "Sex", "Site", "count_pc1", "count_pc2", "count_pc3", "count_pc4")

# Cell-level QC metadata and accessibility PCA from step 1
cell_meta <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/common_files/metadata/cell_metadata/merged_meta.rds")
pca_atac <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/cell_covariates/pca_atac_100k_counts.rds")

# Expand donor-level values to one row per cell
sample_name <- sub("#.*", "", colnames(SMC_sc_count_mtx))
counts <- table(factor(sample_name, levels = unique(sample_name)))

expand <- function(col, counts) {
  expanded <- mapply(rep, col, counts)
  expanded <- do.call(c, expanded)
  expanded
}

S <- expand(cov$Site, counts)
IND <- factor(sample_name)
AGE <- scale(expand(cov$Age, counts))
SEX <- expand(cov$Sex, counts)
nFrags <- scale(log(cell_meta$nFrags))
TSS <- scale(cell_meta$TSSEnrichment)

data <- data.frame(IND, S, AGE, SEX, nFrags, TSS,
                   PC1 = expand(cov$ancestry_pc1, counts), PC2 = expand(cov$ancestry_pc2, counts),
                   PC3 = expand(cov$ancestry_pc3, counts), PC4 = expand(cov$ancestry_pc4, counts))

# Harmony correction of the accessibility PCs by donor (added 10-13-24)
harmony_pca_atac <- HarmonyMatrix(pca_atac, data$IND,
                                  plot_convergence = TRUE, nclust = 100, max.iter.harmony = 20,
                                  max.iter.cluster = 20, do_pca = FALSE, verbose = TRUE)

data$count_PC1 <- scale(harmony_pca_atac[, 1])
data$count_PC2 <- scale(harmony_pca_atac[, 2])
data$count_PC3 <- scale(harmony_pca_atac[, 3])
data$count_PC4 <- scale(harmony_pca_atac[, 4])

write.fst(data, "/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/covariates_final/SMC_covariates_batch_correct.fst")

# Write the sparse count matrix as a dense text table, 5,000 cells at a time
large_matrix_to_df <- function(m) {
  iter <- 1
  step_size <- 5000
  output <- NULL
  while (iter + step_size < ncol(m)) {
    print(iter)
    add_output <- data.frame(as.matrix(m[, iter:(iter + step_size - 1)]), check.names = FALSE)
    output <- if (is.null(output)) add_output else cbind(output, add_output)
    iter <- iter + step_size
  }
  add_output <- data.frame(as.matrix(m[, iter:ncol(m)]), check.names = FALSE)
  cbind(output, add_output)
}

count_mtx <- large_matrix_to_df(SMC_sc_count_mtx)
write.table(count_mtx, "/scratch1/fs1/ccdg/l.paullee/dynamic_qtl/count_mtx/SMC_sc_count_mtx.txt", sep = "\t", quote = FALSE)
