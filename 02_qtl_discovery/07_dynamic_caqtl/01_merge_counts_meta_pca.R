# Step 1: prepare SMC single-cell inputs for the dynamic caQTL model
#   1. Merge per-sample SMC peak x cell count matrices
#   2. Rename WUSTL cell IDs to <MGI sample name>#<barcode>
#   3. Collect per-cell ArchR QC metadata (TSS enrichment, nFrags)
#   4. Single-cell accessibility PCA (top 100,000 variable peaks, 4 PCs)
#   5. Number of SMCs per donor (used to expand donor-level values to cells)
#
# The FMC score used as the interaction covariate is computed separately, from WUSTL and UVA
# ATAC gene scores: multiome_qtl/multiome/gscore_UVA_integrated/ArchR/scripts/gene_score_WUSTL_ATAC.R
# (output: dynamic_qtl/data/cell_covariates/Wirka_fmc_marker_score_prediction_combined.rds).

library(stringr)
library(irlba)
library(Seurat)
library(dplyr)
library(symphony)  # normalizeData / vargenes_vst

# 1. Unified SMC count matrix
SMC_sc_count_mtx <- NULL
sample_list <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/celltype_count_mtx/SMC_sample_list_bam.tsv")
for (sample in sample_list$V1) {
  print(sample)
  sample_mtx <- readRDS(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/", sample, "_SMC_sc_count_mtx.rds"))
  print(dim(sample_mtx)[2])
  SMC_sc_count_mtx <- cbind(SMC_sc_count_mtx, sample_mtx)
}

# 2. Replace cell IDs for the WUSTL dataset, then save the count matrix
rna_obj <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/multiome/RNA/Seurat/coronary_RNA_annotated.rds")
meta <- rna_obj@meta.data
MGI_name <- unique(meta$sample)
sample_name <- unique(sub("_.*", "", rownames(meta)))
id_map <- data.frame(cbind(MGI_name, sample_name))
for (i in 1:nrow(id_map)) {
  MGI_name <- id_map$MGI_name[i]
  sample_name <- id_map$sample_name[i]
  matching_cols <- grep(paste0(sample_name, "_"), colnames(SMC_sc_count_mtx))
  new_id_cols <- str_replace(colnames(SMC_sc_count_mtx)[matching_cols], paste0(sample_name, "_"), paste0(MGI_name, "#"))
  colnames(SMC_sc_count_mtx)[matching_cols] <- new_id_cols
}
rm(rna_obj)
saveRDS(SMC_sc_count_mtx, "/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/Merged_SMC_sc_count_mtx.rds")

# 3. Unified ArchR QC cell metadata (WUSTL + UVA), ordered to match the count matrix
wustl_cell_meta <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/common_files/metadata/cell_metadata/wustl_meta_atac.tsv", sep = "\t", header = TRUE, comment.char = "", check.names = FALSE)
uva_cell_meta <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/common_files/metadata/cell_metadata/uva_meta.tsv", sep = "\t", header = TRUE, comment.char = "", check.names = FALSE)
meta <- rbind(wustl_cell_meta[, c("Sample", "TSSEnrichment", "nFrags")], uva_cell_meta[, c("Sample", "TSSEnrichment", "nFrags")])
cells <- colnames(SMC_sc_count_mtx)
unified_meta <- meta[cells, ]
saveRDS(unified_meta, "/ccdg/Active/analysis/l.paullee/multiome_qtl/common_files/metadata/cell_metadata/merged_meta.rds")

# 4. Single-cell accessibility PCA (prcomp_irlba) on log-normalized counts from the top 100,000 variable peaks
atacNorm <- symphony:::normalizeData(SMC_sc_count_mtx, method = "log")
var_peaks <- symphony:::vargenes_vst(SMC_sc_count_mtx, topn = 100000)
atacNorm_top <- atacNorm[var_peaks[1:100000], ]
start_time <- Sys.time()
pca_atac <- prcomp_irlba(t(atacNorm_top), 4)$x
print(Sys.time() - start_time)
rownames(pca_atac) <- colnames(atacNorm_top)
saveRDS(pca_atac, "/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/cell_covariates/pca_atac_100k_counts.rds")

# 5. Number of SMCs per donor, in count-matrix column order
sample_name <- sub("#.*", "", colnames(SMC_sc_count_mtx))
counts <- table(factor(sample_name, levels = unique(sample_name)))
saveRDS(counts, "/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/SMC_cell_numbers.rds")
