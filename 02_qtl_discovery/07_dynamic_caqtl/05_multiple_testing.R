# Step 5: multiple-testing correction of the genotype x FMC interaction LRT (step 4) and annotation of
# dynamic caQTLs with nearest/target genes and CAD GWAS peaks.
# Storey q-values (qvalue) on lrt_pval; BH is reported alongside. Outputs are written at q < 0.05
# (Methods threshold) and q < 0.10.

library(dplyr)
library(qvalue)

res_dir <- "/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/"

interaction_df <- read.table(paste0(res_dir, "interaction_test_scores_lead_only.txt"))
colnames(interaction_df) <- c("Peak", "SNP", "Coefficient", "Estimate", "Std.Error", "zvalue", "wald_pval", "X2", "lrt_pval")
interaction <- interaction_df[interaction_df$Coefficient == "G:cov", ]
interaction$Peak <- gsub("-", "_", interaction$Peak)

interaction$interaction_qval_BH_FDR <- p.adjust(interaction$lrt_pval, method = "BH")
interaction$interaction_qval_qvalues_FDR <- qvalue(interaction$lrt_pval)$qvalues
interaction <- interaction[order(interaction$interaction_qval_qvalues_FDR, decreasing = FALSE), ]

gwas_peaks <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/overlap_annotate/results/gwas_peaks.txt", header = TRUE)
gwas_peaks <- gwas_peaks[, c("fID", "nearestGene", "TargetGene")]

write.table(interaction, paste0(res_dir, "interaction_pb_hits_full_12_23.txt"), sep = "\t", quote = FALSE, row.names = FALSE)

for (fdr in c(0.05, 0.10)) {
  tag <- sprintf("FDR%03d", round(fdr * 100))
  interaction_FDR <- interaction[interaction$interaction_qval_qvalues_FDR < fdr, ]
  message("Dynamic caQTLs at q < ", fdr, ": ", nrow(interaction_FDR))

  gwas_interact_annot <- merge(interaction_FDR, gwas_peaks, by.x = "Peak", by.y = "fID")
  gwas_interact_annot <- gwas_interact_annot[order(gwas_interact_annot$interaction_qval_qvalues_FDR, decreasing = FALSE), ]

  write.table(interaction_FDR, paste0(res_dir, "interaction_pb_hits_", tag, "_12_23.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(gwas_interact_annot, paste0(res_dir, "interaction_pb_hits_", tag, "_GWAS_12_23.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
}
