# Step 7: per-donor mean accessibility (log2 CPM) by genotype within FMC-score tertiles
# (bottom / middle / top) and across all SMCs, at example dynamic caQTLs.
library(ggplot2)
library(Seurat)
library(RColorBrewer)
library(dplyr)
library(edgeR)
setwd("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/")
color_palette <- data.frame(cts=c("SMC","Endothelium","Fibroblast","Myeloid","Adipocyte"),color=c("#D51F26","#208A42","#272E6A","#89288F", "#C06CAB"))
color_vector <- setNames(color_palette$color, color_palette$cts)



# Count matrix
SMC_sc_count_mtx <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/Merged_SMC_sc_count_mtx.rds")
# Can't perform edgeR limma Voom for normalization, so we'll calculate log2cpm manually.
cell_meta <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/common_files/metadata/cell_metadata/merged_meta.rds")
#Estimate library size
#library_sizes <- colSums(SMC_sc_count_mtx)
# Actually, directly get library size, the above method is a little biased.
library_sizes <- cell_meta$nFrags
SMC_sc_count_mtx@x <- SMC_sc_count_mtx@x / rep(library_sizes, diff(SMC_sc_count_mtx@p)) * 1e6
SMC_sc_count_mtx <- log1p(SMC_sc_count_mtx) / log(2)

# Scores + calculate tertiles
# Same FMC score file used by the step-4 model
fibro_score <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/cell_covariates/Wirka_fmc_marker_score_prediction_combined.rds")
fibro_score <- fibro_score %>% 
  mutate(tertile = ntile(fibromyocyte_marker1, 3),
  fibromyocyte_marker1_tertile = case_when(tertile == 1 ~ "bottom",tertile == 2 ~ "middle", tertile == 3 ~ "top")) %>%
  dplyr::select(-tertile)

# Subset count matrix by tertiles
bot <- rownames(fibro_score[fibro_score$fibromyocyte_marker1_tertile=="bottom",])
mid <- rownames(fibro_score[fibro_score$fibromyocyte_marker1_tertile=="middle",])
top <- rownames(fibro_score[fibro_score$fibromyocyte_marker1_tertile=="top",])

bot_counts <- SMC_sc_count_mtx[,bot]
mid_counts <- SMC_sc_count_mtx[,mid]
top_counts <- SMC_sc_count_mtx[,top]
counts <- SMC_sc_count_mtx

# Sample names
samples <- unique(sub("#.*", "", colnames(SMC_sc_count_mtx)))

# COL4A1/COL4A2 locus: chr13-110388102-110388602 chr13_110388334

plot_accessibility <- function(celltype, count_df, variant_info, peak_info, name)
{
  chrom <- strsplit(variant_info,"_")[[1]][1]
  geno_cmd <- paste0("grep -w ",variant_info," /ccdg/Active/analysis/l.paullee/multiome_qtl/genotyping/genotyping_combined/genotype_matrix/SMC_split_by_chr/",chrom,".txt")
  geno_file <- system(geno_cmd, intern = TRUE)
  geno_df <- read.table(text = geno_file, sep = "\t", header = FALSE,row.names=1)
  #geno_df <- expand(geno_df, counts_repeat)

  #Pseudobulk
  spec_count <- data.frame(count=count_df[peak_info,])
  spec_count$sample <- sub("#.*", "", rownames(spec_count))
  spec_count$sample_gr <- factor(spec_count$sample, levels = unique(spec_count$sample))
  spec_count <- spec_count %>%
     group_by(sample_gr) %>%
     dplyr:::summarise(pseudobulk_counts = mean(count)) 
  spec_count_val <- as.numeric(spec_count$pseudobulk_counts)

  # Add back missing samples if entire samples are not in tertiles
  if (length(samples) != dim(spec_count)[1]){
      missing_samples <- samples[!(samples %in% spec_count$sample_gr)]
      new_rows <- data.frame(
      sample_gr = missing_samples,
      pseudobulk_counts = 0,
      stringsAsFactors = FALSE)
      spec_count <- rbind(spec_count, new_rows)
    }
  spec_count <- spec_count[match(samples, spec_count$sample_gr), ]
  df <- data.frame(count=as.numeric(spec_count$pseudobulk_counts),genotype=as.character(geno_df))
  
  color=color_palette[color_palette$cts==celltype,]$color
  print(color)

  Q1 <- quantile(df$count, 0.25)
  Q3 <- quantile(df$count, 0.75)
  IQR <- Q3 - Q1
  lower_bound <- 0
  upper_bound <- Q3 + 1.5 * IQR
  print(lower_bound)
  print(upper_bound)
  
  p <- ggplot(df, aes(x = genotype, y = count)) + geom_boxplot(aes(fill=color),outlier.shape = NA) +
    geom_jitter(width=0.2, size=2) + 
    theme_minimal() +
    theme(panel.grid = element_blank()) + 
    theme(axis.line = element_line(color = "black", size = 0.5)) +
    scale_fill_manual(values = color) +
    labs(x = paste0("Genotype (",variant_info,")"), y = "Accessibility (Log2CPM)", title =name) + guides(fill=FALSE) #+
    #coord_cartesian(ylim = c(lower_bound, upper_bound))
  
  ggsave(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/",name,"_",celltype,"_accessibility_nodedup_boxplt.pdf"), p)
  ggsave(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/",name,"_",celltype,"_accessibility_nodedup_boxplt.png"), p)
}

plot_accessibility("SMC",bot_counts,"chr13_110388334","chr13-110388102-110388602", "COL4A1_dynamic_bot")
plot_accessibility("SMC",mid_counts,"chr13_110388334","chr13-110388102-110388602", "COL4A1_dynamic_mid")
plot_accessibility("SMC",top_counts,"chr13_110388334","chr13-110388102-110388602", "COL4A1_dynamic_top")
plot_accessibility("SMC",SMC_sc_count_mtx,"chr13_110388334","chr13-110388102-110388602", "COL4A1_dynamic_total")

plot_accessibility("SMC",bot_counts,"chr19_17117921","chr19-17107918-17108418", "MYO9B_dynamic_bot")
plot_accessibility("SMC",mid_counts,"chr19_17117921","chr19-17107918-17108418", "MYO9B_dynamic_mid")
plot_accessibility("SMC",top_counts,"chr19_17117921","chr19-17107918-17108418", "MYO9B_dynamic_top")
plot_accessibility("SMC",SMC_sc_count_mtx,"chr19_17117921","chr19-17107918-17108418", "MYO9B_dynamic_total")

plot_accessibility("SMC",bot_counts,"chr1_59178184","chr1-59169569-59170069", "HSD52_dynamic_bot")
plot_accessibility("SMC",mid_counts,"chr1_59178184","chr1-59169569-59170069", "HSD52_dynamic_mid")
plot_accessibility("SMC",top_counts,"chr1_59178184","chr1-59169569-59170069", "HSD52_dynamic_top")
plot_accessibility("SMC",SMC_sc_count_mtx,"chr1_59178184","chr1-59169569-59170069", "HSD52_dynamic_total")


plot_accessibility("SMC",bot_counts,"chr3_138352059","chr3-138351937-138352437", "MRAS_dynamic_bot")
plot_accessibility("SMC",mid_counts,"chr3_138352059","chr3-138351937-138352437", "MRAS_dynamic_mid")
plot_accessibility("SMC",top_counts,"chr3_138352059","chr3-138351937-138352437", "MRAS_dynamic_top")
plot_accessibility("SMC",SMC_sc_count_mtx,"chr3_138352059","chr3-138351937-138352437", "MRAS_dynamic_total")

# FGGY-DT, putative causal SNP rs658956
plot_accessibility("SMC",bot_counts,"chr1_59169854","chr1-59169569-59170069", "FGGY_DT_dynamic_bot_rs658956")
plot_accessibility("SMC",mid_counts,"chr1_59169854","chr1-59169569-59170069", "FGGY_DT_dynamic_mid_rs658956")
plot_accessibility("SMC",top_counts,"chr1_59169854","chr1-59169569-59170069", "FGGY_DT_dynamic_top_rs658956")
plot_accessibility("SMC",SMC_sc_count_mtx,"chr1_59169854","chr1-59169569-59170069", "FGGY_DT_dynamic_total_rs658956")
