# Step 6: SMC UMAPs of the FMC score and score tertiles, and per-cell dynamic caQTL effects
# (beta_G + beta_GxFMC * FMC score, as in Nathan et al.) at example loci: COL4A1/2, MYO9B, HSD52.
library(ggplot2)
library(Seurat)
library(RColorBrewer)
library(dplyr)
library(ArchR)  # paletteContinuous
setwd("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/")

options(Seurat.object.assay.version = 'v3')

# Step-4 results
interaction <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/results/interaction_test_scores_lead_only.txt")
colnames(interaction) <- c("Peak","SNP","Coefficient","Estimate","Std.Error","zvalue","wald_pval","X2","lrt_pval")

# Integrated SMC object (WUSTL + UVA gene scores, LSI UMAP) carrying the FMC score

SMC <- readRDS("/ccdg/Active/analysis/l.paullee/multiome_qtl/multiome/gscore_UVA_integrated/Seurat/data/rds_objects/seurat_integrated_SMC_gscore_fibro_score_LSI_umap.rds")

umap <- DimPlot(
	SMC,
	dims = c(1, 2),
	label = TRUE,
	label.size = 5,
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,split.by = "Site") + 
	theme(legend.position="bottom", 
		legend.box = "vertical") +
	ggtitle("combined SMC UMAP") +
	theme(plot.title = element_text(hjust =  0.5)) +
	guides(color = guide_legend(nrow = 5))
ggsave(paste0("umap_color_SMC_sample.png"), umap, width=15, height=7.5)
ggsave(paste0("umap_color_SMC_sample.pdf"), umap, width=15, height=7.5)

# QC: TSS enrichment, nFrags and score split by site
score_feature_plot <- FeaturePlot(
	SMC,
	features="TSSEnrichment",
	dims = c(1, 2),
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,
	split.by = "Site") +
	theme(legend.position="bottom",
		legend.box = "vertical") +
	ggtitle("TSS enrichment") +
	theme(plot.title = element_text(hjust =  0.5))
ggsave(plot=score_feature_plot,"umap_site_TSS.png",width=14,height=7)

score_feature_plot <- FeaturePlot(
	SMC,
	features="nFrags",
	dims = c(1, 2),
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,
	split.by = "Site") +
	theme(legend.position="bottom",
		legend.box = "vertical") +
	ggtitle("nFrags") +
	theme(plot.title = element_text(hjust =  0.5))
ggsave(plot=score_feature_plot,"umap_site_nFrag.png",width=14,height=7)

score_feature_plot <- FeaturePlot(
	SMC,
	features="fibromyocyte_marker1",
	dims = c(1, 2),
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,
	split.by = "Site") + 
	theme(legend.position="bottom", 
		legend.box = "vertical") +
	ggtitle("WUSTL") +
	theme(plot.title = element_text(hjust =  0.5))
ggsave(plot=score_feature_plot,"umap_site_score.png",width=14,height=7)
ggsave(plot=score_feature_plot,"umap_site_score.pdf",width=14,height=7)


# The overall distribution ands score distribution looks okay. 
# Obviously the score distribution a bit all over the place...
# But no site bias
# Check site bias, ind bias for integration
# 10-16-24 Note that iwth LSI UMAP there is no longer a batch effect.


umap <- DimPlot(
	SMC,
	dims = c(1, 2),
	label = TRUE,
	label.size = 5,
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,
		group.by = "Site") + 
	theme(legend.position="bottom", 
		legend.box = "vertical") +
	ggtitle("UMAP") +
	theme(plot.title = element_text(hjust =  0.5)) +
	guides(color = guide_legend(nrow = 5))

ggsave(paste0("umap_color_Site.png"), umap, width=7, height=7)
umap <- DimPlot(
	SMC,
	dims = c(1, 2),
	label = TRUE,
	label.size = 5,
	reduction="umap_smc",
	repel = T,
	# repel labels
	pt.size = 1, raster = F,
		group.by = "Sample") + 
	theme(legend.position="bottom", 
		legend.box = "vertical") +
	ggtitle("UMAP") +
	theme(plot.title = element_text(hjust =  0.5)) +
	guides(color = guide_legend(nrow = 5))

ggsave(paste0("umap_color_Sample.png"), umap, width=7, height=7)



# Color by score tertiles
meta <- SMC@meta.data
meta <- meta %>% 
  mutate(tertile = ntile(fibromyocyte_marker1, 3),
  fibromyocyte_marker1_tertile = case_when(tertile == 1 ~ "bottom",tertile == 2 ~ "middle", tertile == 3 ~ "top")) %>%
  select(-tertile)
SMC$tertile <- meta$fibromyocyte_marker1_tertile
umap <- DimPlot(
  SMC,
  dims = c(1, 2),
  label = FALSE,
  reduction = "umap_smc",
  repel = TRUE,
  pt.size = 0.3, 
  raster = FALSE,
  group.by = "tertile"
) + 
  theme(legend.position = "right", 
        legend.box = "vertical") +
  ggtitle("combined SMC UMAP") +
  theme(plot.title = element_text(hjust = 0.5)) +
  guides(color = guide_legend(nrow = 5)) +
  scale_color_manual(values = c("bottom" = "#1C75BC", 
                                "middle" = "#BCBEC0", 
                                "top" = "#BE1E2D"))
ggsave(paste0("umap_color_tertile_SMC.png"), umap, width=8, height=7)
ggsave(paste0("umap_color_tertile_SMC.pdf"), umap, width=8, height=7)


# COL4A1/COL4A2 locus: chr13_110388102_110388602 chr13_110388334 	rs11838776
col4 <-interaction[(interaction$Peak=="chr13-110388102-110388602") & (interaction$Coefficient=="G:cov"),]
col4_g <- interaction[(interaction$Peak=="chr13-110388102-110388602") & (interaction$Coefficient=="G"),]
baseline_beta <- col4_g$Estimate
interaction_beta <- col4$Estimate
#[1]  0.1597869 -0.1133157
X1 <- (interaction_beta * SMC$fibromyocyte_marker1) + baseline_beta
SMC[['eqtl_betas']] <- X1

meta <- SMC@meta.data

beta_feature_plot <- FeaturePlot(
	SMC,
	features="eqtl_betas",
	dims = c(1, 2),
	max.cutoff=0.8,
	reduction="umap_smc",
	repel = T,
	pt.size = 0.3, raster = F) + 
	theme(legend.position = "right", 
        legend.box = "vertical", 
        legend.title = element_text(size = 12),  
        legend.text = element_text(size = 10)) +
	theme(plot.title = element_text(hjust =  0.5)) + 
	scale_color_gradientn(colors=paletteContinuous("solarExtra"), oob=scales::squish)

ggsave(paste0("umap_color_col4_betas.png"), beta_feature_plot, width=8, height=7)
ggsave(paste0("umap_color_col4_betas.pdf"), beta_feature_plot, width=8, height=7)



# MYO9B locus: chr19_17107918_17108418 chr19_17117921
myo9b <- interaction[(interaction$Peak=="chr19-17107918-17108418") & (interaction$Coefficient=="G:cov"),]
myo9b_g <- interaction[(interaction$Peak=="chr19-17107918-17108418") & (interaction$Coefficient=="G"),]
baseline_beta <- myo9b_g$Estimate
interaction_beta <- myo9b$Estimate
#[1]  0.1597869 -0.1133157
X1 <- (interaction_beta * SMC$fibromyocyte_marker1) + baseline_beta
SMC[['eqtl_betas']] <- X1

meta <- SMC@meta.data

beta_feature_plot <- FeaturePlot(
	SMC,
	features="eqtl_betas",
	dims = c(1, 2),
	max.cutoff=0.8,
	reduction="umap_smc",
	repel = T,
	pt.size = 0.3, raster = F) + 
	theme(legend.position = "right", 
        legend.box = "vertical", 
        legend.title = element_text(size = 12),  
        legend.text = element_text(size = 10)) +
	theme(plot.title = element_text(hjust =  0.5)) + 
	scale_color_gradientn(colors=paletteContinuous("solarExtra"), oob=scales::squish)

ggsave(paste0("umap_color_myo9b_betas.png"), beta_feature_plot, width=8, height=7)
ggsave(paste0("umap_color_myo9b_betas.pdf"), beta_feature_plot, width=8, height=7)


# Looks good. Let's visualize my fibro score
score_feature_plot <- FeaturePlot(
	SMC,
	features="fibromyocyte_marker1",
	dims = c(1, 2),
	max.cutoff=0.8,
	reduction="umap_smc",
	repel = T,
	pt.size = 0.3, raster = F) + 
	theme(legend.position = "right", 
        legend.box = "vertical", 
        legend.title = element_text(size = 12),  
        legend.text = element_text(size = 10)) +
	ggtitle("FMC score") +
	theme(plot.title = element_text(hjust =  0.5)) +
	scale_color_gradientn(colors=paletteContinuous("solarExtra"), oob=scales::squish, limits=c(-0.2,0.4))

ggsave(paste0("umap_color_fibro_score.png"), score_feature_plot, width=8, height=7)
ggsave(paste0("umap_color_fibro_score.pdf"), score_feature_plot, width=8, height=7)


# HSD52 locus: "chr1_59178184","chr1-59169569-59170069"
hsd52 <- interaction[(interaction$Peak=="chr1-59169569-59170069") & (interaction$Coefficient=="G:cov"),]
hsd52_g <- interaction[(interaction$Peak=="chr1-59169569-59170069") & (interaction$Coefficient=="G"),]
baseline_beta <- hsd52_g$Estimate
interaction_beta <- hsd52$Estimate
X1 <- (interaction_beta * SMC$fibromyocyte_marker1) + baseline_beta
SMC[['eqtl_betas']] <- X1

meta <- SMC@meta.data

beta_feature_plot <- FeaturePlot(
	SMC,
	features="eqtl_betas",
	dims = c(1, 2),
	max.cutoff=0.8,
	reduction="umap_smc",
	repel = T,
	pt.size = 0.3, raster = F) + 
	theme(legend.position = "right", 
        legend.box = "vertical", 
        legend.title = element_text(size = 12),  
        legend.text = element_text(size = 10)) +
	theme(plot.title = element_text(hjust =  0.5)) + 
	scale_color_gradientn(colors=paletteContinuous("solarExtra"), oob=scales::squish)

ggsave(paste0("umap_color_hsd52_betas.png"), beta_feature_plot, width=8, height=7)
ggsave(paste0("umap_color_hsd52_betas.pdf"), beta_feature_plot, width=8, height=7)