# SMC / EC cell states and the FMC program

`FMC_characterization.Rmd` (original) defines the fibromyocyte (FMC) de-differentiation program and
validates it across external datasets: CITE-seq reference mapping, spatial transcriptomics of early and
late coronary lesions, carotid plaque stenosis, Palantir pseudotime, the in vitro serum-starve/replenish
HCASMC model, and the in vivo SMC lineage-tracing time course (ED Fig. 5).

The FMC score is the top 100 modulated-SMC genes from Wirka *et al.* 2019; place that list at
`resources/gene_sets/fmc_wirka2019_top100.txt` for `R/fmc_score.R`. The dynamic caQTL model in
`02_qtl_discovery/07_dynamic_caqtl` uses a Wirka et al. fibromyocyte module score computed on WUSTL + UVA
ATAC gene scores (see that README) as the genotype × FMC interaction term.

Still to add: the endothelial reference-mapping and EndoMT panels of ED Fig. 4e–j, if they were run from a
separate script.
