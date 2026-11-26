# Step 3: for each chunk of peaks (SMC pseudobulk caQTL peaks), record the range of genotype-matrix
# rows (SNPs) within +/-10 kb of each peak. Output: chunk_params_pb_hits/<chunk>.txt
#
# Input chunks: qtl/data/sample_count_mtx/SMC/chunks_pb_hits/<chunk>.txt, one peak per row
# (peak ID followed by per-cell counts), listed in chunk_names.txt.

library(data.table)
library(tidyr)

chunks <- read.table("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/chunks_pb_hits/chunk_names.txt")

# SNP coordinates per chromosome (first column of the genotype matrix: chr_pos)
geno_list <- list()
for (chrom in paste0("chr", 1:22)) {
  print(chrom)
  geno_file <- fread(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/genotyping/genotyping_combined/genotype_matrix/SMC_split_by_chr/", chrom, ".txt"))$V1
  geno <- data.frame(geno_file) %>% separate(geno_file, into = c("chr", "coord"), sep = "_")
  geno$coord <- as.numeric(geno$coord)
  geno_list[[chrom]] <- geno
}

options(scipen = 10)
for (chunk in chunks$V1[1:93]) {
  print(chunk)
  peak_file <- fread(paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/qtl/data/sample_count_mtx/SMC/chunks_pb_hits/", chunk, ".txt"))$V1
  peaks_df <- data.frame(peak_file) %>% separate(peak_file, into = c("chr", "start", "end"), sep = "-")
  peaks_df$cis_start <- as.numeric(peaks_df$start) - 10000
  peaks_df$cis_end <- as.numeric(peaks_df$end) + 10000

  n <- nrow(peaks_df)
  peak_id <- integer(n); peak_name <- character(n); cis_name <- character(n)
  counts <- integer(n); chr <- character(n); snp_id_start <- numeric(n); snp_id_end <- numeric(n)

  for (i in 1:n) {
    peak <- peaks_df[i, ]
    geno <- geno_list[[peak$chr]]
    ids <- which((geno$coord >= peak$cis_start) & (geno$coord <= peak$cis_end))
    peak_name[i] <- paste0(peak$chr, "-", peak$start, "-", peak$end)
    cis_name[i] <- paste0(peak$chr, "-", peak$cis_start, "-", peak$cis_end)
    peak_id[i] <- i
    chr[i] <- peak$chr
    counts[i] <- length(ids)
    snp_id_start[i] <- suppressWarnings(min(ids))
    snp_id_end[i] <- suppressWarnings(max(ids))
  }

  out <- data.frame(peak_id, peak_name, cis_name, counts, chr, snp_id_start, snp_id_end)
  out <- out[is.finite(rowSums(out[, c("snp_id_start", "snp_id_end")])), ]  # drop peaks with no cis SNPs
  write.table(out, paste0("/ccdg/Active/analysis/l.paullee/multiome_qtl/dynamic_qtl/data/chunk_params_pb_hits/", chunk, ".txt"),
              sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
}
