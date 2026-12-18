#Run with R4.4.3
library(scater)
library(Seurat)
library(tidyverse)
library(cowplot)
library(Matrix.utils)
library(edgeR)
library(dplyr)
library(magrittr)
library(Matrix)
library(purrr)
library(reshape2)
library(S4Vectors)
library(tibble)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
scRNA_dir <- file.path(RAW, "scRNA_seq/")
data_dir <- file.path(scRNA_dir, "pbmc_6_CellType_971samples.rds")
data <- readRDS(data_dir)
counts <- data@assays$RNA@counts
meta   <- data@meta.data
cell_types <- unique(meta$cell_label)

for(ct in cell_types) {
  cat("Processing cell type:", ct, "\n")
  idx <- meta$cell_label == ct
  sub_counts <- counts[, idx, drop=FALSE]
  sub_meta   <- meta[idx, ]
  sample_ids <- unique(sub_meta$individual)
  sample_ids <- sort(sample_ids)
  pb <- matrix(0,
               nrow = nrow(sub_counts),
               ncol = length(sample_ids),
               dimnames = list(rownames(sub_counts), sample_ids))
  for(sid in sample_ids) {
    cells <- which(sub_meta$individual == sid)
    if(length(cells) > 0) {
      pb[, sid] <- rowSums(sub_counts[, cells, drop=FALSE])
    }
  }
  out_count <- paste0(DIR, "/pseudobulk_TWAS/expression/", ct, "_pseudobulk_rawCount_971.txt")
  write.table(as.matrix(pb), file = out_count, sep = "\t", row.names = TRUE, col.names = NA, quote = FALSE)
}

gene_effective_len_dir <- paste0(RAW, "/geneid_efflen_gtf.txt")
gene_effective_len = read.csv(gene_effective_len_dir, sep='\t')
gene_effective_len = na.omit(gene_effective_len)

cell_types <- c("CD4all","CD4effCM","CD4TGFbStim","CD8eff","CD8all","CD8unknown","NKmat","NKact","Plasma","Bmem","BimmNaive","MonoC","MonoNC","DC")
for(ct in cell_types){
  input_file = paste0(DIR, "/pseudobulk_TWAS/expression/", ct, "_pseudobulk_rawCount_971.txt")
  mycounts <- read.csv(input_file, sep='\t', check.names = FALSE, row.name = "")
  mycounts$geneLength = gene_effective_len[match(rownames(mycounts), gene_effective_len$geneid),2]
  kb <- mycounts$geneLength / 1000
  countdata <- mycounts[, !colnames(mycounts) %in% "geneLength"]
  rpk <- countdata / kb
  tpm <- t(t(rpk)/colSums(rpk) * 1000000)
  tpm <- as.data.frame(tpm)
  tpm$GeneID <- rownames(tpm)  
  tpm <- tpm[, c("GeneID", setdiff(names(tpm), "GeneID"))]
  rownames(tpm) <- tpm$GeneID
  tpm$GeneID <- NULL
  tpm <- t(tpm)
  rownames(tpm) <- paste0("X", rownames(tpm))
  output_file = paste0(DIR, "/pseudobulk_TWAS/expression/", ct, "_pseudobulk_TPM_971.txt")
  write.table(tpm, file = output_file, sep = "\t", row.names = TRUE)
}

#covariant provided by Onek1k 
cov_dir <- paste0(RAW, "/individual/onek1k_provided/transposed_", ct, "_cov.tsv")
exp_dir <- paste0(DIR, "/pseudobulk_TWAS/expression/", ct, "_pseudobulk_rawCount_971.txt")
#random sample
rmsample <- c('395_396', '222_223', '888_889', '564_565', '981_982', '358_359', '962_963', '353_354', '653_654', '610_611')
for(ct in cell_types) {
  cat(ct, "\n")
  exp <- read.table(
    paste0(exp_dir, ct, "_pseudobulk_TPM_971.txt"), sep = "\t", check.names = T,header = T)
  exp_samples <- as.character(rownames(exp))
  cov <- read.table(
    paste0(cov_dir, "transposed_", ct, "_cov.tsv"),
    header = T, sep = "\t", check.names = T,row.names = 1)
  cov <- cov[, !colnames(cov) %in% rmsample]
  cov <- cov[, match(exp_samples, colnames(cov))]
  outfile <- paste0(cov_dir, "transposed_", ct, "_cov_971.tsv")
  write.table(cov, outfile, sep = "\t", quote = F, row.names = T)
}