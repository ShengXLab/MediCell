library(data.table)
library(tidyr)
library(dplyr)
library(BayesPrism)
library(ggplot2)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
gene_ref_dir <- file.path(DIR, "index/gene_pos_grch37.82.csv")

#bayesprism
#Run with conda environment bayesprism
bayesprism_dir <- paste0(DIR, "/deconvolution/bayesprism/pbmc_bayesprism_full_results.RData")
load(bayesprism_dir)
pbmc.exp <- onek1k.res@posterior.initial.cellState@Z
gene_ref <- read.csv(gene_ref_dir)
pbmc_genes <- dimnames(pbmc.exp)[[2]]
coding_gene <- intersect(pbmc_genes,gene_ref$gene_id[gene_ref$gene_type %in% "protein_coding"])

celltypes <- dimnames(pbmc.exp)[[3]]
expression_list <- list()
for(ct in celltypes) {
  expr_matrix <- t(pbmc.exp[, coding_gene, ct])
  expression_list[[ct]] <- expr_matrix
  output_df <- data.frame(Gene = rownames(expr_matrix), expr_matrix)
  filename <- paste0(DIR, "/deconvolution/bayesprism/",ct, "_expression.txt")
  write.table(output_df, filename, sep = "\t", row.names = FALSE, quote = FALSE)
}

#groundtruth
#Run with conda environment R4.4.3
library(data.table)
library(tidyr)
library(dplyr)
library(stringr)
library(pheatmap)
library(ggplot2)
gene_ref <- read.csv(gene_ref_dir)
ground_truth_dir <- file.path(RAW, "scRNA_seq/scTPM971_direct.RData")
load(ground_truth_dir)
pbmc_genes <- rownames(combined_data)
coding_gene <- intersect(pbmc_genes,gene_ref$gene_id[gene_ref$gene_type %in% "protein_coding"])
sample_names_full <- colnames(combined_data)
sample_names <- unique(sapply(strsplit(sample_names_full, "_"), function(x) {
  paste(x[1:(length(x)-1)], collapse = "_")
}))
celltypes <- unique(sapply(strsplit(sample_names_full, "_"), function(x) {
  tail(x, 1)
}))

expression_list <- list()
for(ct in celltypes) {
    ct_columns <- grep(paste0("_", ct, "$"), sample_names_full, value = TRUE)
    expr_matrix <- combined_data[coding_gene, ct_columns, drop = FALSE]
    new_colnames <- sapply(strsplit(colnames(expr_matrix), "_"), function(x) {
      paste(head(x, -1), collapse = "_")
    })
    colnames(expr_matrix) <- new_colnames
    ct_df <- data.frame(Gene = rownames(expr_matrix), expr_matrix)
    expression_list[[ct]] <- ct_df
    filename <- paste0(DIR, "/deconvolution/scRNA_exp/", ct, "_ground_truth_expression.txt")
    write.table(ct_df, filename, sep = "\t", row.names = FALSE, quote = FALSE)
}

#cibersort+ENIGMA
#Run with conda environment R3.6.3
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC")
enigma_dir <- file.path(DIR, "deconvolution/enigma_all_alpha/enigma.cse.trace_norm_alpha_0.1.RData")
load(enigma_dir)
boolvec = str_detect(dimnames(enigma.cse.test)[[2]], "^X1_")
tmp <- ifelse(boolvec, gsub("^.", "", dimnames(enigma.cse.test)[[2]]), dimnames(enigma.cse.test)[[2]])
dimnames(enigma.cse.test)[[2]] <- tmp
expression_enigma_corrected <- list()
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC")
for(ct in celltypes) {
  enigma_infered <- enigma.cse.test[,,ct]
  colnames(enigma_infered) <- str_remove(colnames(enigma_infered), "^X")
  expression_enigma_corrected[[ct]] <- enigma_infered
  filename <- paste0(DIR, "deconvolution/cibersort_enigma/", ct, "_cb_en_expression.txt")
  write.table(enigma_infered, filename, sep = "\t", row.names = TRUE, quote = FALSE)
}
expression_enigma <- expression_enigma_corrected

#enigma in one step
#Run with conda environment R3.6.3
library(ENIGMA)
library(dplyr)
one_step_enigma_dir <- file.path(DIR, "deconvolution/onestep_enigma/count/myenigma_alpha0.1.RData")
load(one_step_enigma_dir)

gene_names <- dimnames(enigma.cse.test)[[1]]
sample_names <- dimnames(enigma.cse.test)[[2]]
celltype_names <- dimnames(enigma.cse.test)[[3]]

for (i in 1:length(celltype_names)) {
  celltype <- celltype_names[i]
  expr_matrix <- enigma.cse.test[,,i]
  expr_df <- as.data.frame(expr_matrix)
  rownames(expr_df) <- gene_names
  colnames(expr_df) <- sample_names
  expr_df$Gene <- rownames(expr_df)
  expr_df <- expr_df[, c("Gene", sample_names)]
  filename <- file.path(DIR, "deconvolution/onestep_enigma/enigma_expression_", celltype, ".txt")
  write.table(expr_df, file = filename, sep = "\t", quote = FALSE, row.names = FALSE)
  cat(filename, "\n")
}