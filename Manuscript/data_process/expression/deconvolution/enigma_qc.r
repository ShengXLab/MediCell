
## Filtering cell type-specific gene expression matrix 
#Run with R3.6.3
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
deconvolution_dir <- file.path(DIR, "deconvolution/")
scRNA_dir <- file.path(RAW, "scRNA_seq/")
pbbmc_enigma_dir <- file.path(deconvolution_dir, "enigma_all_alpha/enigma.cse.trace_norm_alpha_0.1.RData")
load(pbbmc_enigma_dir)
cell_types <- dimnames(enigma.cse.test)[[3]]
filtered_genes <- list()
for (cell_type in cell_types) {
  expr_matrix <- enigma.cse.test[, , cell_type]
  n_samples_above_threshold <- rowSums(expr_matrix > 0.1)
  min_samples_1 <- ceiling(0.01 * ncol(expr_matrix))
  min_samples <- max(min_samples_1, 5)
  keep_genes <- n_samples_above_threshold >= min_samples
  filtered_genes[[cell_type]] <- rownames(expr_matrix)[keep_genes]
  message(sprintf("Cell type: %s, Genes kept: %d/%d (%.1f%%)", 
                  cell_type, 
                  sum(keep_genes), 
                  nrow(expr_matrix),
                  100 * sum(keep_genes)/nrow(expr_matrix)))
}
sapply(filtered_genes, length)
filtered_matrices <- list()
cell_types <- dimnames(enigma.cse.test)[[3]]

for (cell_type in cell_types) {
  all_genes <- dimnames(enigma.cse.test)[[1]]
  keep_genes <- filtered_genes[[cell_type]]
  keep_indices <- which(all_genes %in% keep_genes)
  filtered_mat <- enigma.cse.test[keep_indices, , cell_type]
  filtered_matrices[[cell_type]] <- filtered_mat
}
str(filtered_matrices)
cell_types <- names(filtered_matrices)

for (ctname in cell_types) {
  ct_matrix <- filtered_matrices[[ctname]]
  tmp <- as.data.frame(t(ct_matrix))
  tmp.INT <- matrix(0, nrow(tmp), ncol(tmp))
  for (i in 1:ncol(tmp)) {
    tmp.INT[, i] <- qqnorm(tmp[, i], plot.it = FALSE)$x
  }
  rownames(tmp.INT) <- rownames(tmp)
  colnames(tmp.INT) <- colnames(tmp)
  tmp.INT <- as.data.frame(tmp.INT)
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_pbmc/", ctname, "_gene_exp.csv"),
    sep = ",",
    col.names = TRUE,
    row.names = FALSE
  )
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_pbmc/", ctname, "_transformed_expression.txt"),
    sep = "\t",
    row.names = TRUE
  )
}

# Kidney datasets have limited sample size (303 glomerulus, 356 tubule samples), so genes are retained if expression > 0.1 in at least 20% of samples to relax low-expression filtering.
#glom
glom_enigma_dir <- file.path(deconvolution_dir, "cibersort_enigma_glom/count/enigma.cse.trace_alpha_0.1.RData")
load(glom_enigma_dir)
enigma.cse.test_glom <- enigma.cse.test
cell_types <- dimnames(enigma.cse.test_glom)[[3]]
filtered_genes <- list()
for (cell_type in cell_types) {
  expr_matrix <- enigma.cse.test_glom[, , cell_type]
  n_samples_above_threshold <- rowSums(expr_matrix > 0.1)
  min_samples <- ceiling(0.2 * ncol(expr_matrix))
  keep_genes <- n_samples_above_threshold >= min_samples
  filtered_genes[[cell_type]] <- rownames(expr_matrix)[keep_genes]
  message(sprintf("Cell type: %s, Genes kept: %d/%d (%.1f%%)", 
                  cell_type, 
                  sum(keep_genes), 
                  nrow(expr_matrix),
                  100 * sum(keep_genes)/nrow(expr_matrix)))
}
sapply(filtered_genes, length)
head(filtered_genes[["Bcell"]])
filtered_matrices <- list()
cell_types <- dimnames(enigma.cse.test_glom)[[3]]

for (cell_type in cell_types) {
  all_genes <- dimnames(enigma.cse.test_glom)[[1]]
  keep_genes <- filtered_genes[[cell_type]]
  keep_indices <- which(all_genes %in% keep_genes)
  filtered_mat <- enigma.cse.test_glom[keep_indices, , cell_type]
  filtered_matrices[[cell_type]] <- filtered_mat
}
str(filtered_matrices)
cell_types <- names(filtered_matrices)

for (ctname in cell_types) {
  ct_matrix <- filtered_matrices[[ctname]]
  tmp <- as.data.frame(t(ct_matrix))
  tmp.INT <- matrix(0, nrow(tmp), ncol(tmp))
  for (i in 1:ncol(tmp)) {
    tmp.INT[, i] <- qqnorm(tmp[, i], plot.it = FALSE)$x
  }
  rownames(tmp.INT) <- rownames(tmp)
  colnames(tmp.INT) <- colnames(tmp)
  tmp.INT <- as.data.frame(tmp.INT)
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_glom/", ctname, "_gene_exp.csv"),
    sep = ",",
    col.names = TRUE,
    row.names = FALSE
  )
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_glom/", ctname, "_transformed_expression.txt"),
    sep = "\t",
    row.names = TRUE
  )
}

#tub
tub_enigma_dir <- file.path(deconvolution_dir, "cibersort_enigma_tub/count/enigma.cse.trace_alpha_0.1.RData")
load(glom_enigma_dir)
enigma.cse.test_tub <- enigma.cse.test
cell_types <- dimnames(enigma.cse.test_tub)[[3]]
filtered_genes <- list()
for (cell_type in cell_types) {
  expr_matrix <- enigma.cse.test_tub[, , cell_type]
  n_samples_above_threshold <- rowSums(expr_matrix > 0.1)
  min_samples <- ceiling(0.2 * ncol(expr_matrix))
  keep_genes <- n_samples_above_threshold >= min_samples
  filtered_genes[[cell_type]] <- rownames(expr_matrix)[keep_genes]
  message(sprintf("Cell type: %s, Genes kept: %d/%d (%.1f%%)", 
                  cell_type, 
                  sum(keep_genes), 
                  nrow(expr_matrix),
                  100 * sum(keep_genes)/nrow(expr_matrix)))
}

sapply(filtered_genes, length)
head(filtered_genes[["Bcell"]])
filtered_matrices <- list()
cell_types <- dimnames(enigma.cse.test_tub)[[3]]

for (cell_type in cell_types) {
  all_genes <- dimnames(enigma.cse.test_tub)[[1]]
  keep_genes <- filtered_genes[[cell_type]]
  keep_indices <- which(all_genes %in% keep_genes)
  filtered_mat <- enigma.cse.test_tub[keep_indices, , cell_type]
  filtered_matrices[[cell_type]] <- filtered_mat
}
str(filtered_matrices)
cell_types <- names(filtered_matrices)
for (ctname in cell_types) {
  ct_matrix <- filtered_matrices[[ctname]]
  tmp <- as.data.frame(t(ct_matrix))
  tmp.INT <- matrix(0, nrow(tmp), ncol(tmp))
  for (i in 1:ncol(tmp)) {
    tmp.INT[, i] <- qqnorm(tmp[, i], plot.it = FALSE)$x
  }
  
  rownames(tmp.INT) <- rownames(tmp)
  colnames(tmp.INT) <- colnames(tmp)
  tmp.INT <- as.data.frame(tmp.INT)
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_tub/", ctname, "_gene_exp.csv"),
    sep = ",",
    col.names = TRUE,
    row.names = FALSE
  )
  write.table(
    tmp.INT,
    file = paste0(deconvolution_dir, "/cibersort_enigma_tub/", ctname, "_transformed_expression.txt"),
    sep = "\t",
    row.names = TRUE
  )
}