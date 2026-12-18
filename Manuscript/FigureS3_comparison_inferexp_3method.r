#Run with conda r4.4.3
library(Seurat)
library(dplyr)
library(tidyr)
library(stringr)
library(data.table)
library(ggplot2)
library(grid)
library(Matrix)
library(reshape2)
library(RColorBrewer)
library(gridExtra)
library(uwot)
library(ggrepel)
library(corrplot)
library(tibble)
library(patchwork)
library(matrixStats)
ROOT <- "."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "FigureS")
exp_dir <- file.path(DIR, "deconvolution/")
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC") 

#scRNA-seq expression from pseudobulk
gt_path <- file.path(exp_dir, "scRNA_exp/")
expression_truth <- list()
for(ct in celltypes) {
  filename <- paste0(gt_path, ct, "_ground_truth_expression.txt")
    gt_data <- read.delim(filename, sep = "\t", check.names = FALSE)
    rownames(gt_data) <- gt_data[, 1]
    gt_data <- gt_data[, -1, drop = FALSE]
    expression_truth[[ct]] <- as.matrix(gt_data)
}
#cibersort+ENIGMA
cben_path <- file.path(exp_dir, "cibersort_enigma/")
expression_cben <- list()
for(ct in celltypes) {
  filename <- paste0(cben_path, ct, "_cb_en_expression.txt")
    cben_data <- read.delim(filename, sep = "\t", check.names = FALSE)
    expression_cben[[ct]] <- as.matrix(cben_data)
}
#ENIGMA one step deconvolution
enigma_path <- file.path(exp_dir, "onestep_enigma/")
expression_enigma <- list()
for(ct in celltypes) {
  filename <- paste0(enigma_path, "enigma_expression_", ct,".txt")
    enigma_data <- read.delim(filename, sep = "\t", check.names = FALSE)
    rownames(enigma_data) <- enigma_data[, 1]
    enigma_data <- enigma_data[, -1, drop = FALSE]
    expression_enigma[[ct]] <- as.matrix(enigma_data)
}
#BayesPrism
bp_path <- file.path(exp_dir, "bayesprism/")
expression_bayesprism <- list()
for(ct in celltypes) {
  filename <- paste0(bp_path, ct, "_expression.txt")
    bp_data <- read.delim(filename, sep = "\t", check.names = FALSE)
    rownames(bp_data) <- bp_data[, 1]
    bp_data <- bp_data[, -1, drop = FALSE]
    expression_bayesprism[[ct]] <- as.matrix(bp_data)
}


calculate_sample_level_correlation_corrected <- function(truth_mat, method_mat, celltype, method_name) {
  if(nrow(method_mat) < ncol(method_mat)) {
    method_mat <- t(method_mat)
  }
  common_genes <- intersect(rownames(truth_mat), rownames(method_mat))

  common_samples <- intersect(colnames(truth_mat), colnames(method_mat))
  if(length(common_genes) == 0 || length(common_samples) == 0) {
    return(NULL)
  }
  truth_common <- truth_mat[common_genes, common_samples, drop = FALSE]
  method_common <- method_mat[common_genes, common_samples, drop = FALSE]
  
  truth_samples <- t(truth_common)
  method_samples <- t(method_common)
  sample_cors <- numeric(nrow(truth_samples))
  for(i in 1:nrow(truth_samples)) {
    sample_cors[i] <- cor(truth_samples[i, ], method_samples[i, ], 
                         method = "pearson", use = "complete.obs")
  }
  names(sample_cors) <- rownames(truth_samples)
  list(
    celltype = celltype,
    method = method_name,
    sample_correlations = sample_cors,
    summary = data.frame(
      CellType = celltype,
      Method = method_name,
      Median_Correlation = median(sample_cors, na.rm = TRUE),
      IQR = IQR(sample_cors, na.rm = TRUE),
      Mean_Correlation = mean(sample_cors, na.rm = TRUE),
      N_Samples = length(common_samples),
      N_Genes = length(common_genes)
    )
  )
}

all_results_corrected <- list()
performance_summary_corrected <- data.frame()
for(ct in celltypes) {
  if(ct %in% names(expression_truth) && 
     ct %in% names(expression_cben) && 
     ct %in% names(expression_bayesprism) && 
     ct %in% names(expression_enigma)) {
    truth_mat <- expression_truth[[ct]]
    cben_mat <- expression_cben[[ct]]
    bp_mat <- expression_bayesprism[[ct]]
    enigma_mat <- expression_enigma[[ct]]
    truth_samples <- str_remove(colnames(truth_mat), "^X")
    cben_samples <- str_remove(colnames(cben_mat), "^X")
    bp_samples <- str_remove(colnames(bp_mat), "^X")
    enigma_samples <- str_remove(colnames(enigma_mat), "^X")
    colnames(truth_mat) <- truth_samples
    colnames(cben_mat) <- cben_samples
    colnames(bp_mat) <- bp_samples
    colnames(enigma_mat) <- enigma_samples
    common_samples <- intersect(truth_samples, enigma_samples)
    common_samples <- intersect(common_samples, bp_samples)
    common_samples <- intersect(common_samples, cben_samples)
    if(length(common_samples) > 0) {
      truth_common <- truth_mat[, common_samples, drop = FALSE]
      cben_common <- cben_mat[, common_samples, drop = FALSE]
      bp_common <- bp_mat[, common_samples, drop = FALSE]
      enigma_common <- enigma_mat[, common_samples, drop = FALSE]
      cben_sample_cors <- numeric(length(common_samples))
      bp_sample_cors <- numeric(length(common_samples))
      enigma_sample_cors <- numeric(length(common_samples))
      
      for(i in 1:length(common_samples)) {
        sample <- common_samples[i]
        common_genes_cben <- intersect(rownames(truth_common), rownames(cben_common))
        common_genes_bp <- intersect(rownames(truth_common), rownames(bp_common))
        common_genes_enigma <- intersect(rownames(truth_common), rownames(enigma_common))
        if(length(common_genes_bp) > 10) {
          bp_sample_cors[i] <- cor(truth_common[common_genes_bp, sample], 
                                  bp_common[common_genes_bp, sample], 
                                  use = "complete.obs")
        }
        if(length(common_genes_cben) > 10) {
          cben_sample_cors[i] <- cor(truth_common[common_genes_cben, sample], 
                                      cben_common[common_genes_cben, sample], 
                                      use = "complete.obs")
        }
        if(length(common_genes_enigma) > 10) {
          enigma_sample_cors[i] <- cor(truth_common[common_genes_enigma, sample], 
                                      enigma_common[common_genes_enigma, sample], 
                                      use = "complete.obs")
        }
      }
      performance_summary_corrected <- rbind(performance_summary_corrected,
        data.frame(
          CellType = ct,
          Method = "BayesPrism",
          Mean_Correlation = mean(bp_sample_cors, na.rm = TRUE),
          Median_Correlation = median(bp_sample_cors, na.rm = TRUE),
          N_Samples = sum(!is.na(bp_sample_cors))
        ),
        data.frame(
          CellType = ct,
          Method = "Cibersort + ENIGMA",
          Mean_Correlation = mean(cben_sample_cors, na.rm = TRUE),
          Median_Correlation = median(cben_sample_cors, na.rm = TRUE),
          N_Samples = sum(!is.na(cben_sample_cors))
        ),
        data.frame(
          CellType = ct,
          Method = "ENIGMA",
          Mean_Correlation = mean(enigma_sample_cors, na.rm = TRUE),
          Median_Correlation = median(enigma_sample_cors, na.rm = TRUE),
          N_Samples = sum(!is.na(enigma_sample_cors))
        )
      )
    }
  }
}
print(performance_summary_corrected)

heatmap_data <- performance_summary_corrected %>%
  select(CellType, Method, Mean_Correlation) %>%
  pivot_wider(names_from = Method, values_from = Mean_Correlation) %>%
  as.data.frame()

rownames(heatmap_data) <- heatmap_data$CellType
heatmap_matrix <- as.matrix(heatmap_data[, -1])
celltype_order <- c("CD4T","CD8T","NK","B","Mono","DC")
heatmap_matrix <- heatmap_matrix[celltype_order, ]

correlation_summary_3method_df_dir <- file.path(output_dir, "method_performance_summary.csv")
write.csv(performance_summary_corrected, correlation_summary_3method_df_dir, row.names = FALSE)

boxplot_data <- data.frame()
for(ct in celltypes) {
  if(ct %in% names(expression_truth) && 
     ct %in% names(expression_bayesprism) && 
     ct %in% names(expression_cben) &&
     ct %in% names(expression_enigma)) {
    
    truth_mat <- expression_truth[[ct]]
    bp_mat <- expression_bayesprism[[ct]]
    cben_mat <- expression_cben[[ct]]
    enigma_mat <- expression_enigma[[ct]]
    
    truth_samples <- str_remove(colnames(truth_mat), "^X")
    bp_samples <- str_remove(colnames(bp_mat), "^X")
    enigma_samples <- str_remove(colnames(enigma_mat), "^X")
    cben_samples <- colnames(cben_mat)
    
    colnames(truth_mat) <- truth_samples
    colnames(bp_mat) <- bp_samples
    colnames(enigma_mat) <- enigma_samples
    
    common_samples <- intersect(truth_samples, enigma_samples)
    common_samples <- intersect(common_samples, bp_samples)
    common_samples <- intersect(common_samples, cben_samples)
    
    if(length(common_samples) > 0) {
      truth_common <- truth_mat[, common_samples, drop = FALSE]
      bp_common <- bp_mat[, common_samples, drop = FALSE]
      enigma_common <- enigma_mat[, common_samples, drop = FALSE]
      cben_common <- cben_mat[, common_samples, drop = FALSE]
      
      #calculate correlation between sample level
      for(sample in common_samples) {
        common_genes_bp <- intersect(rownames(truth_common), rownames(bp_common))
        common_genes_enigma <- intersect(rownames(truth_common), rownames(enigma_common))
        common_genes_cben <- intersect(rownames(truth_common), rownames(cben_common))

        if(length(common_genes_bp) > 10) {
          bp_cor <- cor(truth_common[common_genes_bp, sample], 
                       bp_common[common_genes_bp, sample], 
                       use = "complete.obs")
          boxplot_data <- rbind(boxplot_data,
                               data.frame(CellType = ct,
                                         Method = "BayesPrism",
                                         Correlation = bp_cor,
                                         Sample = sample))
        }
        
        if(length(common_genes_enigma) > 10) {
          enigma_cor <- cor(truth_common[common_genes_enigma, sample], 
                           enigma_common[common_genes_enigma, sample], 
                           use = "complete.obs")
          boxplot_data <- rbind(boxplot_data,
                               data.frame(CellType = ct,
                                         Method = "ENIGMA",
                                         Correlation = enigma_cor,
                                         Sample = sample))
        }

        if(length(common_genes_cben) > 10) {
          cben_cor <- cor(truth_common[common_genes_cben, sample], 
                       cben_common[common_genes_cben, sample], 
                       use = "complete.obs")
          boxplot_data <- rbind(boxplot_data,
                               data.frame(CellType = ct,
                                         Method = "Cibersort + ENIGMA",
                                         Correlation = cben_cor,
                                         Sample = sample))
        }
      }
    }
  }
}
celltype_order <- c("CD4T","CD8T","NK","B","Mono","DC")
boxplot_data$CellType <- factor(boxplot_data$CellType, levels = celltype_order)

correlation_3method_dir <- file.path(output_dir, "FigureS3_correlation_3method_boxplot.pdf")
pdf(correlation_3method_dir, width = 6, height = 4)
ggplot(boxplot_data, aes(x = CellType, y = Correlation, fill = Method)) +
  geom_boxplot(position = position_dodge(0.8), alpha = 0.7, outlier.shape = NA) +
  scale_fill_manual(values = c("BayesPrism" = "#005246", "ENIGMA" = "#ffe8d1", "Cibersort + ENIGMA" = "#f67d25")) +
  labs(title = "Sample-level Expression Correlation with Ground Truth",
       x = "Cell Type", 
       y = "Pearson Correlation") +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
        axis.text.x = element_text(angle = 45, hjust = 1), 
        legend.position = "top") +
  ylim(0.7, 1.05)
dev.off()

boxplot_data_dir <- file.path(output_dir, "correlation_boxplot_data.csv")
write.csv(boxplot_data, boxplot_data_dir, row.names = FALSE)
