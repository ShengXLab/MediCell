#Run with conda r4.4.3
library(ashr)              
library(mashr)              
library(dplyr)  
library(plyr) 
library(data.table)
library(tidyr)
library(ComplexHeatmap)
library(circlize)
library(pheatmap)
library(ggplot2)
library(RhpcBLASctl)
Sys.setenv(OPENBLAS_NUM_THREADS = 1)

ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure3")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]
TWAS_dir <- paste0(DIR,"TWAS_output/")
tissue_dirs <- c(paste0(TWAS_dir,"/SLE/pbmc/"), paste0(TWAS_dir,"/SLE/glom/"), paste0(TWAS_dir,"/SLE/tub/"))

twas_result <- list()
for (tissue_path in tissue_dirs) {
  tissue <- basename(tissue_path)
  csv_files <- list.files(path = tissue_path, pattern = "\\.csv$", full.names = TRUE)
  csv_files <- csv_files[!grepl("summary", csv_files)]
  for (csv_file in csv_files) {
    celltype <- gsub("\\.csv$", "", basename(csv_file))
    tissue_celltype <- paste0(tissue, "_", celltype)
    data <- read.csv(csv_file)
    length(data$gene)
 #   data <- data[!data$gene_name %in% mhc_genes,]
#    data <- data[abs(data$effect_size) < 100 & data$pvalue > 1e-20 & data$pvalue <= 1, ]
    data$se <- sqrt(((data$effect_size)^2) / qchisq(data$pvalue, 1, lower.tail = FALSE))
    twas_result[[tissue_celltype]] <- data
  }
}
all_genes <- unique(unlist(lapply(twas_result, function(x) x$gene)))
tissue_celltype <- names(twas_result)

Bhat <- matrix(NA, nrow=length(all_genes), ncol=length(tissue_celltype), dimnames=list(all_genes, tissue_celltype))
Shat <- matrix(NA, nrow=length(all_genes), ncol=length(tissue_celltype), dimnames=list(all_genes, tissue_celltype))

for (i in seq_along(tissue_celltype)) {
  df <- twas_result[[i]]
  idx <- match(df$gene, rownames(Bhat))
  Bhat[idx, i] <- df$zscore 
  Shat[idx, i] <- df$se 
}

data = mash_set_data(Bhat, Shat, alpha = 0, zero_check_to = 0)
m.1by1 = mash_1by1(data, alpha = 0)
lfsr_mat = get_lfsr(m.1by1)
keep = rowSums(lfsr_mat < 0.05, na.rm = TRUE) >= 1  

pm_1by1 <- m.1by1$result$PosteriorMean
colnames(pm_1by1) <- paste0(colnames(pm_1by1), "_pm")
lfsr_1by1 <- m.1by1$result$lfsr
colnames(lfsr_1by1) <- paste0(colnames(lfsr_1by1), "_lfsr")
psd_1by1 <- m.1by1$result$PosteriorSD
colnames(psd_1by1) <- paste0(colnames(psd_1by1), "_sd")
lfsr_keep <- lfsr_1by1[keep, ]
pm_keep   <- pm_1by1[keep, ]
psd_keep  <- psd_1by1[keep, ]
lfsr_sig_gene_df <- cbind(
  gene = rownames(lfsr_keep),
  as.data.frame(lfsr_keep),
  as.data.frame(pm_keep),
  as.data.frame(psd_keep)
)
lfsr_sig_gene_df$symbol <- gene_pos_df$gene_name[match(lfsr_sig_gene_df$gene, gene_pos_df$gene_id)]
lfsr_sig_gene_df$gene <- lfsr_sig_gene_df$symbol
lfsr_sig_gene_dir <- paste0(output_dir,"sig_genes_lfsr_nomhc.csv")
write.csv(lfsr_sig_gene_df, lfsr_sig_gene_dir, row.names = TRUE)

Bhat <- Bhat[keep, ]
Shat <- Shat[keep, ]
Vhat <- diag(ncol(Bhat))

data = mash_set_data(Bhat, Shat,alpha = 0, zero_check_to = 0)
m.1by1 = mash_1by1(data, alpha = 0)
strong.idx = get_significant_results(m.1by1, 0.05)
random.idx = sample(1:nrow(data$Bhat),8000)
data.random <- mash_set_data(Bhat[random.idx, ], Shat[random.idx, ])
data.strong <- mash_set_data(Bhat[strong.idx, ], Shat[strong.idx, ])

U.c <- cov_canonical(data.random)
U.pca <- cov_pca(data.strong, 5)
U.ed <- cov_ed(data.strong, U.pca)
Ulist <- c(U.c, U.ed)
m.fit <- mash(data.random, Ulist = Ulist, outputlevel = 1)
m.final <- mash(mash_set_data(Bhat, Shat), Ulist = m.fit$fitted_g$Ulist, outputlevel = 2)
mashr_dir <- paste0(DIR,"SLE_mashr_check_20261209_nomhc.RData")
save.image(mashr_dir)

all_conditions <- colnames(get_lfsr(m.final))
shared_matrix <- get_pairwise_sharing(m.final, lfsr = 0.05)
conditions_df <- data.frame(
  Condition = all_conditions,
  Tissue = gsub("_.*", "", all_conditions),
  CellType = gsub(".*_", "", all_conditions)
)
mashrplot_dir <- paste0(output_dir,"SLE_clustered_heatmap_filtered_atleast1sig_nomhc.pdf")
pdf(mashrplot_dir, width = 12, height = 10)
Heatmap(shared_matrix, name = "Shared %",
        col = colorRamp2(breaks = c(0, 0.5, 1.0), colors = c("#89c760", "#ffffff", "#ae2f22")),
        cluster_rows = TRUE, cluster_columns = TRUE,
        clustering_distance_rows = function(x) as.dist(1 - as.matrix(x)),
        clustering_distance_columns = function(x) as.dist(1 - as.matrix(x)),
        clustering_method_rows = "complete",
        clustering_method_columns = "complete",
        show_row_dend = TRUE, show_column_dend = TRUE,
        row_dend_width = unit(3, "cm"), column_dend_height = unit(3, "cm"),
        row_names_gp = gpar(fontsize = 11),
        column_names_gp = gpar(fontsize = 11),
        column_names_rot = 45,
        rect_gp = gpar(col = "gray90", lwd = 0.3),
        border = FALSE)
dev.off()
shared_matrix_dir <- paste0(output_dir,"mashr_ct_shared_nomhc.csv")
write.csv(shared_matrix, shared_matrix_dir, row.names = T)
