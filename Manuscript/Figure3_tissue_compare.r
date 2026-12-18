#Run with conda r4.4.3
library(ggplot2)
library(dplyr)
library(extrafont)
library(patchwork)
library(cluster)
library(pheatmap)
library(tidyr)
library(textshape)
library(ggVennDiagram)

fill_colors <- c(
  common = "#E0A820",
  kidney = "#6088A0",
  glom = "#C8D786",
  tub = "#404828",
  pbmc = "#C84008"
)
ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure3")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]

TWAS_dir <- paste0(DIR,"TWAS_output/")
TWAS_FDR_pbmc <- paste0(TWAS_dir, "/SLE/pbmc/summary/FDRsig_allcelltype_result.csv")
TWAS_FDR_glom <- paste0(TWAS_dir, "/SLE/glom/summary/FDRsig_allcelltype_result.csv")
TWAS_FDR_tub <- paste0(TWAS_dir, "/SLE/tub/summary/FDRsig_allcelltype_result.csv")
#pbmc
pbmc_twas <- read.csv(TWAS_FDR_pbmc)
custom_cell_order <- rev(c("DC","Mono","NK","CD4T","CD8T","B")) 
pbmc_twas_filtered <- pbmc_twas[!pbmc_twas$gene_name %in% mhc_genes, ]
#glom
glom_twas <- read.csv(TWAS_FDR_glom)
custom_cell_order <- rev(c("Endo","Podo","MC","MNP","NK","NKT","CD8T","Th_cell","Bcell")) 
glom_twas_filtered <- glom_twas[!glom_twas$gene_name %in% mhc_genes, ]
#tub
tub_twas <- read.csv(TWAS_FDR_tub)
custom_cell_order <- rev(c("PT","LOH","DCT","CDICA","CDICB","MNP","Plasmacytoid_DC","NK","NKT","CD8T","Th_cell","Bcell")) 
tub_twas[which(tub_twas$cell_type=='Plasmacytoid_DC'),'cell_type']='pDC'
tub_twas_filtered <- tub_twas[!tub_twas$gene_name %in% mhc_genes, ]

pbmc_gene <- unique(pbmc_twas_filtered$gene_id)
glom_gene <- unique(glom_twas_filtered$gene_id)
glom_gene <- sub("\\..*", "", glom_gene)
tub_gene <- unique(tub_twas_filtered$gene_id)
tub_gene <- sub("\\..*", "", tub_gene)
kidney_gene <- unique(c(glom_twas_filtered$gene_id,tub_twas_filtered$gene_id))
kidney_gene <- sub("\\..*", "", kidney_gene)

pbmc_specific <- setdiff(pbmc_gene,kidney_gene)
kidney_specific <- setdiff(kidney_gene,pbmc_gene)
glom_specific <- setdiff(glom_gene,tub_gene)
tub_specific <- setdiff(tub_gene,glom_gene)
tissue_common <- intersect(kidney_gene,pbmc_gene)
max_length <- max(length(pbmc_specific), length(kidney_specific), length(tissue_common))

#venn
gene_list <- list(
  PBMC = unique(pbmc_gene),
  Glom = unique(glom_gene),
  Tub  = unique(tub_gene)
)
A <- gene_list$PBMC
B <- gene_list$Glom
C <- gene_list$Tub

only_A <- setdiff(A, union(B,C))
only_B <- setdiff(B, union(A,C))
only_C <- setdiff(C, union(A,B))
AB_only <- setdiff(intersect(A,B), C)
AC_only <- setdiff(intersect(A,C), B)
BC_only <- setdiff(intersect(B,C), A)
ABC_all <- intersect(intersect(A,B), C)

venn_all_genes <- list(
  pbmc_specific = only_A,
  glom_specific = only_B,
  tub_specific = only_C,
  pbmc_and_glom = AB_only,
  pbmc_and_tub = AC_only,
  glom_and_tub = BC_only,
  pbmc_glom_tub = ABC_all
)
sapply(venn_all_genes, length)
gene_df <- data.frame()
for(region in names(venn_all_genes)){
  temp <- data.frame(
    gene_id = venn_all_genes[[region]],
    venn_region = region
  )
  gene_df <- rbind(gene_df, temp)
}
idx <- match(gene_df$gene_id, gene_pos_df$gene_id)
gene_df$gene_name <- gene_pos_df$gene_name[idx]

venndata_dir <- paste0(output_dir,"venn_all_genes_nomhc.csv")
write.csv(gene_df, file = venndata_dir, row.names = FALSE)

vennplot_dir <- paste0(output_dir,"tissue_venn_fdr_nomhc.pdf")
pdf(vennplot_dir,width = 6,height = 6)
ggVennDiagram(
  gene_list, 
  label_alpha = 0, 
  label = "count",
  label_size = 10,
  category.names = c("PBMC", "Glom", "Tub")) +
  scale_fill_gradient(low = "#FFFFFF", high = "#89c760") +
  theme(
    legend.position = "none",
    text = element_text(size = 20))
dev.off()

# Enrichment results from DAVID functional annotation cluster
# Input gene sets were extracted from venn_all_genes_nomhc.csv (gene_df$venn_region)
# DAVID analysis was performed by DAVID online
DAVID_dir <- paste0(DIR,"DAVID/tissue/")
pbmc_specific_dir <- paste0(DAVID_dir,"DAVIDFunctAnnotClusterReport_pbmc_specific_nomhc_2026-12-09.csv")
pbmc_specific_func <- read.csv(pbmc_specific_dir)
glom_specific_dir <- paste0(DAVID_dir,"DAVIDFunctAnnotClusterReport_glom_specific_nomhc_2026-12-09.csv")
glom_specific_func <- read.csv(glom_specific_dir)
tub_specific_dir <- paste0(DAVID_dir,"DAVIDFunctAnnotClusterReport_tub_specific_nomhc_2026-12-09.csv")
tub_specific_func <- read.csv(tub_specific_dir)
kidney_total_dir <- paste0(DAVID_dir,"DAVIDFunctAnnotClusterReport_kidney_nomhc_2026-12-09.csv")
kidney_total_func <- read.csv(kidney_total_dir)
common_dir <- paste0(DAVID_dir,"DAVIDFunctAnnotClusterReport_common_nomhc_2026-12-09.csv")
common_func <- read.csv(common_dir)

pbmc_specific_func$tissue <- "PBMC"
glom_specific_func$tissue<- "Glom"
tub_specific_func$tissue  <- "Tubule"
kidney_total_func$tissue <- "Kidney"
common_func$tissue       <- "Common"
enrich_combined <- rbind(
  pbmc_specific_func,
  glom_specific_func,
  tub_specific_func,
  kidney_total_func,
  common_func
)
enrich_data_dir <- paste0(output_dir,"tissue_enrichment.csv")
write.csv(enrich_combined, enrich_data_dir, row.names = FALSE)
