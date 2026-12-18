#Run with conda r4.4.3
library(VennDiagram)
library(grid)
library(gridExtra)
library(dplyr)
library(ggplot2)
#mhc
ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure2")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]
gene_pos_df$start <- as.numeric(gene_pos_df$start)
gene_pos_df$end <- as.numeric(gene_pos_df$end)
ct_order_pbmc <- c("CD4T","CD8T","NK","B","Mono","DC") 

TWAS_dir <- file.path(DIR, "TWAS_output")
pbmc_TWAS_SLE_dir <- file.path(TWAS_dir, "SLE", "pbmc", "summary", "FDRsig_allcelltype_result.csv")
pbmc_twas_SLE <- read.csv(pbmc_TWAS_SLE_dir)
pbmc_twas_SLE$cell_type <- factor(pbmc_twas_SLE$cell_type, levels = rev(ct_order_pbmc))
pbmc_twas_SLE_filtered <- pbmc_twas_SLE[!pbmc_twas_SLE$gene_name %in% mhc_genes, ]
gene_pos_df$chr <- factor(gene_pos_df$chr, levels = c(1:22, "X", "Y", "MT", "M"))
gene_pos_SLE_filtered <- gene_pos_df %>%
  filter(gene_name %in% pbmc_twas_SLE_filtered$gene_name)
gene_pos_SLE_ordered <- gene_pos_SLE_filtered %>%
  arrange(chr, start)
gene_order_SLE <- gene_pos_SLE_ordered$ggene_name

pbmc_TWAS_eGFR_dir <- file.path(TWAS_dir, "eGFR", "pbmc", "summary", "FDRsig_allcelltype_result.csv")
pbmc_twas_eGFR <- read.csv(pbmc_TWAS_eGFR_dir)
pbmc_twas_eGFR$cell_type <- factor(pbmc_twas_eGFR$cell_type, levels = rev(ct_order_pbmc))
pbmc_twas_eGFR_filtered <- pbmc_twas_eGFR[!pbmc_twas_eGFR$gene_name %in% mhc_genes, ]
gene_pos_df$chr <- factor(gene_pos_df$chr, levels = c(1:22, "X", "Y", "MT", "M"))
gene_pos_eGFR_filtered <- gene_pos_df %>%
  filter(gene_name %in% pbmc_twas_eGFR_filtered$gene_name)
gene_pos_eGFR_ordered <- gene_pos_eGFR_filtered %>%
  arrange(chr, start)
gene_eGFR_order <- gene_pos_eGFR_ordered$gene_name

for(ct in ct_order_pbmc) {
  assign(paste0("set_SLE_", ct), 
         unique(pbmc_twas_SLE_filtered$gene_name[pbmc_twas_SLE_filtered$cell_type == ct]))
  assign(paste0("set_eGFR_", ct), 
         unique(pbmc_twas_eGFR_filtered$gene_name[pbmc_twas_eGFR_filtered$cell_type == ct]))
}
for(ct in ct_order_pbmc) {
  SLE_set <- get(paste0("set_SLE_", ct))
  eGFR_set <- get(paste0("set_eGFR_", ct))
  common <- intersect(SLE_set, eGFR_set)
  assign(paste0("common_", ct), common)
}
SLE_eGFR_venn <- file.path(output_dir, paste0("SLE_eGFR_pbmc_FDR_venn.pdf"))
pdf(SLE_eGFR_venn, width = 12, height = 16)
grid.newpage()
pushViewport(viewport(layout = grid.layout(4, 2)))
plot_positions <- list(CD4T = c(1, 1), CD8T = c(1, 2), NK = c(2, 1), B = c(2, 2), Mono = c(3, 1), DC = c(3, 2))
for(ct in ct_order_pbmc) {
  pos <- plot_positions[[ct]]
  pushViewport(viewport(layout.pos.row = pos[1], layout.pos.col = pos[2]))
  SLE_set <- get(paste0("set_SLE_", ct))
  eGFR_set <- get(paste0("set_eGFR_", ct))
  common_set <- get(paste0("common_", ct))
  if(length(SLE_set) == 0 & length(eGFR_set) == 0) {
    grid.text(paste(ct, "\n(No significant genes)"), 
              gp = gpar(fontsize = 10))
  } else {
    venn_plot <- draw.pairwise.venn(
      area1 = length(SLE_set),
      area2 = length(eGFR_set),
      cross.area = length(common_set),
      category = c("SLE", "eGFR"),
      fill = c("#894297", "#f67d25"),
      lty = "blank",
      cex = 1.5,
      cat.cex = 1,
      cat.pos = c(0, 0),
      cat.dist = 0.08,
      cat.just = list(c(0.5, 1), c(0.5, 1)),
      ext.pos = 0,
      ext.line.lwd = 0,
      euler.d = TRUE,
      scaled = FALSE,
      inverted = FALSE,
      rotation.degree = 0
    )
  }
  grid.text(ct, x = 0.5, y = 0.92, gp = gpar(fontsize = 12, fontface = "bold"))
  popViewport()
}
dev.off()

all_class_list <- list()
for(ct in ct_order_pbmc) {
  SLE_set <- get(paste0("set_SLE_", ct))
  eGFR_set <- get(paste0("set_eGFR_", ct))
  common_set <- get(paste0("common_", ct))
  
  only_SLE <- setdiff(SLE_set, common_set)
  only_eGFR <- setdiff(eGFR_set, common_set)
  get_gene_info <- function(gid_vec, group_name){
    if(length(gid_vec)==0) return(NULL)
    gene_pos_df %>%
      filter(gene_name %in% gid_vec) %>%
      select(gene_id, gene_name) %>%
      mutate(Cell_Type = ct, Group = group_name) %>%
      relocate(Cell_Type, Group, gene_id, gene_name)
  }
  df_c <- get_gene_info(common_set, "Both_SLE_eGFR")
  df_s <- get_gene_info(only_SLE, "Only_SLE_FDRsig")
  df_e <- get_gene_info(only_eGFR, "Only_eGFR_FDRsig")

  total_class_df <- dplyr::bind_rows(df_c, df_s, df_e)
  all_class_list[[ct]] <- total_class_df
  
}
merged_class_df <- dplyr::bind_rows(all_class_list)

df_dir <- file.path(output_dir, paste0("SLE_eGFR_pbmc_",ct,"_gene_intersect.csv"))
write.csv(total_class_df, df_dir, row.names = FALSE)
