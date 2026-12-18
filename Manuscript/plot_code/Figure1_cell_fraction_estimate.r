#Run with conda r4.4.3
library(data.table)
library(tidyr)
library(dplyr)
library(ggplot2)
library(dplyr)
library(Seurat)
library(uwot)
library(ggrepel)
library(corrplot)
library(tibble)
custom_cell_order <- rev(c("CD4T","CD8T","NK","Plasma","B","Mono","DC"))
cell_color_palettes <- list(
  pbmc = c(
    "DC" = "#fee301",
    "Mono" = "#f67d25",
    "NK" = "#89c760",
    "CD4T" = "#5b2d7c",
    "CD8T" = "#9983bd",
    "B" = "#bf6cac",
    "Plasma" = "#ae2f22"
  ))
ROOT <- "."
DIR <- file.path(ROOT, "processed_intermediate/")
RAW <- file.path(ROOT, "raw_data/")
output_dir <- file.path(ROOT, "figure", "Figure1")

ref10sample_dir <- file.path(RAW, "scRNA_seq/pbmc_7_CellType_10samples.rds")
data= readRDS(ref10sample_dir)
data[["RNA"]]@meta.features <- data.frame(row.names = rownames(data[["RNA"]])) 

DefaultAssay(data) <- "RNA"
data@assays$SCT <- NULL

data <- NormalizeData(data)
data <- FindVariableFeatures(data)
data <- ScaleData(data, vars.to.regress = c("percent.mt", "pool"))
data <- RunPCA(data)
data <- RunUMAP(data, dims = 1:15)

df1 <- data@reductions$umap@cell.embeddings %>%
  as.data.frame() %>%
  cbind(cluster = data@meta.data$cell_label)

centers <- df1 %>%
  group_by(cluster) %>%
  summarise(
    UMAP_1 = median(UMAP_1),
    UMAP_2 = median(UMAP_2)
  )

umap_dir <- file.path(output_dir, "UMAP_10sample.pdf")
pdf(umap_dir, width = 7, height = 6)
legend_order <- c("CD4T", "CD8T","NK",  "B", "Plasma","Mono", "DC")
df1$cluster <- factor(df1$cluster, levels = legend_order)
centers$cluster <- factor(centers$cluster, levels = legend_order)
total_cells <- nrow(df1)
plot_title <- paste("10 PBMC samples (", total_cells, " cells)", sep = "")
plot1 <- ggplot(df1, aes(UMAP_1, UMAP_2, color = cluster)) +
  geom_point(size = 0.01, alpha = 0.1) +
  geom_point(size = 0.5) +
  theme_classic() +
  labs(
    x = "UMAP1", 
    y = "UMAP2", 
    title = plot_title,
    color = "Cell Type"
  ) +
  scale_color_manual(
    values = cell_color_palettes$pbmc,
    limits = legend_order,
    drop = FALSE
  )
plot_final <- plot1 +
  theme(
    aspect.ratio = 1,
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.line = element_line(
      color = "black",
      linewidth = 0.8
    ),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    axis.text  = element_text(size = 22, color = "black"),
    axis.title = element_text(face = "plain", size = 24),
    plot.title = element_text(
      hjust = 0.5, 
      size = 24,
      margin = margin(b = 10)
    ),
    legend.position = "none"
  ) +
  scale_x_continuous() +
  scale_y_continuous()
print(plot_final)
dev.off()

frac_dir <- file.path(DIR, "cibersort/CIBERSORTx_Job129_Adjusted_pbmc_54genes.txt")
frac <- read.table(frac_dir, header = T,stringsAsFactors = F,sep = "\t")
rownames(frac) <- frac$Mixture
data <- frac[,2:(dim(frac)[2]-3)]
data_ordered_sample <- data[order(data$CD4T, decreasing = TRUE), ]
sample_order <- rownames(data_ordered_sample)
plot <- data_ordered_sample %>%
  rownames_to_column(var = "celltype") %>%
  gather(cell, fraction, -celltype) %>%
  mutate(
    cell = factor(cell, levels = custom_cell_order),
    celltype = factor(celltype, levels = sample_order)
  )

cellfraction_cibersort_dir <- file.path(output_dir,"cellfraction_from_cibersort.pdf")
pdf(cellfraction_cibersort_dir, width = 12, height = 6)
ggplot(plot, aes(x = celltype, y = fraction, fill = cell)) +
  geom_col(position = "stack", width = 0.8) +
  scale_fill_manual(
    values = cell_color_palettes$pbmc,
    limits = custom_cell_order,
    breaks = custom_cell_order,
    name = "Cell Type",
    guide = guide_legend(
      nrow = 7,
      byrow = TRUE,
      reverse = TRUE
    )
  ) +
  labs(title = "PBMC", y = "Cell Fraction", x = "Individual") +
  theme_minimal() +
  theme(
    axis.text.x = element_text(size = 20),
    axis.text.y = element_blank(),
    axis.title = element_text(size = 20),
    legend.position = "right",
    legend.text = element_text(size = 20),
    legend.title = element_text(size = 20),
    panel.grid = element_blank()
  ) +
  coord_flip()
dev.off()