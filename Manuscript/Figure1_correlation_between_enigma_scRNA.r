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
output_dir <- file.path(ROOT, "figure", "Figure1")
raw_dir <- file.path(ROOT, "raw_data/")
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC") 
cell_color_palettes <- list(
  pbmc = c(
    "DC" = "#fee301",
    "Mono" = "#f67d25",
    "NK" = "#89c760",
    "CD4T" = "#5b2d7c",
    "CD8T" = "#9983bd",
    "B" = "#bf6cac"
  ))
#cellfrac+expcorr boxplot
pseudobulk_dir <- file.path(raw_dir, "scRNA_seq/pbmc_6_CellType_971samples.rds")
for.pseudo.bulk.pbmc <- readRDS(pseudobulk_dir)
cbs_frac_dir <- file.path(DIR, "cibersort/CIBERSORTx_Job129_Adjusted_pbmc_54genes.txt")
cbs_frax <- fread(cbs_frac_dir)
alpha0.1_dir <- file.path(DIR, "deconvolution/enigma_all_alpha/all_alpha_correlation_results_6ct.csv")
alpha0.1 <- read.csv(alpha0.1_dir)

cbs_frax <- cbs_frax %>% select(-(last_col(2):last_col()))
cbs_frax$B <- cbs_frax[["Plasma"]] + cbs_frax[["B"]]
cbs_frax$Plasma <- NULL

frax = data.frame(s = for.pseudo.bulk.pbmc$individual, ct = for.pseudo.bulk.pbmc$cell_label)
frax = dplyr::count(frax, s, ct)
frax = pivot_wider(frax, names_from = ct, values_from = n, values_fill = list(n = 0))
frax$s <- paste0("X", frax$s)  
identical(frax$s, cbs_frax$Mixture)  #T

rs <- rowSums(frax[,-1])
tmp <- lapply(frax[,-1], function(ct){ct/rs})
frax <- data.frame(frax[,1], tmp)
rowSums(frax[,-1])
cbs_frax <- as.data.frame(cbs_frax)
colnames(frax)[1] <- "Mixture"

cbs_tmp <- cbs_frax %>% 
  select(Mixture,CD4T,CD8T,NK,B,Mono,DC) %>% 
  pivot_longer(cols = -Mixture, names_to = "celltype", values_to = "frac")
cbs_tmp$method <- "CIBERSORTx"

tmp <- data.table(frax)  %>% pivot_longer(cols = -Mixture, names_to = "celltype", values_to = "frac")
tmp$method <- "Ground Truth"
all(tmp$Mixture==cbs_tmp$Mixture)

td <- rbind(tmp, cbs_tmp)
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC")
cor.res.celltypes <- c()
for(i in seq(6)){   
  cor.res.celltypes <- append(cor.res.celltypes, cor.test(unlist(cbs_frax[,celltypes[i]]), unlist(frax[,celltypes[i]]))$estimate)
}
names(cor.res.celltypes) <- celltypes
cor.res.celltypes

gt_frac <- tmp %>%
  filter(method == "Ground Truth") %>%
  mutate(
    celltype = factor(celltype, levels = celltypes)
  )
gt_frac$celltype <- factor(gt_frac$celltype, levels = celltypes)

p_frac <- ggplot(gt_frac, aes(x = celltype, y = frac, fill = celltype)) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    outlier.shape = 21,
    outlier.size = 2,
    outlier.color = "black",
    outlier.fill = "black",
    lwd = 0.5
  ) +
  scale_fill_manual(
    values = cell_color_palettes$pbmc,
    limits = celltypes,
    name = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.line = element_line(color = "black", linewidth = 0.5),
    axis.text.x = element_blank(),
    axis.title.x = element_blank(),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 16),
    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),
    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold",
      margin = margin(b = 10)
    ),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  labs(
    title = "Cell Fraction",
    y = "Cell Fraction"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))


alpha0.1 <- subset(alpha0.1, alpha == 0.1)
alpha0.1$celltype <- factor(alpha0.1$celltype, levels = celltypes)
p_enigma <- ggplot(alpha0.1, aes(x = celltype, y = cor.val, fill = celltype)) +
  geom_boxplot(
    width = 0.6,
    alpha = 0.8,
    outlier.shape = 21,
    outlier.size = 2,
    outlier.color = "black",
    outlier.fill = "black",
    lwd = 0.5
  ) +
  scale_fill_manual(
    values = cell_color_palettes$pbmc,
    limits = celltypes,
    name = "Cell Type"
  ) +
  theme_minimal() +
  theme(
    panel.background = element_blank(),
    panel.grid = element_blank(),
    axis.ticks = element_line(color = "black", linewidth = 0.5),
    axis.line = element_line(color = "black", linewidth = 0.5),

    axis.text.x = element_text(
      angle = 45,
      hjust = 1,
      vjust = 1,
      size = 14,
      face = "bold"
    ),
    axis.text.y = element_text(size = 14),
    axis.title.y = element_text(size = 16),

    legend.position = "right",
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 14),

    plot.title = element_text(
      hjust = 0.5,
      size = 18,
      face = "bold",
      margin = margin(b = 10)
    ),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
  ) +
  labs(
    title = "Trace Norm",
    x = NULL,
    y = "Expression Correlation"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))

combined_frac_cor_dir <- file.path(output_dir, "CellFraction_and_ENIGMA_alpha0.1.pdf") 
pdf(combined_frac_cor_dir, width = 6, height = 5)
(p_frac / p_enigma) +
  plot_layout(
    heights = c(1, 1),
    guides = "collect"
  ) +
  theme(legend.position = "right")
dev.off()

#Fig1 dotplot and FigS2
ground_trth_dir <- file.path(raw_dir, "scRNA_seq/scTPM971_direct.RData")
load(ground_trth_dir)
grnd.trth.exp <- combined_data
enigma.cse.test_dir <- paste0(DIR,'/deconvolution/enigma_all_alpha/enigma.cse.trace_norm_alpha_0.1.RData') 
load(enigma.cse.test_dir) 
correlations <- c()
for (ct in celltypes) {
  boolvec <- str_detect(colnames(grnd.trth.exp), ct)
  grnd_trth_ct <- grnd.trth.exp[, boolvec]
  enigma_infered_ct <- enigma.cse.test[, , ct]
  colnames(grnd_trth_ct) <- sub("(_[^_]+)_.*", "\\1", colnames(grnd_trth_ct))
  colnames(grnd_trth_ct) <- str_replace_all(colnames(grnd_trth_ct), "\\.", "_")
  colnames(enigma_infered_ct) <- str_remove(colnames(enigma_infered_ct), "^X")
  ordr <- match(colnames(grnd_trth_ct), colnames(enigma_infered_ct))
  enigma_infered_ct <- enigma_infered_ct[, ordr]
  grnd_trth_ct_log <- log10(grnd_trth_ct + 1)
  enigma_infered_ct_log <- log10(enigma_infered_ct + 1)
  cor_val <- cor(rowMeans(grnd_trth_ct_log), rowMeans(enigma_infered_ct_log))
  correlations <- c(correlations, cor_val)
  plot_data <- data.frame(
    Gene = rownames(grnd_trth_ct),
    Ground_Truth_logMean = rowMeans(grnd_trth_ct_log),
    ENIGMA_Estimate_logMean = rowMeans(enigma_infered_ct_log)
  )
  dotplot_dir <- paste0(output_dir, "/scRNA_infer_dotplot/ENIGMA_GroundTruth_", ct, "_GeneExp_log10p_dotplot.pdf")
  pdf(dotplot_dir, width = 5, height = 5)
  p <- ggplot(plot_data, aes(x = Ground_Truth_logMean, y = ENIGMA_Estimate_logMean)) +
    geom_point(alpha = 0.7, size = 1, color = "#000000") +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50", linewidth = 0.8) +
    geom_smooth(method = "lm", color = "#B30000", se = TRUE, fill = "lightblue", alpha = 0.3) +
    labs(
      title = paste0(ct, " Exp mean of log10(TPM+1)"),
      x = "Ground Truth",
      y = "ENIGMA Estimate",
      subtitle = paste0("R = ", round(cor_val, 3))
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20),
      plot.subtitle = element_text(hjust = 0.5, size = 18),
      axis.title = element_text(size = 18),
      axis.text = element_text(size = 18),
      panel.grid.minor = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.5)
    )
    print(p)
  dev.off()
}
