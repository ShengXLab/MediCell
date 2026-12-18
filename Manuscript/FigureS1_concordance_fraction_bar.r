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

cell_color_palettes <- list(
  pbmc = c(
    "DC" = "#fee301",
    "Mono" = "#f67d25",
    "NK" = "#89c760",
    "CD4T" = "#5b2d7c",
    "CD8T" = "#9983bd",
    "B" = "#bf6cac"
  ))

ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "FigureS")

scRNA_dir <- file.path(ROOT, "raw_data/scRNA_seq/pbmc_6_CellType_971samples.rds")
for.pseudo.bulk.pbmc = readRDS(scRNA_dir)
cbs_frac_dir <- file.path(DIR, "cibersort/CIBERSORTx_Job129_Adjusted_pbmc_54genes.txt")
cbs_frax <- fread(cbs_frac_dir)

cbs_frax[["B"]] <- cbs_frax[["Plasma"]] + cbs_frax[["B"]]
cbs_frax <- as.data.frame(cbs_frax)

frax = data.frame(s = for.pseudo.bulk.pbmc$individual, ct = for.pseudo.bulk.pbmc$cell_label)
frax = count(frax, s, ct)
frax = pivot_wider(frax, names_from = ct, values_from = n, values_fill = list(n = 0))
frax$s <- paste0("X", frax$s)  
identical(frax$s, cbs_frax$Mixture)  #T
rs <- rowSums(frax[,-1])
tmp <- lapply(frax[,-1], function(ct){ct/rs})
frax <- data.frame(frax[,1], tmp)
rowSums(frax[,-1])
colnames(frax)[1] <- "Mixture"

cbs_tmp <- cbs_frax %>% 
  select(Mixture, CD4T, CD8T, NK, B, Mono, DC) %>% 
  pivot_longer(cols = -Mixture, names_to = "celltype", values_to = "frac")
cbs_tmp$method <- "CIBERSORTx"

tmp <- data.table(frax)  %>% pivot_longer(cols = -Mixture, names_to = "celltype", values_to = "frac")
tmp$method <- "Ground Truth"
all(tmp$Mixture==cbs_tmp$Mixture)
td <- rbind(tmp, cbs_tmp)

celltypes <- c("CD4T", "CD8T", "NK", "B", "Mono", "DC")
cor.res.celltypes <- c()
for(i in seq(6)){   
  cor.res.celltypes <- append(cor.res.celltypes, cor.test(  unlist(cbs_frax[,celltypes[i]])  , unlist(frax[,celltypes[i]])  )$estimate)
}
names(cor.res.celltypes) <- celltypes
cor.res.celltypes
df <- data.frame(
  CellType = factor(names(cor.res.celltypes), levels = rev(celltypes)),
  Pearson_r = as.numeric(cor.res.celltypes)
)
cor_bar_plot_dir <- file.path(output_dir, "FigureS1_correlation_withGroundTruth.pdf")
pdf(cor_bar_plot_dir, width = 10, height = 8)
p <- ggplot(df, aes(x = Pearson_r, y = CellType, fill = CellType)) +
  geom_col(width = 0.6, color = "black") +
  geom_text(aes(label = sprintf("%.2f", Pearson_r)), 
            hjust = -0.2,
            size = 16,
            color = "black") +
  scale_fill_manual(values = cell_color_palettes$pbmc) +
  labs(
    x = "Pearson r",
    y = NULL,  
    title = "Correlation of cell type fractions\nwith ground truth"
  ) +
  scale_x_continuous(limits = c(0, 1.15),
    expand = c(0, 0), 
    breaks = seq(0, 1, by = 0.2)) +
  theme_minimal(base_size = 18) +
  theme(
    text = element_text(color = "black", size = 32), 
    plot.title = element_text(hjust = 0.5, vjust = 1), 
    axis.title.x = element_text(hjust = 0.5, size = 32, margin = margin(t = 10)),
    axis.text = element_text(color = "black", size = 32),         
    axis.line = element_line(color = "black"),        
    panel.grid.major.y = element_blank(),             
    panel.grid.minor = element_blank(),              
    axis.ticks = element_line(color = "black"),       
    axis.text.y = element_text(hjust = 1, margin = margin(r = 5), size = 32),
    legend.position = "none"
  )
print(p)
dev.off()