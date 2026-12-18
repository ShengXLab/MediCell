#Run with conda r4.4.3
library(Seurat)
library(data.table)
library(ggplot2)
library(stringr)
library(grid)
library(Matrix)
library(dplyr)
library(reshape2)
library(RColorBrewer)
library(gridExtra)
library(tidyr)
library(uwot)
library(ggrepel)
library(corrplot)
library(tibble)
library(patchwork)
library(matrixStats)
ROOT <- "."
DIR <- file.path(ROOT, "processed_intermediate/")
RAW <- file.path(ROOT,"raw_data/scRNA_seq")
output_dir <- file.path(ROOT, "figure", "FigureS")
all_alpha_dir <- file.path(DIR, "deconvolution/enigma_all_alpha/")
celltypes <- c("CD4T","CD8T","NK","B","Mono","DC") 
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

scRNA_TPM <- file.path(RAW,"scTPM971_direct.RData")
load(scRNA_TPM)
grnd.trth.exp=combined_data
all_alpha_results <- list()  
for(alpha in seq(0.1, 0.9, by=0.1)) {  
  load(paste0(all_alpha_dir,'enigma.cse.trace_norm_alpha_', alpha, '.RData')) 
  dim(enigma.cse.test)
  head(dimnames(enigma.cse.test)[[2]])
  boolvec = str_detect(dimnames(enigma.cse.test)[[2]], "^X1_")
  tmp <- if_else(boolvec, gsub("^.", "", dimnames(enigma.cse.test)[[2]]), dimnames(enigma.cse.test)[[2]] )
  dimnames(enigma.cse.test)[[2]] <- tmp
  
  celltypes <- c( "B","CD4T","CD8T" ,"Mono", "NK","DC") 
  cor.res.ls <- list()
  for(ct in celltypes){
    boolvec <- str_detect(colnames(grnd.trth.exp), ct)
    grnd_trth <- grnd.trth.exp[,boolvec]
    dim(grnd_trth)
    enigma_infered <- enigma.cse.test[,,ct]
    dim(enigma_infered)
    colnames(grnd_trth) <- sub("(_[^_]+)_.*", "\\1", colnames(grnd_trth))
    colnames(grnd_trth) <- str_replace_all(colnames(grnd_trth), "\\.", "_") 
    colnames(enigma_infered) <- str_remove(colnames(enigma_infered), "^X")
    ordr <- match(colnames(grnd_trth), colnames(enigma_infered))
    enigma_infered <- enigma_infered[,ordr]
    dim(enigma_infered)
    enigma_infered <- data.frame(enigma_infered, check.names = F)
    grnd_trth <- data.frame(grnd_trth, check.names = F)
    cor.res <- mapply(function(a, b){cor.test(a, b)$estimate}, grnd_trth, enigma_infered)
    cor.res <- data.frame(cor.val = cor.res, celltype = ct)
    cor.res.ls <- rbind(cor.res.ls, cor.res)
  }
  cor.res.ls$alpha=alpha
  all_alpha_results[[as.character(alpha)]] <- cor.res.ls  
}  
final_results <- do.call(rbind, all_alpha_results)  

desired_order <- c("CD4T","CD8T","NK","B","Mono","DC")
final_results$celltype <- factor(final_results$celltype, levels = desired_order)
levels(final_results$celltype)
final_results <- final_results %>% arrange(celltype)
final_results$celltype <- as.character(final_results$celltype)
dim(final_results)
cor_allalpha_trace_norm_df_dir <- file.path(output_dir, "cor_allalpha_trace_norm.csv")
write.csv(final_results, cor_allalpha_trace_norm_df_dir, row.names = FALSE)
final_results$celltype <- factor(final_results$celltype, levels = desired_order)
levels(final_results$celltype)

cor_allalpha_trace_norm_plot_dir <- file.path(output_dir, "cor_allalpha_trace_norm.pdf")
pdf(cor_allalpha_trace_norm_plot_dir, width = 15, height = 7)
ggplot(final_results, aes(x = factor(alpha), y = cor.val, fill = celltype)) +  
  geom_boxplot(  
    position = position_dodge(width = 0.8),  
    alpha = 0.7,  
    outlier.shape = 21,  
    outlier.color = "black",  
    outlier.fill = "black",   
    outlier.size = 2          
  ) +  
  scale_fill_manual(values = cell_color_palettes$pbmc)+ 
  theme_minimal() +  
  theme(  
    panel.background = element_blank(),    
    panel.grid.major = element_blank(),    
    panel.grid.minor = element_blank(),    
    axis.ticks = element_line(color = "black"),  
    legend.position = "right",  
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, family = "sans"),  
    axis.text.y = element_text(size = 14, family = "sans"),  
    axis.title.x = element_text(size = 16, family = "sans"),  
    axis.title.y = element_text(size = 16, family = "sans"),  
    legend.text = element_text(size = 14, family = "sans"),  
    legend.title = element_text(size = 16, family = "sans"),  
    plot.title = element_text(hjust = 0.5, vjust = 2,size = 18, family = "sans",face='bold'),  
    panel.border = element_rect(color = "black", fill = NA, size = 0.5)  
  ) +  
  labs(  
    title = "Trace Norm",  
    x = "Alpha",  
    y = "Correlation",  
    fill = "Cell Type",  
    color = "Cell Type"  
  ) +  
  coord_cartesian(clip = 'off')
dev.off()

#L2
all_alpha_results <- list()  
for(alpha in seq(0.1, 0.9, by=0.1)) {  
  load(paste0(all_alpha_dir,'enigma.cse.L2_alpha_', alpha, '.RData')) 
  dim(enigma.cse.norm)
  head(dimnames(enigma.cse.norm)[[2]])
  boolvec = str_detect(dimnames(enigma.cse.norm)[[2]], "^X1_")
  tmp <- if_else(boolvec, gsub("^.", "", dimnames(enigma.cse.norm)[[2]]), dimnames(enigma.cse.norm)[[2]] )
  dimnames(enigma.cse.norm)[[2]] <- tmp
  
  celltypes <- c("B","CD4T","CD8T","Mono","NK","DC") 
  cor.res.ls <- list()
  for(ct in celltypes){
    boolvec <- str_detect(colnames(grnd.trth.exp), ct)
    grnd_trth <- grnd.trth.exp[,boolvec]
    dim(grnd_trth)
    enigma_infered <- enigma.cse.norm[,,ct]
    dim(enigma_infered)
    colnames(grnd_trth) <- sub("(_[^_]+)_.*", "\\1", colnames(grnd_trth))
    colnames(grnd_trth) <- str_replace_all(colnames(grnd_trth), "\\.", "_") 
    colnames(enigma_infered) <- str_remove(colnames(enigma_infered), "^X")
    ordr <- match(colnames(grnd_trth), colnames(enigma_infered))
    enigma_infered <- enigma_infered[,ordr]
    dim(enigma_infered)
    enigma_infered <- data.frame(enigma_infered, check.names = F)
    grnd_trth <- data.frame(grnd_trth, check.names = F)
    cor.res <- mapply(function(a, b){cor.test(a, b)$estimate}, grnd_trth, enigma_infered)
    cor.res <- data.frame(cor.val = cor.res, celltype = ct)
    cor.res.ls <- rbind(cor.res.ls, cor.res)
  }
  cor.res.ls$alpha=alpha
  all_alpha_results[[as.character(alpha)]] <- cor.res.ls
}
final_results <- do.call(rbind, all_alpha_results)  

desired_order <- c("CD4T","CD8T","NK","B","Mono","DC")
final_results$celltype <- factor(final_results$celltype, levels = desired_order)
levels(final_results$celltype)
final_results <- final_results %>% arrange(celltype)
final_results$celltype <- as.character(final_results$celltype)
dim(final_results)

cor_allalpha_L2_df_dir <- file.path(output_dir, "cor_allalpha_L2.csv")
write.csv(final_results, cor_allalpha_L2_df_dir, row.names = FALSE)
final_results$celltype <- factor(final_results$celltype, levels = desired_order)
levels(final_results$celltype)

cor_allalpha_L2_plot_dir <- file.path(output_dir, "cor_allalpha_L2.pdf")
pdf(cor_allalpha_L2_plot_dir, width = 15, height = 7)
ggplot(final_results, aes(x = factor(alpha), y = cor.val, fill = celltype)) +  
  geom_boxplot(  
    position = position_dodge(width = 0.8),  
    alpha = 0.7,  
    outlier.shape = 21,  
    outlier.color = "black",  
    outlier.fill = "black",   
    outlier.size = 2          
  ) +  
  scale_fill_manual(values = cell_color_palettes$pbmc)+ 
  theme_minimal() +  
  theme(  
    panel.background = element_blank(),    
    panel.grid.major = element_blank(),    
    panel.grid.minor = element_blank(),    
    axis.ticks = element_line(color = "black"),  
    legend.position = "right",  
    axis.text.x = element_text(angle = 0, hjust = 0.5, size = 14, family = "sans"),  
    axis.text.y = element_text(size = 14, family = "sans"),  
    axis.title.x = element_text(size = 16, family = "sans"),  
    axis.title.y = element_text(size = 16, family = "sans"),  
    legend.text = element_text(size = 14, family = "sans"),  
    legend.title = element_text(size = 16, family = "sans"),  
    plot.title = element_text(hjust = 0.5, vjust = 2,size = 18, family = "sans",face='bold'),  
    panel.border = element_rect(color = "black", fill = NA, size = 0.5)  
  ) +  
  labs(  
    title = "L2 Max",  
    x = "Alpha",  
    y = "Correlation",  
    fill = "Cell Type",  
    color = "Cell Type"  
  ) +  
  coord_cartesian(clip = 'off')
dev.off()
