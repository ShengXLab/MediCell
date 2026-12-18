#Run with conda r4.4.3
library(stringr)
library(dplyr)
library(ggrepel)
library(ggplot2)
ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure1")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]
gene_pos_df$start <- as.numeric(gene_pos_df$start)
gene_pos_df$end <- as.numeric(gene_pos_df$end)

TWAS_dir <- file.path(DIR, "TWAS_output")
base_paths <- paste0(TWAS_dir,"/SLE/pbmc/")
celltypes <- c("CD4T", "CD8T", "NK", "B", "Mono", "DC")
out_dir <- paste0(output_dir,"/manhattan/")

for (ct in celltypes) {
    file_pattern <- paste0(ct, "\\.csv$")
    files <- list.files(base_paths, pattern = file_pattern, full.names = TRUE)
    if (length(files) == 0) next
    for (f in files) {
      message("Processing: ", f)
      df <- tryCatch(read.csv(f), error = function(e) { message("read failed: ", f); return(NULL) })
      if (is.null(df)) next
      df$bonfp <- p.adjust(df$pvalue, method = "bonferroni")
      df <- merge(df, gene_pos_df, by.x = "gene", by.y = "gene_id")
      plot_df <- df %>%
        filter(chr %in% c(1:22)) %>%
        mutate(position = as.numeric(start)) %>%
        mutate(chr = factor(chr, levels = c(1:22))) %>%
        arrange(chr, position) %>%
        group_by(chr) %>%
        mutate(chr_min = min(position), chr_max = max(position), chr_span = chr_max - chr_min ) %>%
        ungroup() %>%
        group_by(chr) %>%
        mutate(rel_pos = (position - chr_min) / (chr_span + 1)) %>%
        ungroup() %>%
        mutate(max_allowed_width = 1e5,
               actual_width = ifelse(chr_span > max_allowed_width, max_allowed_width, chr_span),
               compressed_rel_pos = ifelse(chr_span > max_allowed_width, rel_pos * (max_allowed_width / chr_span), rel_pos),
               chr_start = cumsum(lag(actual_width, default = 0) + 1e5),
               cumulative_pos = chr_start + compressed_rel_pos * actual_width)
      axis_df <- plot_df %>%
        group_by(chr) %>%
        summarise(center = mean(cumulative_pos, na.rm = TRUE), span = max(position) - min(position), compressed_span = max(cumulative_pos) - min(cumulative_pos))
      bonfp_threshold <- max(plot_df$pvalue[plot_df$bonfp < 0.05], na.rm = TRUE)
      genes_to_label <- plot_df %>%
        filter(bonfp < 0.05) %>%
        filter(!gene_name.y %in% mhc_genes) %>%
        pull(gene_name.y)
      label_data <- plot_df %>%
        filter(gene_name.y %in% genes_to_label)
      SLE_manhattan_dir <- paste0(out_dir, "/SLE_", ct, "_manhattan.pdf")
      pdf(SLE_manhattan_dir, width = 20, height = 10)
      p <- ggplot(plot_df, aes(x = cumulative_pos, y = -log10(pvalue))) +
        geom_point(aes(color = chr), size = 4, shape = 16) +
        labs(title = paste("TWAS Manhattan Plot in PBMC", ct)) +
        scale_x_continuous(name = "Chromosome", breaks = axis_df$center, labels = axis_df$chr, expand = expansion(mult = 0.01)) +
        geom_text_repel(data = label_data, aes(label = gene_name.y), size = 3, point.padding = 0.3) +
        scale_y_continuous(name = expression(-log[10](italic(p))), expand = expansion(mult = c(0.02, 0.05))) + 
        scale_color_manual(values = rep(c("#894297", "#FFC107"), length.out = length(unique(plot_df$chr)))) +
        theme_minimal() +
        theme(legend.position = "none",
              axis.line.y = element_line(color = "black", linewidth = 0.5),
              axis.ticks.y = element_line(color = "black", linewidth = 0.5),
              panel.grid.major = element_blank(),
              panel.grid.minor = element_blank(),
              plot.background = element_rect(fill = "white", color = NA))
        print(p)
      dev.off()
    }
  }
