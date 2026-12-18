#Run with conda r4.4.3
library(stringr)
library(dplyr)
library(ggrepel)
library(ggplot2)
library(data.table)
library(tidyr)

ROOT <- ".."
DIR <- file.path(ROOT, "processed_intermediate/")
output_dir <- file.path(ROOT, "figure", "Figure4")
index_dir <- paste0(DIR,"index/")
gene_pos_dir <- paste0(index_dir,"gene_pos_grch37.82.csv")
gene_pos_df <- read.csv(gene_pos_dir)
mhc_genes <- gene_pos_df$gene_name[gene_pos_df$chr %in% "6" & as.numeric(gene_pos_df$start) >= 28477797 & as.numeric(gene_pos_df$end) <= 33448354]
gene_pos_df$start <- as.numeric(gene_pos_df$start)
gene_pos_df$end <- as.numeric(gene_pos_df$end)
TWAS_dir <- file.path(DIR, "TWAS_output")

trait_files <- c(file.path(TWAS_dir, "SLE", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "eGFR", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "UA", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "uAlb", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "uCr", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "uK", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "uNa", "tub", "summary", "Bonfsig_allcelltype_result.csv"),
      file.path(TWAS_dir, "SBP", "tub", "summary", "Bonfsig_allcelltype_result.csv")
)
dt_list <- lapply(trait_files, function(f) read.csv(f))
all_twas <- rbindlist(dt_list, use.names = TRUE, fill = TRUE)
all_twas_nomhc <- all_twas[!all_twas$gene_name %in% mhc_genes,]
gene_trait_count <- all_twas_nomhc[, .(n_trait = uniqueN(gwas_id)), by = gene_name]
unique_gene <- gene_trait_count[n_trait == 1, gene_name]
twas_all_specific <- all_twas_nomhc[gene_name %in% unique_gene]

GWAS_dir <- paste0(DIR,"metal/")
GWAS_SLE_dir <- paste0(GWAS_dir,"SLE_kidney_metal_filt.tsv")
gwas_SLE <- fread(GWAS_SLE_dir)
gwas_SLE$Allele1 <- toupper(gwas_SLE$Allele1)
gwas_SLE$Allele2 <- toupper(gwas_SLE$Allele2)
gwas_SLE[, chr := as.integer(gsub("^(\\d+)_.*", "\\1", MarkerName))]
gwas_SLE[, pos := as.integer(gsub("^\\d+_(\\d+)_.*", "\\1", MarkerName))]
gwas_SLE$logP <- -log10(gwas_SLE$`P-value`)
prep_manhattan_coord <- function(dat){
  dat %>%
    arrange(chr, pos) %>%
    group_by(chr) %>%
    mutate(
      chr_min = min(pos),
      chr_max = max(pos),
      chr_span = chr_max - chr_min
    ) %>%
    ungroup() %>%
    group_by(chr) %>%
    mutate(rel_pos = (pos - chr_min) / (chr_span + 1)) %>%
    ungroup() %>%
    mutate(
      max_allowed_width = 1e5,
      actual_width = ifelse(chr_span > max_allowed_width, max_allowed_width, chr_span),
      compressed_rel_pos = ifelse(chr_span > max_allowed_width, rel_pos * (max_allowed_width / chr_span), rel_pos),
      chr_start = cumsum(lag(actual_width, default = 0) + 1e5),
      cumulative_pos = chr_start + compressed_rel_pos * actual_width
    )
}
gwas_coord <- prep_manhattan_coord(gwas_SLE)
gwas_coord$group <- "background"
axis_df <- gwas_coord %>%
  group_by(chr) %>%
  summarise(center = mean(cumulative_pos, na.rm = TRUE), .groups = "drop")

plot_color <- c("background" = "gray70", 
                "SLE" = "#d62728",
                "eGFR" = "#f67d25",
                "UA" = "#9983bd",
                "uAlb" = "#5b2d7c",
                "uNa" = "#27ae60",
                "uK" = "#89c760",
                "uCr" = "#bf6cac",
                "SBP" = "#65abec")

priority_list <- c("SLE", "eGFR", "UA", "uAlb", "uCr", "uK", "uNa", "SBP")
cell_type_list <- c("PT","LOH","DCT","CDICA","CDICB","MNP","Plasmacytoid_DC","NK","NKT","CD8T","Bcell","Th_cell")
#GReX weights  is access-restricted; raw data cannot be shared publicly
for(ct in cell_type_list){
  weight_dir <- paste0(DIR, "model_training/tub/weights/")
  file_pattern <- paste0(weight_dir, "Model_training_", ct, "_chr*_weights.txt")
  file_list <- Sys.glob(file_pattern)
  chr_num <- as.integer(gsub(".*chr(\\d+).*", "\\1", file_list))
  file_list <- file_list[order(chr_num)]
  dt_list <- lapply(file_list, function(f) fread(f, sep = "\t", header = TRUE))
  cell_weights <- rbindlist(dt_list)
  setnames(cell_weights, "gene_name", "gene_id")
  twas_ct <- twas_all_specific[twas_all_specific$cell_type %in% ct,]
  twas_snp_link <- merge(
    x = twas_ct,
    y = cell_weights,
    by.x = "gene_id",
    by.y = "gene_id",
    all = FALSE
  )
  twas_snp_link[, position := as.numeric(str_extract(varID, "_(\\d+)_", group = 1))]
  twas_snp_link$snpID <- twas_snp_link$varID
  setnames(twas_snp_link, "gwas_id", "group")
  twas_sub <- select(twas_snp_link, snpID, position, group, gene_name)
  gwas_sub <- select(gwas_coord, snpID = MarkerName, position=pos, cumulative_pos, logP)
  twas_snp_gwas <- inner_join(twas_sub, gwas_sub, by = c("snpID", "position"))
  gene_label <- twas_snp_gwas %>%
    group_by(gene_name, group) %>%
    summarise(
      label_x = mean(cumulative_pos),
      max_y = max(logP) + 0.25,
      label_color = unique(group),
      .groups = "drop"
    )
  gene_trait_count <- gene_label %>% count(gene_name, name = "trait_num")
  keep_single_trait_gene <- gene_trait_count %>% filter(trait_num == 1) %>% pull(gene_name)
  gene_label_single <- gene_label %>% filter(gene_name %in% keep_single_trait_gene)
  twas_snp_gwas_single <- twas_snp_gwas %>% filter(gene_name %in% keep_single_trait_gene)
  glom_manhattan_dir <- paste0(output_dir,"/manhattan/tub/")
  pdf_name <- paste0(glom_manhattan_dir, ct, "_alltrait_manhattan_tub_SLEbg.pdf")
  pdf(pdf_name, width = 40, height = 25)
  p <- ggplot() +
    geom_point(
      data = gwas_coord,
      aes(x = cumulative_pos, y = logP),
      color = "gray70", size = 0.2
    ) +
    geom_point(
      data = twas_snp_gwas_single,
      aes(x = cumulative_pos, y = logP, color = group),
      size = 0.7
    ) +
    geom_text_repel(
      data = gene_label_single,
      aes(x = label_x, y = max_y, label = gene_name, color = label_color),
      size = 2.6,
      point.padding = 0.15,
      max.overlaps = 25, 
      min.segment.length = 0,
      segment.size = 0.2
    ) +
    scale_x_continuous(
      name = "Chromosome",
      breaks = axis_df$center, 
      labels = axis_df$chr,
      expand = expansion(mult = 0.01)
    ) +
    scale_y_continuous(
      name = expression(-log[10](italic(p))),
      expand = expansion(mult = c(0.02, 0.05))
    ) +
    scale_color_manual(values = plot_color, limits = names(plot_color)) +
    labs(title = paste0("Cell type: ", ct)) +
    theme_minimal() +
    theme(
      legend.position = "bottom",
      axis.line.y = element_line(color = "black", linewidth = 0.5),
      axis.ticks.y = element_line(color = "black", linewidth = 0.5),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      plot.background = element_rect(fill = "white", color = NA)
    )
  print(p)
  dev.off()
}
