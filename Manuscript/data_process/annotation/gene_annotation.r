#gene_annotation
#pbmc_gene_annot
library(data.table)
library(tidyr)
library(dplyr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
gene_ref_dir <- file.path(DIR, "index/gene_pos_grch37.82.csv")

#Run with R4.4.3
gene_annot_dir <- file.path(DIR,"model_training/pbmc/annot/gene_annot.parsed.txt")
gene_annot <- read.table(gene_annot_dir, header = T)
gene_annot$gene_type <- gsub("\";$", "", gene_annot$gene_type)  
str(gene_annot$gene_type)
colnames(gene_annot)[6]='gene_type'
rows_plus <- gene_annot$strand == "+"
gene_annot[rows_plus, c("start", "end")] <- gene_annot[rows_plus, "start"]
gene_annot[!rows_plus, c("start", "end")] <- gene_annot[!rows_plus, "end"]
gene_annot$gene_name <- NULL
colnames(gene_annot)[2] <- "gene_name"
gene_annot <- gene_annot[,-7]
gene_annot_out_dir <- file.path(DIR,"model_training/pbmc/annot/gene_annot.parsed.txt")
write.table(gene_annot,gene_annot_out_dir,sep='\t',row.names=F)

#kidney
gene_annot_dir <- file.path(DIR,"model_training/glom/annot/gene_annot.parsed.txt")
gene_annot <- read.table(gene_annot_dir,header = T)
rows_plus <- gene_annot$strand == "+"
gene_annot[rows_plus, c("start", "end")] <- gene_annot[rows_plus, "start"]
gene_annot[!rows_plus, c("start", "end")] <- gene_annot[!rows_plus, "end"]

gene_annot$gene_id_clean <- sub("\\..*", "", gene_annot$gene_id)
gene_annot$gene_name <- gene_annot$gene_id_clean
gene_annot$gene_id <- gene_annot$gene_id_clean
gene_annot$gene_id_clean <- NULL
gene_annot_out_dir <- file.path(DIR,"model_training/glom/annot/gene_annot.parsed.txt")
write.table(gene_annot,gene_annot_out_dir,sep='\t',row.names=F)
