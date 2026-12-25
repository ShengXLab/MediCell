library(data.table)
library(stringr)
#metal QC after metal
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
metal_full_dir <- file.path(DIR, "model_training/pbmc_scpredixcan/GWAS/SLE_metal_096_917_1831.tbl")
metal_filt_dir <- file.path(DIR, "model_training/pbmc_scpredixcan/GWAS/SLE_metal_filt_scpredixcan.tsv")
a <- fread(metal_full_dir)
a$MarkerName
a <- a[! (grepl("\\+", Direction) & grepl("\\-", Direction))]
a <- a[!(a$HetISq > 50 & a$HetPVal < 0.05), ]
fwrite(a, file = metal_filt_dir, sep='\t')
