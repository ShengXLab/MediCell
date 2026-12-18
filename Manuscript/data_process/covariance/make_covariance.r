library(stringr)
library(parallel)
library(peer)
library(dplyr)
library(data.table)

ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
#pbmc
CELLTYPES <- c("B","CD4T","CD8T","NK","Mono","DC")
for(ct in CELLTYPES) {
res_ct_dir <- paste0(DIR,"/covariance/pbmc/", ctname, "_PCs_and_age_gender_peer_res.RData")
load(res_ct_dir)
peer_fctr <- res$factors
peer_fctr <- peer_fctr[,-9]
peer_fctr_rmcol <- t(peer_fctr)
tmp_dir <- paste0(DIR, "/deconvolution/cibersort_enigma_pbmc/", ct, "_transformed_expression.txt")
tmp <- read.table(tmp_dir)
rownames(tmp) <- gsub("^X", "", rownames(tmp))  
samples_ordr <- rownames(tmp)
rm(tmp,res)
gc()
colnames(peer_fctr_rmcol) <- samples_ordr
rownames(peer_fctr_rmcol) <- c("sex","pc1","pc2","pc3","pc4","pc5","pc6","age",paste0("peer", 1:2))
peer_2 <- as.data.frame(peer_fctr_rmcol)
path_cov_dir <- paste0(DIR, "covariance/pbmc/", ct, "_PCs_and_age_gender_peer_res_factors_covariates.txt")
write.table(peer_2, path_cov_dir, sep="\t", row.names=T) 
}

#glom
CELLTYPES <- c("Bcell","Endo","MC","MNP","NK","NKT","Podo","Th_cell","CD8T")
for(ct in CELLTYPES) {
res_ct_dir <- paste0(DIR,"/covariance/glom/", ctname, "_peer_res.RData")
load(res_ct_dir)
peer_fctr <- res$factors
peer_fctr <- peer_fctr[,-18]
peer_fctr_rmcol <- t(peer_fctr)
tmp_dir <- paste0(DIR, "/deconvolution/cibersort_enigma_glom/", ct, "_transformed_expression.txt")
tmp <- read.table(tmp_dir)
rownames(tmp) <- gsub("^X", "", rownames(tmp))  
samples_ordr <- rownames(tmp)
rm(tmp,res)
gc()
colnames(peer_fctr_rmcol) <- samples_ordr
rownames(peer_fctr_rmcol) <- c("Age","RIN","PC1","PC2","PC3","PC4","PC5","Sclerosis","Pairend1","Gender1","Batch2","Batch3","Batch4","Batch5","Batch6","Batch8","Batch11",paste0("peer", 1:60))
peer_15 <- peer_fctr_rmcol[1:32,]
peer_15 <- as.data.frame(peer_15)
path_cov_dir <- paste0(DIR, "covariance/glom/", ct, "_peer15.txt")
write.table(peer_15, paste0(path, ct,"_peer15.txt"), sep="\t", row.names=T) 
}
#tub
CELLTYPES <- c("Bcell","CD8T","CDICA","CDICB","DCT","LOH","MNP","NK","NKT","PT","Th_cell","Plasmacytoid_DC")
for(ct in CELLTYPES) {
res_ct_dir <- paste0(DIR,"/covariance/tub/", ctname, "_peer_res.RData")
load(res_ct_dir)
peer_fctr <- res$factors
peer_fctr <- peer_fctr[,-22]
peer_fctr_rmcol <- t(peer_fctr)
tmp_dir <- paste0(DIR, "/deconvolution/cibersort_enigma_tub/", ct, "_transformed_expression.txt")
tmp <- read.table(tmp_dir)
rownames(tmp) <- gsub("^X", "", rownames(tmp))  
samples_ordr <- rownames(tmp)
rm(tmp,res)
gc()
colnames(peer_fctr_rmcol) <- samples_ordr
rownames(peer_fctr_rmcol) <- c("Age","RIN","PC1","PC2","PC3","PC4","PC5","Fibrosis","Pairend1","Gender1","Batch2","Batch3","Batch4","Batch5","Batch6","Batch7","Batch8","Batch9","Batch10","Batch11","Batch12",paste0("peer", 1:60))
peer_15 <- peer_fctr_rmcol[1:32,]
peer_15 <- as.data.frame(peer_15)
path_cov_dir <- paste0(DIR, "covariance/tub/", ct, "_peer15.txt")
write.table(peer_15, path_cov_dir, sep="\t", row.names=T) 
}
