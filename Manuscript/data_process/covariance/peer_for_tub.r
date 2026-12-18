# conda activate r3.6.3
library(stringr)
library(parallel)
library(peer)
library(dplyr)
library(data.table)
args <- commandArgs(trailingOnly = TRUE)
CELLTYPE <- args[1]

ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
scRNA_dir <- file.path(RAW, "scRNA_seq/")
individual_covs_dir <- file.path(RAW,"individual/tub/QTLData.RData")
load(individual_covs_dir)

covs <- AAtubPhe2[,c("Pairend","Batch","Age","Gender","Site","RIN","PC1","PC2","PC3","PC4","PC5","Fibrosis")]
del <- c("Pairend","Gender","Site","Batch")
covleft <- covs[,!(colnames(covs)%in% del)]
add2 <- model.matrix(~Pairend+Gender+Batch,data=covs)[,-1]
yes <- summary(AAtubPhe2$Batch) < 5
bat <- c(1:25)
delbatch <- paste0("Batch",bat[yes])
add <- add2[,!(colnames(add2) %in% c(delbatch))]
allcov <- cbind(covleft,add)
finalcov <- as.matrix(allcov)

sample_dir <- file.path(DIR, "deconvolution/cibersort_enigma_tub/Bcell_transformed_expression.txt")
sample <- fread(sample_dir)
all(colnames(finalcov)==sample$v1)
dim(finalcov)
ctname <- CELLTYPE
thiscovs <- finalcov 

expr.INT_dir <- paste0(DIR, "/deconvolution/cibersort_enigma_tub/", ctname, "_gene_exp.csv")
expr.INT = read.csv(expr.INT_dir, header=T)
expr.INT <- as.matrix(expr.INT)
model = PEER()
PEER_setPhenoMean(model,expr.INT)
PEER_setNk(model,60) 
PEER_setCovariates(model, thiscovs)
PEER_setAdd_mean(model,TRUE)
PEER_update(model)
factors = PEER_getX(model)
weights = PEER_getW(model)
precision = PEER_getAlpha(model)
residuals = PEER_getResiduals(model)

res <- list(factors, weights, precision, residuals)
names(res) <- c("factors", "weights", "precision", "residuals")
resfilename = paste0(DIR,"/covariance/tub/",ctname,"_peer_res.RData")
save(res, file = resfilename)
