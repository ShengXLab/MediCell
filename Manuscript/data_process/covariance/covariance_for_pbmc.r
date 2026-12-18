#conda activate r3.6.3
library(stringr)
library(parallel)
library(peer)
library(dplyr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
scRNA_dir <- file.path(RAW, "scRNA_seq/")
individual_covs_dir <- file.path(RAW,"individual/OneK1K_sex_age_10PCs.txt")
covs <- read.table(individual_covs_dir,header = T) #only need 971 
Bulk_dir <- file.path(scRNA_seq,'pbmc_6_CellType_971samples_pseudobulk_TPM.txt')
sample971 <- read.table(Bulk_dir,header = T)
cbs_frax_dir <- file.path(DIR, "ciebersort/CIBERSORTx_Job129_Adjusted_pbmc_54genes.txt")
cbs_frax <- read.table(cbs_frax_dir,header=T)
cbs_frax <- cbs_frax %>% select(-(last_col(2):last_col()))
cbs_frax$B_cell_merged <- cbs_frax[["Plasma"]] + cbs_frax[["B"]]
cbs_frax <- cbs_frax[, !colnames(cbs_frax) %in% c("Plasma", "B")]
colnames(cbs_frax)[colnames(cbs_frax) == 'B_cell_merged'] <- 'B'
rownames(cbs_frax) <- cbs_frax$Mixture
cbs_frax <- cbs_frax[,-1]
cell_fractions <- cbs_frax[, c("Mono", "NK", "CD8T", "CD4T", "B")]
cell_fractions_t <- t(cell_fractions)
rownames(cell_fractions_t) <- c("Mono", "NK", "CD8T", "CD4T", "B")

covs <- covs[,c("id",colnames(sample971[,2:ncol(sample971)]))] 
dim(covs)  # age sex and 6 genotype princepal components
rownames(covs) <- covs$id

covs <- as.matrix(t(covs[,-1]))
covs_colnames <- colnames(covs)
common_samples <- intersect(colnames(covs), colnames(cell_fractions_t))
cell_fractions_t_aligned <- cell_fractions_t[, common_samples, drop = FALSE]
covs_aligned <- covs[, common_samples, drop = FALSE]
covs_new <- rbind(covs_aligned, cell_fractions_t_aligned)

####for each cell type
celltypes <- c("B","CD4T","CD8T","NK","Mono","DC")
peer_fctr_clcl <- function(i){
  ctname <- prmtr[i,1]
  thiscovs <- covs 
  expr.INT_dir <- paste0(DIR, "/deconvolution/cibersort_enigma_pbmc/", ctname, "_gene_exp.csv")
  expr.INT = read.csv(expr.INT_dir, header=T)
  dim(expr.INT) 
  expr.INT <- as.matrix(expr.INT)
  # The data matrix is assumed to have N rows and G columns, where N is the number of samples, and G is the number of genes.Now we can create the model object,
  model = PEER()
  # set the observed data,
  # PEER_setPhenoMean(model,as.matrix(expr)) (NULL response means no error here)
  PEER_setPhenoMean(model,expr.INT)
  dim(PEER_getPhenoMean(model))
  PEER_setNk(model,2) 
  PEER_getNk(model)
  PEER_setCovariates(model, thiscovs)
  PEER_setAdd_mean(model,TRUE)
  PEER_update(model)
  factors = PEER_getX(model)
  dim(factors)
  weights = PEER_getW(model)
  dim(weights)
  precision = PEER_getAlpha(model)
  dim(precision)
  residuals = PEER_getResiduals(model)
  dim(residuals)
  res <- list(factors, weights, precision, residuals)
  names(res) <- c("factors", "weights", "precision", "residuals")
  resfilename = paste0(DIR,"/covariance/pbmc/",ctname, "_PCs_and_age_gender_peer_res.RData")
  save(res, file = resfilename)
  print(resfilename)
}
prmtr <- expand.grid(celltypes) 
mclapply(seq(nrow(prmtr)), peer_fctr_clcl, mc.cores = 6)
