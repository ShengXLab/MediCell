library(stringr)
library(dplyr)
library(parallel)
library(RhpcBLASctl)
blas_set_num_threads(4)
omp_set_num_threads(4)
Sys.setenv(OMP_NUM_THREADS = 4)
Sys.setenv(MKL_NUM_THREADS = 4)
Sys.setenv(OPENBLAS_NUM_THREADS = 4)
"%&%" <- function(a,b) paste(a,b, sep='')

ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
celltype_list <- c("BimmNaive", "Bmem", "CD4all", "CD4effCM", "CD4TGFbStim", "CD8all", "CD8eff", "CD8unknown", "DC", "MonoC", "MonoNC", "NKact", "NKmat", "Plasma")

setwd(paste0(DIR, "model_training/pbmc_pseudobulk/"))
for (CELLTYPE in celltype_list) {
  for (CHROM in 1:22) {
    snp_annot_dir <- file.path(DIR, "model_training/pbmc/annot/split_chr/snp_annot.chr" %&% CHROM %&% ".txt")
    gene_annot_dir <- file.path(DIR, "model_training/pbmc/annot/gene_annot.parsed.txt")
    genotype_dir <- file.path(DIR, "model_training/pbmc/genotype/split_chr/genotype.chr" %&% CHROM %&% ".txt")
    covariates_dir <- file.path(DIR, "pseudobulk_TWAS/covariance/transposed_" %&% CELLTYPE %&% "_cov_2.tsv")
    expression_dir <- file.path(DIR, "pseudobulk_TWAS/expression/" %&% CELLTYPE %&% "_pseudobulk_TPM_971.txt")
    prmtr <- data.frame(
      chrom = CHROM, snp_annot_file = snp_annot_file, gene_annot_file = gene_annot_file,
      genotype_file = genotype_file, covariates_file = covariates_file, expression_file = expression_file
    )
    prmtr$prefix <- sub("transposed_(.*)_cov_\\d+\\.tsv", "\\1", basename(prmtr$covariates_file))
    prmtr$prefix <- paste0("Model_training_", prmtr$prefix)

    mapply(main, prmtr$snp_annot_file, prmtr$gene_annot_file, prmtr$genotype_file, prmtr$expression_file,
        as.character(prmtr$covariates_file), as.numeric(prmtr$chrom), prmtr$prefix, MoreArgs = list(null_testing = FALSE)
    )
  }
}