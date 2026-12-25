#cov from Onek1k project
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
cov_dir <- file.path(DIR,"/node1/liuxy/check_script_061015/code_and_data/processed_intermediate/pseudobulk_TWAS/covariane/")
exp_dir <- file.path(DIR,"/node1/liuxy/check_script_061015/code_and_data/processed_intermediate/pseudobulk_TWAS/expression/")
cell_types <- c("CD4all","CD4effCM","CD4TGFbStim","CD8eff","CD8all","CD8unknown", "NKmat","NKact","Plasma","Bmem","BimmNaive","MonoC","MonoNC","DC")
rmsample <- c('395_396', '222_223', '888_889', '564_565', '981_982', '358_359', '962_963', '353_354', '653_654', '610_611')
for(ct in cell_types) {
  cat(ct, "\n")
  exp <- read.table(
    paste0(exp_dir, ct, "_pseudobulk_TPM_971.txt"), sep = "\t", check.names = T,header = T)
  exp_samples <- as.character(rownames(exp))
  cov <- read.table(
    paste0(cov_dir, "transposed_", ct, "_cov.tsv"),
    header = T, sep = "\t", check.names = T,row.names = 1)
  cov <- cov[, !colnames(cov) %in% rmsample]
  cov <- cov[, match(exp_samples, colnames(cov))]
  outfile <- paste0(cov_dir, "transposed_", ct, "_cov_971.tsv")
  write.table(cov, outfile, sep = "\t", quote = F, row.names = T)
}