#Run with conda environment r3.6.3
library(ENIGMA)
library(dplyr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
profile_pbmc <- file.path(RAW,'scRNA_seq/TPM_ENIGMA_ref_6CT.matrx')
profile_pbmc <- read.table(profile_pbmc)
Bulk_dir <- file.path(RAW,'scRNA_seq/pbmc_6_CellType_971samples_pseudobulk_TPM.txt')
Bulk <- read.csv(Bulk_dir, sep='\t', row.names=1)

gene_names <- Bulk$GeneID
Bulk_numeric <- Bulk[, -1]
Bulk_numeric <- as.data.frame(lapply(Bulk_numeric, as.numeric))
rownames(Bulk_numeric) <- gene_names
Bulk_matrix <- as.matrix(Bulk_numeric)
profile_matrix <- as.matrix(profile_pbmc)
mode(profile_matrix) <- "numeric"

myenigma <- create_ENIGMA(bulk = Bulk_matrix, ref = profile_matrix, ref_type = "aggre")
myenigma <- get_cell_proportion(myenigma)
myenigma <- ENIGMA_trace_norm(myenigma, alpha = 0.1, do_cpm = F, preprocess = "log")
myenigma_dir <- paste0(DIR, "/deconvolution/onestep_enigma/myenigma_alpha0.1.RData")
save(myenigma, file = myenigma_dir)

enigma.cse.test <- sce2array(myenigma, norm_output = F)
all(enigma.cse.test >= 0)
dim(enigma.cse.test)
num_of_cell_types <- dim(enigma.cse.test)[3]
deconvolution/onestep_enigma/
enigma_count_dir <- paste0(DIR, "/deconvolution/onestep_enigma/count/myenigma_alpha0.1.RData")
save(enigma.cse.test, file = enigma_count_dir)
exp_count <- enigma.cse.test

enigma.cse.norm <- sce2array(myenigma, norm_output = T)
all(enigma.cse.norm >= 0)
dim(enigma.cse.norm)
num_of_cell_types <- dim(enigma.cse.norm)[3]
enigma_norm_dir <- paste0(DIR, "/deconvolution/onestep_enigma/norm/enigma.cse.trace_alpha_0.1.RData")
save(enigma.cse.norm, file = enigma_norm_dir)



