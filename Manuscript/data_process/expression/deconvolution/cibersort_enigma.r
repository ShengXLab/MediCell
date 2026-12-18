#Run with conda R3.6.3
library(ENIGMA)
library(dplyr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
profile_pbmc <- file.path(RAW,'scRNA_seq/TPM_ENIGMA_ref_6CT.matrx')
profile_pbmc <- read.table(profile_pbmc)
Bulk_dir <- file.path(RAW,'pbmc_6_CellType_971samples_pseudobulk_TPM.txt')
Bulk <- read.csv(Bulk_dir, sep='\t', row.names=1)
#cbs_frax from cibersort
cbs_frax_dir <- file.path(DIR, "cibersort/")
cbs_frax <- read.table(cbs_frax_dir, header=T)

myenigma <- create_ENIGMA(bulk = as.matrix(Bulk), ref = as.matrix(profile_pbmc), ref_type = "aggre")
cbs_frax_for_enigma <- cbs_frax %>% select(-(last_col(2):last_col()))
cbs_frax_for_enigma$B_cell_merged <- cbs_frax_for_enigma[["Plasma"]] + cbs_frax_for_enigma[["B"]]
cbs_frax_for_enigma <- cbs_frax_for_enigma[, !colnames(cbs_frax_for_enigma) %in% c("Plasma", "B")]
colnames(cbs_frax_for_enigma)[colnames(cbs_frax_for_enigma) == 'B_cell_merged'] <- 'B'
ordr <- match(colnames(myenigma@bulk), cbs_frax_for_enigma$Mixture)
cbs_frax_for_enigma <- cbs_frax_for_enigma[ordr,]
all(colnames(myenigma@bulk)==cbs_frax_for_enigma$Mixture)

rownames(cbs_frax_for_enigma) <- cbs_frax_for_enigma$Mixture
cbs_frax_for_enigma <- cbs_frax_for_enigma[,-1]
ordr <- match(colnames(myenigma@ref), colnames(cbs_frax_for_enigma))
cbs_frax_for_enigma <- cbs_frax_for_enigma %>% select(ordr)

cbs_frax_for_enigma <- as.matrix(cbs_frax_for_enigma)
myenigma@result_cell_proportion <- cbs_frax_for_enigma
myenigma.bak <- myenigma

for(ii in seq(1,9)/10){
myenigma <- ENIGMA_trace_norm(myenigma.bak, alpha = ii,do_cpm=F, preprocess = "log")
save(myenigma,file = paste0(DIR, "/deconvolution/enigma_all_alpha/myenigma_alpha',ii,'.RData"))

enigma.cse.test <- sce2array(myenigma,norm_output = F )
all(enigma.cse.test >=0)
dim(enigma.cse.test)
num_of_cell_types <- dim(enigma.cse.test)[3]
save(enigma.cse.test, file = paste0(DIR, "/deconvolution/enigma_all_alpha/enigma.cse.trace_norm_alpha_", ii, ".RData"))

enigma.cse.norm <- sce2array(myenigma,norm_output = T )
all(enigma.cse.norm >= 0)
dim(enigma.cse.norm)
num_of_cell_types <- dim(enigma.cse.norm)[3]
save(enigma.cse.norm, file = paste0(DIR, "/deconvolution/enigma_all_alpha/enigma.cse.L2_alpha_", ii, ".RData")) 
}

all(enigma.cse.test>=0) # TRUE
all(enigma.cse.norm>=0) # FALSE
