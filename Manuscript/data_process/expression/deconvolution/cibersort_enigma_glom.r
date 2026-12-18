#Run with R3.6.3
library(ENIGMA)
library(dplyr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
scRNA_dir <- file.path(RAW, "scRNA_seq/")
profile_glom_dir <- file.path(scRNA_dir,'TPM_ENIGMA_ref_withoutNeu_Mast_pDC_ProtCodinng.matrix')
profile_glom <- read.table(profile_glom_dir)
Bulk_glom_dir <- file.path(scRNA_dir,"glom.bulk.EXP.tpm.Name.Unique.ProtCoding.txt")
Bulk <- read.csv(Bulk_glom_dir, sep='\t', row.names=1)
cbs_frax_dir <- file.path(DIR, "ciebersort/CIBERSORTx_Job65_Adjusted_quan.txt")
cbs_frax <- read.table(cbs_frax_dir,header=T)

myenigma <- create_ENIGMA(bulk = as.matrix(Bulk), ref = as.matrix(profile_glom), ref_type = "aggre")
cbs_frax_for_enigma <- cbs_frax %>% select(-(last_col(2):last_col()))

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
myenigma <- ENIGMA_trace_norm(myenigma.bak, alpha = 0.1, do_cpm=F, preprocess = "log")
save(myenigma, file = paste0(DIR, '/deconvolution/cibersort_enigma_glom/myenigma_alpha_0.1.RData'))
enigma.cse.test <- sce2array(myenigma, norm_output = F)
save(enigma.cse.test, file = paste0(DIR, "/deconvolution/cibersort_enigma_glom/count/enigma.cse.trace_alpha_0.1.RData"))
enigma.cse.norm <- sce2array(myenigma, norm_output = T)
save(enigma.cse.norm, file = paste0(DIR, "/deconvolution/cibersort_enigma_glom/norm/enigma.cse.trace_alpha_0.1.RData"))

all(enigma.cse.test>=0) # TRUE
all(enigma.cse.norm>=0) # FALSE
