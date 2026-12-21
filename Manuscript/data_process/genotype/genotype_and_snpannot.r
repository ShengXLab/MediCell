library(data.table)
library(stringr)

ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data")
DIR <- file.path(ROOT, "processed_intermediate/")

#pbmc
vcf_dir <- file.path(RAW, "genotype/pbmc/step5.vcf")
vcf <- fread(vcf_dir,header = TRUE)
dim(vcf) #only use 971 samples
sample971_dir <- file.path(RAW, "scRNA_seq/pbmc_6_CellType_971samples_pseudobulk_TPM.txt")
sample971 <- read.table(sample971_dir,header = T)
sample971 <- gsub("^X", "", colnames(sample971))  
col_list <- c("varID",sample971)
vcf <- vcf[, ..col_list]
dim(vcf)
var_id = vcf$varID
boolvec <- rowSums(vcf[,-1]) == 0
dim(vcf) 
var_id <- vcf$varID
chr <- str_split_i(var_id, "_", 1)
pos <- str_split_i(var_id, "_", 2)
ref <- str_split_i(var_id, "_", 3)
alt <- str_split_i(var_id, "_", 4)
ori <- paste("snp", chr, pos, sep  = "_")
annot <- data.table(chr, pos,var_id, ref, alt, ori, var_id)
colnames(annot) <- c("chromosome","Pos","VariantID","ref_vcf","alt_vcf","snp_id_originalVCF","RSID")
vcf_out_dir <- file.path(DIR,"model_training/pbmc/genotype/step6.vcf")
fwrite(vcf, vcf_out_dir, sep = "\t")
annot_dir <- file.path(DIR,"model_training/pbmc/annot/snp_annotation.txt")
fwrite(annot, annot_dir, sep = "\t")

## glom
geno_dir <- file.path(RAW,"genotype/glom/Dosage2.txt")
geno=fread(geno_dir)
rsid <- sapply(strsplit(geno$ID, ":"), function(x) x[1])
ori <- geno$ID
eqtl_snp <- file.path(RAW,"genotype/glom/eqtlSNPsID.txt")
snpinfo=read.table(eqtl_snp)
snpinfo$V2 <- gsub("[:/]", "_", snpinfo$V2)

all(geno$ID == snpinfo$V1)
geno$varID <- snpinfo$V2
setcolorder(geno, c("varID", setdiff(names(geno), "varID")))
geno <-  geno[,-'ID']

var_id = geno$varID
chr <- str_split_i(var_id, "_", 1)
pos <- str_split_i(var_id, "_", 2)
ref <- str_split_i(var_id, "_", 3)
alt <- str_split_i(var_id, "_", 4)
annot <- data.table(chr,pos,var_id,ref,alt,var_id,var_id,1)
colnames(annot) <- c("chromosome","Pos","VariantID","ref_vcf","alt_vcf","snp_id_originalVCF", "RSID","Num_alt_per_site")

genotype_dir <- file.path(DIR,"model_training/glom/genotype/dosage.txt")
annot_dir <- file.path(DIR,"model_training/glom/annot/snp_annotation.txt")
fwrite(geno, genotype_dir, sep = "\t")
fwrite(annot, annot_dir, sep = "\t")

#tub
geno_dir <- file.path(RAW,"genotype/tub/Dosage2.txt")
geno=fread(geno_dir)
rsid <- sapply(strsplit(geno$ID, ":"), function(x) x[1])
ori <- geno$ID
eqtl_snp <- file.path(RAW,"genotype/tub/eqtlSNPsID.txt")
snpinfo=read.table(eqtl_snp)
snpinfo$V2 <- gsub("[:/]", "_", snpinfo$V2)

all(geno$ID == snpinfo$V1)
geno$varID <- snpinfo$V2
setcolorder(geno, c("varID", setdiff(names(geno), "varID")))
geno <-  geno[,-'ID']

var_id = geno$varID
chr <- str_split_i(var_id, "_", 1)
pos <- str_split_i(var_id, "_", 2)
ref <- str_split_i(var_id, "_", 3)
alt <- str_split_i(var_id, "_", 4)
annot <- data.table(chr,pos,var_id,ref,alt,var_id,var_id,1)
colnames(annot) <- c("chromosome","Pos","VariantID","ref_vcf","alt_vcf","snp_id_originalVCF", "RSID","Num_alt_per_site")

genotype_dir <- file.path(DIR,"model_training/tub/genotype/dosage.txt")
annot_dir <- file.path(DIR,"model_training/tub/annot/snp_annotation.txt")
fwrite(geno, genotype_dir, sep = "\t")
fwrite(annot, annot_dir, sep = "\t")