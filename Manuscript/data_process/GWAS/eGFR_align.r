##eGFR hg19
library(data.table)
library(stringr)
ROOT <- getwd()
RAW <- file.path(ROOT, "raw_data/")
DIR <- file.path(ROOT, "processed_intermediate/")
eGFR_raw_dir <- file.path(RAW, "raw_data/gwas/eGFR/GCST90691925.tsv.gz")
a=fread(eGFR_raw_dir)
db_pbmc <- file.path(DIR, "model_training/pbmc/annot/snp_annotation.txt")
db_an=fread(db_pbmc)
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
merged <- merge(a, db_an, 
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)

condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')]
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"

sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]
output_eGFR <- paste0(DIR,"/GWAS/eGFR_Karczewski_aligned_with_db_pbmc.txt.gz")
fwrite(sig_a_alle_clean, file = output_eGFR,sep='\t')

#kidney
df_kidney_dir <- file.path(DIR, "model_training/glom/annot/snp_annotation.txt")
db_an=fread(df_kidney_dir)
colnames(a)[colnames(a) == "chromosome"] <- "chrom"
colnames(a)[colnames(a) == "base_pair_location"] <- "pos"
a <- a[a$chrom %in% c(1:22)]
a$chrom=as.numeric(a$chrom)
db_an$Pos=as.numeric(db_an$Pos)
merged <- merge(a, db_an,
                by.x = c("chrom", "pos"),
                by.y = c("chromosome", "Pos"),   
                all = FALSE)

condition <- merged$ref_vcf == merged$effect_allele & merged$alt_vcf == merged$other_allele
str(which(condition))
merged$other_allele[condition]=merged$ref_vcf[condition]
merged$effect_allele[condition]=merged$alt_vcf[condition]
merged$beta[which(condition)]=-merged$beta[which(condition)]
merged$P.value <- 10 ^ (-merged$neg_log_10_p_value)
sig_a_alle=merged[,-c('ref_vcf','alt_vcf','snp_id_originalVCF')] 
colnames(sig_a_alle)[colnames(sig_a_alle) == "standard_error"] <- "se"

sig_a_alle$zscore <- sig_a_alle$beta / sig_a_alle$se
sig_a_alle_clean <- sig_a_alle[!is.na(sig_a_alle$zscore) & sig_a_alle$beta != 0 & sig_a_alle$se != 0, ]

output_eGFR <- paste0(DIR,"/GWAS/eGFR_Karczewski_aligned_with_kidneydb.txt.gz")
fwrite(sig_a_alle_clean, file = output_eGFR, sep='\t')
