#!/bin/bash
#metal
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
MEDICELL_ROOT=$(cd "${ROOT_DIR}/../" && pwd)
METAL_DIR=${MEDICELL_ROOT}/tools/METAL/metal
process_dir="${ROOT_DIR}/processed_intermediate/"
cd "${process_dir}/model_training/pbmc_scpredixcan/GWAS/"
Rscript ${ROOT_DIR}/other_code/GWAS/meta_analysis/align_for_scpredixcan.r

#GCST011096
cat GCST011096_aligned.tsv | awk '
BEGIN {OFS="\t"}
NR == 1 {print "SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"}
NR > 1 {
    print $11, $6, $7, "NA", $8, $9, $10, "25268"
}' > GCST011096.txt
#GCST90018917
cat GCST90018917_aligned.tsv | awk '
BEGIN {OFS="\t"}
NR == 1 {print "SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"}
NR > 1 {
    print $11, $5, $6, $7, $8, $9, $10, "659165"
}' > GCST90018917.txt
#GCST90476183
cat GCST90476183_aligned.tsv | awk '
BEGIN {OFS="\t"}
NR == 1 {print "SNP", "A1", "A2", "FREQ", "BETA", "SE", "P", "N"}
NR > 1 { 
    print $21, $3, $4, $7, $22, $6, $8, $15
}' > GCST90476183.txt

#metal
cat > metal_script.txt << 'EOF'
SCHEME STDERR

MARKER SNP
ALLELE A2 A1
FREQ FREQ
EFFECT BETA
STDERR SE
PVALUE P
SAMPLESIZE N

PROCESS GCST011096.txt
PROCESS GCST90018917.txt
PROCESS GCST90476183.txt

OUTFILE SLE_metal_096_917_183 .tbl
OUTFILE SLE_metal_096_917_183 .tbl
ANALYZE HETEROGENEITY

QUIT
EOF
${METAL_DIR} metal_script.txt

Rscript ${ROOT_DIR}/other_code/GWAS/meta_analysis/meta_QC_for_scpredixcan.r