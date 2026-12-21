#!/bin/bash
conda activate imlatools
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
code_dir="${ROOT_DIR}other_code/data_process/annotation/"
process_dir="${ROOT_DIR}/processed_intermediate/model_training/"
raw_dir="${ROOT_DIR}/raw_data/"
python ${code_dir}/parse_gtf.py ${raw_dir}/Homo_sapiens.GRCh37.82.chr_patch_hapl_scaff.gtf ${process_dir}/pbmc/annot/gene_annot.parsed.txt
python ${code_dir}/parse_gtf.py ${raw_dir}/gencode.v19.annotation.gtf ${process_dir}/glom/annot/gene_annot.parsed.txt

Rscript ${ROOT_DIR}/other_code/data_process/annotation/gene_annotation.r