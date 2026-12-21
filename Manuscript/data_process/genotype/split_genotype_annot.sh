#!/bin/bash
conda activate imlatools
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
code_dir="${ROOT_DIR}/other_code/Tutorial-master/"
process_dir="${ROOT_DIR}/processed_intermediate/model_training/"

mkdir -p \
  "${process_dir}/pbmc/annot/" \
  "${process_dir}/pbmc/annot/split_chr/" \
  "${process_dir}/pbmc/genotype/" \
  "${process_dir}/pbmc/genotype/split_chr/" \
  "${process_dir}/glom/annot/" \
  "${process_dir}/glom/annot/split_chr/" \
  "${process_dir}/glom/genotype/" \
  "${process_dir}/glom/genotype/split_chr/" \
  "${process_dir}/tub/annot/" \
  "${process_dir}/tub/annot/split_chr/" \
  "${process_dir}/tub/genotype/" \
  "${process_dir}/tub/genotype/split_chr/"

Rscript "${SCRIPT_DIR}/other_code/data_process/genotype/genotype_and_snpannot.r"
#split
#pbmc
python "${code_dir}/split_snp_annot_by_chr.py" \
  "${process_dir}/pbmc/annot/snp_annotation.txt" \
  "${process_dir}/pbmc/annot/split_chr/snp_annot"
python "${code_dir}/split_genotype_by_chr.py" \
  /node1/liuxy/chplot/combind_plasma_B/genotype/step6.vcf \
  "${process_dir}/pbmc/genotype/split_chr/genotype"
#glom
python "${code_dir}/split_snp_annot_by_chr.py" \
  "${process_dir}/glom/annot/snp_annotation.txt" \
  "${process_dir}/glom/annot/split_chr/snp_annot"
python "${code_dir}/split_genotype_by_chr.py" \
  "${process_dir}/glom/genotype/dosage.txt" \
  "${process_dir}/glom/genotype/split_chr/genotype"
#tub
python "${code_dir}/split_snp_annot_by_chr.py" \
  "${process_dir}/tub/annot/snp_annotation.txt" \
  "${process_dir}/tub/annot/split_chr/snp_annot"
python "${code_dir}/split_genotype_by_chr.py" \
  "${process_dir}/tub/genotype/dosage.txt" \
  "${process_dir}/tub/genotype/split_chr/genotype"
