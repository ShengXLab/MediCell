#!/bin/bash
source ~/.bashrc
conda activate imlatools

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
MEDICELL_ROOT=$(cd "${ROOT_DIR}/../" && pwd)

SPREDIXCAN="${MEDICELL_ROOT}/tools/MetaXcan/software/SPrediXcan.py"

process_dir="${ROOT_DIR}/processed_intermediate/"
output_root="${ROOT_DIR}/processed_intermediate/TWAS_output/pseudobulk/"

declare -A celltypes=(
    ["pbmc"]="BimmNaive Bmem CD4all CD4effCM CD4TGFbStim CD8all CD8eff MonoC MonoNC NKact NKmat"
)

declare -A tissue_paths=(
    ["pbmc_db"]="${process_dir}/model_training/pbmc_pseudobulk/db/"
    ["pbmc_cov"]="${process_dir}/model_training/pbmc_pseudobulk/cov/"
)

gwas_file="${process_dir}/processed_intermediate/metal/SLE_metal_filt_pbmc.tsv"
disease="SLE"

for tissue in "${!celltypes[@]}"; do
    tissue_output_dir="${output_root}/${tissue}/${disease}"
    mkdir -p "${tissue_output_dir}"

    db_path="${tissue_paths[${tissue}_db]}"
    cov_path="${tissue_paths[${tissue}_cov]}"

    for ct_value in ${celltypes[$tissue]}; do
        output_file="${tissue_output_dir}/${ct_value}.csv"
        log_file="${tissue_output_dir}/${ct_value}.log"

        db_file="${db_path}/${ct_value}.db"
        cov_file="${cov_path}/${ct_value}_covariances.txt.gz"

        if [[ ! -f "${db_file}" ]]; then
            echo "DB file not found: ${db_file}" >&2
            continue
        fi
        if [[ ! -f "${cov_file}" ]]; then
            echo "Covariance file not found: ${cov_file}" >&2
            continue
        fi

        echo "Processing ${disease} - ${tissue} - ${ct_value}"
        python "${SPREDIXCAN}" \
            --model_db_path "${db_file}" \
            --covariance "${cov_file}" \
            --keep_non_rsid \
            --model_db_snp_key VarID \
            --gwas_file "${gwas_file}" \
            --snp_column MarkerName \
            --effect_allele_column Allele1 \
            --non_effect_allele_column Allele2 \
            --beta_column Effect \
            --pvalue_column P-value \
            --se_column StdErr \
            --input_pvalue_fix 0 \
            --output_file "${output_file}" > "${log_file}" 2>&1
    done
done
