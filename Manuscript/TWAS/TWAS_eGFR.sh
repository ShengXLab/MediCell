#!/bin/bash
#scpredixcan
source ~/.bashrc
conda activate imlatools

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
MEDICELL_ROOT=$(cd "${ROOT_DIR}/../" && pwd)

SPREDIXCAN="${MEDICELL_ROOT}/tools/MetaXcan/software/SPrediXcan.py"

process_dir="${ROOT_DIR}/processed_intermediate/"
output_root="${ROOT_DIR}/processed_intermediate/TWAS_output/"

declare -A celltypes=(
    ["pbmc"]="CD4T CD8T NK B Mono DC"
    ["tub"]="PT LOH DCT CDICA CDICB MNP Plasmacytoid_DC NK NKT CD8T Bcell Th_cell"
    ["glom"]="Endo Podo MC NK NKT Th_cell CD8T Bcell MNP"
)
declare -A tissue_paths=(
    ["pbmc_db"]="${process_dir}/model_training/pbmc/db/"
    ["pbmc_cov"]="${process_dir}/model_training/pbmc/cov_EUR/"
    ["glom_db"]="${process_dir}/model_training/glom/db/"
    ["glom_cov"]="${process_dir}/model_training/glom/cov_EUR/"
    ["tub_db"]="${process_dir}/model_training/tub/db/"
    ["tub_cov"]="${process_dir}/model_training/tub/cov_EUR/"
)
declare -A gwas_map=(
    ["pbmc"]="${process_dir}/GWAS/eGFR_Karczewski_aligned_with_pbmcdb.txt.gz"
    ["glom"]="${process_dir}/GWAS/eGFR_Karczewski_aligned_with_kidneydb.txt.gz"
    ["tub"]="${process_dir}/GWAS/eGFR_Karczewski_aligned_with_kidneydb.txt.gz"
)
disease_name="eGFR"

output_base="${process_dir}TWAS_output/eGFR/"
for tissue in "${!celltypes[@]}"; do
    tissue_output_dir="${output_base}/${tissue}"
    mkdir -p "$tissue_output_dir"

    db_path="${tissue_paths[${tissue}_db]}"
    cov_path="${tissue_paths[${tissue}_cov]}"
    gwas_file="${gwas_map[$tissue]}"

    for ct_value in ${celltypes[$tissue]}; do
        output_file="${tissue_output_dir}/${ct_value}.csv"
        log_file="${tissue_output_dir}/${ct_value}.log"

        if [[ "$tissue" == "pbmc" ]]; then
            db_file="${db_path}/${ct_value}_PCs_and_age_gender_models_filtered_signif.db"
        else
            db_file="${db_path}/${ct_value}_models_filtered_signif.db"
        fi
        cov_file="${cov_path}/${ct_value}.txt.gz"

        if [[ ! -f "$db_file" ]]; then
            echo "DB file not found: $db_file" >&2
            continue
        fi
        if [[ ! -f "$cov_file" ]]; then
            echo "Covariance file not found: $cov_file" >&2
            continue
        fi
        if [[ ! -f "$gwas_file" ]]; then
            echo "GWAS file not found: $gwas_file" >&2
            continue
        fi

        echo "Processing ${disease_name} - ${tissue} - ${ct_value}"
        python "$SPREDIXCAN" \
            --model_db_path "$db_file" \
            --covariance "$cov_file" \
            --keep_non_rsid \
            --model_db_snp_key VarID \
            --gwas_file "$gwas_file" \
            --snp_column VariantID \
            --effect_allele_column ALT \
            --non_effect_allele_column REF \
            --zscore_column zscore \
            --beta_column BETA \
            --pvalue_column P.value \
            --input_pvalue_fix 0 \
            --output_file "$output_file" > "$log_file" 2>&1
    done
done