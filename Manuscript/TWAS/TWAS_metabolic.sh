 #!/bin/bash
conda activate imlatools
SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
MEDICELL_ROOT=$(cd "${ROOT_DIR}/../" && pwd)

SPREDIXCAN="${MEDICELL_ROOT}/tools/MetaXcan/software/SPrediXcan.py"

process_dir="${ROOT_DIR}/processed_intermediate/"
output_root="${ROOT_DIR}/processed_intermediate/TWAS_output/scPrediXcan/"

declare -A celltypes=(
    ["glom"]="Endo Podo MC NK NKT Th_cell CD8T Bcell MNP"
    ["tub"]="PT LOH DCT CDICA CDICB MNP Plasmacytoid_DC NK NKT CD8T Bcell Th_cell"
)
declare -A tissue_paths=(
    ["glom_db"]="${process_dir}/model_training/glom/db/"
    ["glom_cov"]="${process_dir}/model_training/glom/cov_EUR/"
    ["tub_db"]="${process_dir}/model_training/tub/db/"
    ["tub_cov"]="${process_dir}/model_training/tub/cov_EUR/"
)
declare -A gwas_map=(
    ["SBP"]="${process_dir}/GWAS/metabolic/SBP_aligned_with_db_kidney.txt.gz"
    ["Glu"]="${process_dir}/GWAS/metabolic/Glu_aligned_with_db_kidney.txt.gz"
    ["UA"]="${process_dir}/GWAS/metabolic/UA_aligned_with_db_kidney.txt.gz"
    ["uAlb"]="${process_dir}/GWAS/metabolic/uAlb_aligned_with_db_kidney.txt.gz"
    ["uCr"]="${process_dir}/GWAS/metabolic/uCr_aligned_with_db_kidney.txt.gz"
    ["uK"]="${process_dir}/GWAS/metabolic/uK_aligned_with_db_kidney.txt.gz"
    ["uNa"]="${process_dir}/GWAS/metabolic/uNa_aligned_with_db_kidney.txt.gz"
)
output_root="${process_dir}/TWAS_output/"

for disease_name in "${!gwas_map[@]}"; do
    echo -e "$disease_name"
    gwas_path="${gwas_map[$disease_name]}"
    for tissue in "${!celltypes[@]}"; do
        echo -e "$tissue"
        tissue_output_dir="${output_root}/${disease_name}/${tissue}/"
        mkdir -p "$tissue_output_dir"
        db_path="${tissue_paths[${tissue}_db]}"
        cov_path="${tissue_paths[${tissue}_cov]}"
        for ct_value in ${celltypes[$tissue]}; do
            echo -e "$ct_value"
            output_file="${tissue_output_dir}/${ct_value}.csv"
            log_file="${tissue_output_dir}/${ct_value}.log"

            db_file="${db_path}/${ct_value}_models_filtered_signif.db"
            cov_file="${cov_path}/${ct_value}.txt.gz"
            if [[ ! -f "$db_file" ]]; then
                echo "DB file not found: $db_file" >&2
                continue
            fi
            if [[ ! -f "$cov_file" ]]; then
                echo "Covariance file not found: $cov_file" >&2
                continue
            fi
            python "${SPREDIXCAN}" \
                --model_db_path "$db_file" \
                --covariance "$cov_file" \
                --keep_non_rsid \
                --model_db_snp_key VarID \
                --gwas_file "$gwas_path" \
                --snp_column RSID \
                --effect_allele_column alt \
                --non_effect_allele_column ref \
                --zscore_column zscore \
                --beta_column beta \
                --pvalue_column P.value \
                --input_pvalue_fix 0 \
                --output_file "$output_file" > "$log_file" 2>&1
        done
    done
done
