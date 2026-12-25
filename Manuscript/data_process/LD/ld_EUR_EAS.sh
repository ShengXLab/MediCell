#!/bin/bash
source ~/.bashrc
conda activate R4.4.3

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" &>/dev/null && pwd)
ROOT_DIR=$(cd "${SCRIPT_DIR}/../../../" && pwd)
RAW_LD_DIR="${ROOT_DIR}/raw_data/LD"
BASE_1000G="${ROOT_DIR}/processed_intermediate/LD/EUR_EAS/base_1000G"
LD_PBMC="${ROOT_DIR}/processed_intermediate/model_training/pbmc/cov/"
LD_GLOM="${ROOT_DIR}/processed_intermediate/model_training/glom/cov/"
LD_TUB="${ROOT_DIR}/processed_intermediate/model_training/tub/cov/"
LD_PSEUDOBULK="${ROOT_DIR}/processed_intermediate/model_training/pbmc_pseudobulk/cov/"

SAMPLE_LIST="${RAW_LD_DIR}/EUR_EAS_samples.txt"
mkdir -p "${BASE_1000G}" "${LD_PBMC}" "${LD_GLOM}" "${LD_TUB}" "${LD_PSEUDOBULK}"

CELLS_PBMC=("B" "CD4T" "CD8T" "DC" "Mono" "NK")
CELLS_GLOM=("Bcell" "Endo" "MC" "MNP" "NK" "NKT" "Podo" "Th_cell" "CD8T")
CELLS_TUB=("Bcell" "CD8T" "CDICA" "CDICB" "DCT" "LOH" "MNP" "NK" "NKT" "PT" "Th_cell" "Plasmacytoid_DC")
CELLS_PSEUDOBULK=(BimmNaive Bmem CD4all CD4effCM CD4TGFbStim CD8all CD8eff CD8unknown MonoC MonoNC NKact NKmat Plasma)

for chr in {1..22}; do
    INPUT_VCF="${RAW_LD_DIR}/ALL.chr${chr}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz"
    OUT_CHR="${BASE_1000G}/chr${chr}_EUR_EAS.txt.gz"
    echo "=== Extract chr${chr} ==="

    bcftools +fill-tags "$INPUT_VCF" -Ou -- -t AF | \
    bcftools view -S "$SAMPLE_LIST" --force-samples -Ou | \
    bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF[\t%GT]\n' | awk '
    {
        chr = $1
        pos = $2
        ref = $3
        alt = $4
        af_val = $5
        id = chr "_" pos "_" ref "_" alt

        printf "%s\t%s\t%s\t%s\t%s\t%s", chr, id, pos, ref, alt, af_val

        for (i=6; i<=NF; i++) {
            gt = $i
            if (gt == "." || gt == ".|.") {
                printf "\tNA"
            } else {
                split(gt, a, /[|/]/)
                dos = (a[1] != "0") + (a[2] != "0")
                printf "\t%d", dos
            }
        }
        printf "\n"
    }
    ' | gzip > "$OUT_CHR"
done

for chr in {1..22}; do
    ANNOT="${BASE_1000G}/snp_annot/snp_annot.chr${chr}.txt"
    IN_GZ="${BASE_1000G}/chr${chr}_EUR_EAS.txt.gz"
    OUT_GZ="${BASE_1000G}/chr${chr}.txt.gz"
    echo "=== Fix chr${chr} ==="

    zcat "$IN_GZ" | awk '
    BEGIN{FS = "\t"; OFS = "\t"}
    NR == FNR {
        if(NR == 1) next
        c = $1; p = $2;
        std_r = $4; std_a = $5;
        std_id = c "_" p "_" std_r "_" std_a
        key = c "," p
        ref_map[key] = std_r
        alt_map[key] = std_a
        id_map[key] = std_id
        next
    }
    {
        c = $1; pos = $3;
        g_r = $4; g_a = $5;
        key = c "," pos

        if ( !(key in ref_map) ) next

        std_r = ref_map[key]
        std_a = alt_map[key]
        new_id = id_map[key]

        if (g_r == std_r && g_a == std_a) {
            final_ref = g_r
            final_alt = g_a
            final_af = $6
        } else if (g_r == std_a && g_a == std_r) {
            final_ref = std_r
            final_alt = std_a
            final_af = 1.0 - $6
            for(k=7; k<=NF; k++){
                if($k != "NA"){
                    $k = 2 - $k
                }
            }
        } else {
            next
        }

        $2 = new_id
        $4 = final_ref
        $5 = final_alt
        $6 = final_af

        print $0
    }
    ' "$ANNOT" <(zcat "$IN_GZ") | gzip -c > "$OUT_GZ"
done

#pbmc
for ct in "${CELLS_PBMC[@]}"; do
    DB="${ROOT_DIR}/processed_intermediate/model_training/pbmc_scpredixcan/db/${ct}_PCs_and_age_gender_models_unfiltered.db"
    COV_OUT="${LD_PBMC}/${ct}.txt.gz"
    conda run -n imlatools python -m MetaXcan.software.M01_covariances_correlations \
    --weight_db "${DB}" \
    --input_folder "${BASE_1000G}" \
    --delimiter $'\t' \
    --covariance_output "${COV_OUT}"
done

#glom
for ct in "${CELLS_GLOM[@]}"; do
    DB="${ROOT_DIR}/processed_intermediate/model_training/glom_scpredixcan/db/${ct}_models_unfiltered.db"
    COV_OUT="${LD_GLOM}/${ct}.txt.gz"
    conda run -n imlatools python -m MetaXcan.software.M01_covariances_correlations \
    --weight_db "${DB}" \
    --input_folder "${BASE_1000G}" \
    --delimiter $'\t' \
    --covariance_output "${COV_OUT}"
done

#tub
for ct in "${CELLS_TUB[@]}"; do

    DB="${ROOT_DIR}/processed_intermediate/model_training/tub_scpredixcan/db/${ct}_models_unfiltered.db"
    COV_OUT="${LD_TUB}/${ct}.txt.gz"
    conda run -n imlatools python -m MetaXcan.software.M01_covariances_correlations \
    --weight_db "${DB}" \
    --input_folder "${BASE_1000G}" \
    --delimiter $'\t' \
    --covariance_output "${COV_OUT}"
done

#for pseudobulk
#!/bin/bash

for ct in "${CELLS_PSEUDOBULK[@]}"; do
    DB="${ROOT_DIR}/processed_intermediate/model_training/pbmc_pseudobulk/db/${ct}_models_filtered_signif.db"
    COV_OUT="${LD_PSEUDOBULK}/${ct}.txt.gz"
    conda run -n imlatools python -m MetaXcan.software.M01_covariances_correlations \
    --weight_db "${DB}" \
    --input_folder "${BASE_1000G}" \
    --delimiter $'\t' \
    --covariance_output "${COV_OUT}"
done
