#!/usr/bin/env bash
# GT non-reference counts; AF is computed before the sample subset.
set -euo pipefail
HERE="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
HELPER="${HERE}/helpers/ld_contracts.py"
PARALLEL_RUN="${HERE}/helpers/parallel_run.py"
DOSAGE_DIR="${MC_LD_DOSAGE_DIR:?}"
COV_DIR="${MC_LD_COV_DIR:?}"
ANNOT_PATTERN="${MC_SNP_ANNOT_PATTERN:?}"
PANEL="${MC_LD_PANEL_ID:?An explicit LD panel label is required}"
CORES="${MC_CORES:-4}"
SKIP="${MC_LD_SKIP_EXTRACT:-0}"
POPULATIONS="${MC_LD_POPULATIONS:-}"
PANEL_FILE="${MC_G1000_PANEL:-}"
[[ "$PANEL" =~ ^[A-Za-z0-9_.-]+$ ]] || { echo 'Invalid LD panel label' >&2; exit 1; }
[[ "$SKIP" == 0 || "$SKIP" == 1 ]] || { echo 'Invalid MC_LD_SKIP_EXTRACT' >&2; exit 1; }
read -r -a CHROMS <<< "${MC_CHROMS:?}"
for chr in "${CHROMS[@]}"; do
    [[ "$chr" =~ ^([1-9]|1[0-9]|2[0-2])$ ]] || { echo 'MC_CHROMS must contain space-separated autosomes' >&2; exit 1; }
done
if [[ "$SKIP" == 1 && ( -n "$POPULATIONS" || -n "$PANEL_FILE" ) ]]; then
    echo 'Pre-extracted dosages cannot be population-filtered; supply already-subset dosages' >&2
    exit 1
fi
mkdir -p "$DOSAGE_DIR" "$COV_DIR"
WORK="$(mktemp -d "${COV_DIR}/.ld.XXXXXX")"
trap 'rm -rf -- "$WORK"' EXIT
BCF="${MC_BCFTOOLS:-bcftools}"
if [[ -n "${MC_BCF_PLUGINS:-}" ]]; then export BCFTOOLS_PLUGINS="$MC_BCF_PLUGINS"; fi

SELECTION_MODE="preextracted"
SELECTION_SOURCE="$DOSAGE_DIR"
REQUESTED_SAMPLES=""
if [[ "$SKIP" != 1 ]]; then
    if [[ -n "$POPULATIONS" || -n "$PANEL_FILE" ]]; then
        [[ -n "$POPULATIONS" && -n "$PANEL_FILE" && -z "${MC_G1000_SAMPLES:-}" ]] || {
            echo 'Choose a custom sample list OR a panel with explicit populations' >&2; exit 1;
        }
        REQUESTED_SAMPLES="$WORK/population_samples.txt"
        python3 "$HELPER" population-samples "$PANEL_FILE" "$POPULATIONS" "$REQUESTED_SAMPLES"
        SELECTION_MODE="panel"
        SELECTION_SOURCE="$PANEL_FILE"
    else
        REQUESTED_SAMPLES="${MC_G1000_SAMPLES:?A custom sample list or explicit population selection is required}"
        SELECTION_MODE="sample-list"
        SELECTION_SOURCE="$REQUESTED_SAMPLES"
    fi
fi

export HELPER DOSAGE_DIR COV_DIR ANNOT_PATTERN PANEL WORK BCF
export REQUESTED_SAMPLES SELECTION_MODE SELECTION_SOURCE POPULATIONS SKIP
export MC_G1000_VCF_PATTERN MC_GENOME_BUILD MC_GWAS_POPULATION

extract_chr() {
    local chr="$1"
    local cwork="$WORK/extract_chr${chr}"
    mkdir -p "$cwork"
    local INPUT="${MC_G1000_VCF_PATTERN:?}"
    INPUT="${INPUT/\{chr\}/$chr}"
    local ANNOT="${ANNOT_PATTERN/\{chr\}/$chr}"
    local target="$DOSAGE_DIR/chr${chr}_${PANEL}.txt.gz"
    local sidecar="$DOSAGE_DIR/chr${chr}_${PANEL}.samples.txt"
    python3 "$HELPER" sites "$ANNOT" "$chr" "$cwork/sites.tsv"
    "$BCF" query -l "$INPUT" > "$cwork/available"
    python3 "$HELPER" samples "$REQUESTED_SAMPLES" "$cwork/available" "$cwork/requested"
    if [[ -e "$target" ]]; then
        [[ -s "$sidecar" ]] && cmp -s "$cwork/requested" "$sidecar" || {
            echo "Existing LD dosage has a different/unverifiable sample selection: $target; use another label/directory" >&2
            return 1
        }
    fi
    # Moving fill-tags after subset would change the historical AF semantics.
    "$BCF" +fill-tags "$INPUT" -Ou -- -t AF | \
        "$BCF" view -m2 -M2 -v snps -T "$cwork/sites.tsv" -S "$cwork/requested" -Ob -o "$cwork/subset.bcf"
    "$BCF" query -l "$cwork/subset.bcf" > "$cwork/actual"
    cmp "$cwork/requested" "$cwork/actual" || { echo "VCF sample order mismatch (chr${chr})" >&2; return 1; }
    local n
    n="$(wc -l < "$cwork/requested")"
    "$BCF" query -f '%CHROM\t%POS\t%REF\t%ALT\t%AF[\t%GT]\n' "$cwork/subset.bcf" | \
        python3 "$HELPER" gt "$cwork/chr${chr}_dosage.gz" "$chr" "$n"
    mv "$cwork/chr${chr}_dosage.gz" "$target"
    cp "$cwork/requested" "$sidecar"
}
export -f extract_chr

align_chr() {
    local chr="$1"
    local cwork="$WORK/align_chr${chr}"
    mkdir -p "$cwork"
    local ANNOT="${ANNOT_PATTERN/\{chr\}/$chr}"
    python3 "$HELPER" align "$ANNOT" "$DOSAGE_DIR/chr${chr}_${PANEL}.txt.gz" "$cwork/chr${chr}.txt.gz" "$chr"
    mv "$cwork/chr${chr}.txt.gz" "$COV_DIR/chr${chr}.txt.gz"
    {
        printf 'panel_id\t%s\ngwas_population\t%s\ngenome_build\t%s\naf_semantics\tbefore_sample_subset\nsample_order\t%s\n' \
            "$PANEL" "${MC_GWAS_POPULATION:-unspecified}" "${MC_GENOME_BUILD:?}" "$SKIP: 1=preextracted order not independently verifiable; 0=VCF/requested verified"
        printf 'selection_mode\t%s\nselection_source\t%s\nld_populations\t%s\n' \
            "$SELECTION_MODE" "$SELECTION_SOURCE" "$POPULATIONS"
        python3 - "$DOSAGE_DIR/chr${chr}_${PANEL}.samples.txt" <<'PYMETA'
import hashlib
from pathlib import Path
import sys
p = Path(sys.argv[1])
if p.is_file():
    data = p.read_bytes()
    print('sample_count\t' + str(len(data.splitlines())))
    print('sample_sha256\t' + hashlib.sha256(data).hexdigest())
else:
    print('sample_count\tunknown')
    print('sample_sha256\tunknown')
PYMETA
    } > "$COV_DIR/chr${chr}.metadata.tsv"
}
export -f align_chr

if [[ "$SKIP" != 1 ]]; then
    python3 "$PARALLEL_RUN" --cores "$CORES" --fn extract_chr -- "${CHROMS[@]}"
fi
python3 "$PARALLEL_RUN" --cores "$CORES" --fn align_chr -- "${CHROMS[@]}"
python3 "$HELPER" check-many "$COV_DIR" "${CHROMS[@]}"
