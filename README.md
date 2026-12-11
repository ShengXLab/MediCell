# MediCell

MediCell is an integrative framework that combines single-cell reference
profiles with bulk transcriptomic and genotype data to map cell-type-dependent
genetic effects. It has two modules:

1. **Cell-type-resolved TWAS.** Bulk RNA-seq is deconvolved into cell-type
   expression with CIBERSORTx and ENIGMA [1, 2]. Cell-type-specific genetically
   regulated expression (GReX) models are then trained with elastic net [4] and
   tested for association with GWAS summary statistics using S-PrediXcan [5].
2. **Cell-type-resolved perturbagen prioritization.** A scoring algorithm
   developed for MediCell (`medicell.py lincs`) identifies the cell types in
   which pharmacological or genetic perturbations are most likely to act on a
   trait. LINCS L1000 [8, 9] perturbagen signatures are first tested for
   enrichment among the TWAS genes with `fgsea` [10]. For the leading-edge genes
   of each enriched perturbagen, the TWAS association strength is then
   weighted by how specifically each gene is expressed in a cell type. Summing
   over the leading-edge genes gives a perturbagen × cell-type score matrix.

Numbers in square brackets refer to the [References](#references).


## Workflow

See the [analysis workflow overview](workflow) for the seven-stage cell-type
TWAS workflow and its current driver-step names. The diagram also shows the
optional second module, which scores LINCS perturbagens in each cell type with
the MediCell scoring algorithm (see [Section 2](#2-cell-type-resolved-perturbagen-prioritization)).

![MediCell analysis workflow](docs/workflow.png)


## Source-only distribution

The Git checkout contains current pipeline code, retained historical scripts,
environment definitions, verification scripts, and documentation. Private
biological inputs, cohort-derived fixtures, and trained models are not included.
The retained study manifest and historical data-directory description are
configuration/documentation, not biological payloads.

The original software and public LINCS reference archives are separate from
ordinary Git files. See the [distribution asset index](release/README.md) for
archive names, checksums, contents, and compatibility notes. Publishing this
index does not itself upload GitHub Release attachments. Do not add private
cohort data to the repository or its release assets.


## Installation

Requirements: an `x86_64` Linux system with Conda. Use the scripts and YAMLs
from the same checkout/version. Creating the YAML environments **alone does not
install ENIGMA or PEER**; run `setup.sh` as described below.

1. Provide separately obtained tool/reference assets (or supply your own METAL
   and MetaXcan paths with `--metal-bin` and `--metaxcan-dir`). If authorized
   archives were supplied separately, their expected extraction layout is:

```bash
# Run from the current MediCell checkout; obtain archives separately.
(cd release && sha256sum -c SHA256SUMS)
# Extract tools only: do not overwrite current code with the historical bundle.
tar xzf release/medicell-software.tar.gz --strip-components=1 -C . MediCell/tools/METAL MediCell/tools/MetaXcan
tar xzf release/medicell-ref-data.tar.gz -C data
```

The reference archive belongs under `MediCell/data/`, producing `data/ref/lincs/`.
An older release archive may predate the current source: use `setup.sh`,
`envs/`, and `script/` from the same version as `medicell.py`.
A Git checkout does not include the ignored `tools/` binaries or reference data.

2. Create the runtimes and install the two source-only R packages:

```bash
bash setup.sh
```

The installer creates any missing environments and reuses existing ones
without recreating them. Each R package is built from source into the library
of its own environment (`.Library`): ENIGMA into `R4.4.3` and PEER into
`r3.6.3`. Neither package is installed into the Python environment
(`imlatools`), and pre-built R libraries or R 3.4.3 binaries from older release
bundles are not used. The installer stops with an error if a functional check
fails.

PEER's native code is compiled with CMake 3, SWIG, make and GCC 9, which are
listed in the `r3.6.3` YAML. If an existing `r3.6.3` environment lacks these
tools, `setup.sh` installs them before building PEER. For any other missing
dependency in an existing environment, compare it with its YAML and install the
missing packages before retrying.

| Component | Runtime | Installation |
|---|---|---|
| ENIGMA 0.1.5 [2] | `R4.4.3` | Public [WWXkenmo/ENIGMA](https://github.com/WWXkenmo/ENIGMA), pinned at `d84722d82019de54b1dc29828853d5eaac5a6d0d` |
| PEER 1.0 [3] | `r3.6.3` | Public [PMBio/peer](https://github.com/PMBio/peer), pinned at `40bc4b2cd92459ce42f44dfe279717436395f3f6`, compiled with this R |
| Python / bcftools | `imlatools` | `envs/imlatools.yml`; bcftools >= 1.9 with `+fill-tags` AF support; no ENIGMA/PEER installation here |
| METAL [6] / MetaXcan [5] | `tools/` or explicit CLI paths | Separate release assets; not rebuilt by `setup.sh` |
| Reference databases | `data/ref/` | Separate reference archive |

If you already created all three YAML environments, run
`bash setup.sh --skip-env-create`. Use `--reinstall` to force a source rebuild;
`--r-env`, `--peer-env`, and `--py-env` select alternative Conda names.
The runtime no longer injects old `tools/R_libs/` copies, which may contain
non-relocatable or incompatible compiled libraries. `--env-base` portable
runtimes must already contain the packages in their own R libraries.
The pipeline always runs the R of the selected Conda environment. When it
starts an R step, it unsets any inherited `R_HOME` and `R_LIBS*` variables and
skips the user- and site-level `.Renviron` and `.Rprofile` files. This also
applies to R called from inside Bash steps. A different R installation on the
machine therefore cannot change the runtime that `setup.sh` checked. Install
any additional R packages into the selected Conda environment instead of using
`R_LIBS` or startup profiles.

For a server without GitHub access, transfer the pinned source archives (or
source directories, **not installed R package directories**) and run:

```bash
bash setup.sh --skip-env-create \
    --enigma-src /path/to/ENIGMA-source.tar.gz \
    --peer-src /path/to/peer-source.tar.gz
```

Offline mode only replaces the source downloads. `setup.sh` cannot download
Conda packages without network access, so the three Conda environments must
already exist with all of their dependencies, including the PEER build tools
listed above. Sources are copied/extracted to a private temporary build
directory; the supplied sources are not modified. Release bundles built by
`make_bundle.sh` include this installer, not host-built ENIGMA/PEER libraries.

3. Check package loading, actual APIs/native PEER fitting, and bcftools AF support:

```bash
bash setup.sh --check-only
# Or check each R runtime directly, without activating the other R:
conda run -n R4.4.3 Rscript --vanilla script/check_runtime.R enigma
conda run -n r3.6.3 Rscript --vanilla script/check_runtime.R peer
```

## Usage

### 1. Cell-type TWAS

#### Required data

- **Cohort & sequencing data (self-prepared):**
  - **Bulk RNA-seq** expression matrix (`--bulk-tpm`, TPM) and **matched individual genotypes** (`--genotype-pattern`, dosage `[0, 2]` + SNP annotations `--snp-annot-pattern` / `--snp-annot-file`) from the same individuals, along with **sample covariates** (`--covariates`, e.g., PCs, sex, age, batch). Pre-filter expression inputs to **protein-coding genes** to match the manuscript workflow (`normExp` does not filter gene biotypes automatically).
  - **Tissue-matched scRNA-seq reference** (`--enigma-ref`, cell-type-aggregated TPM over protein-coding genes) and **cell-type fractions** (`--cibersortx-frax`, externally estimated via [CIBERSORTx](https://cibersortx.stanford.edu/) [1]).
  - **GWAS summary statistics** (`--gwas-manifest` or `--gwas-summary`) for the target trait/disease (e.g., from the [NHGRI-EBI GWAS Catalog](https://www.ebi.ac.uk/gwas/) or published studies).
- **Public reference data (download & match genome build / GWAS ancestry):**
  - **1000 Genomes Phase 3 VCFs & sample panel** [7] (`--g1000-vcf-pattern`, `--g1000-panel`, `--ld-population` matched to GWAS ancestry): [1000 Genomes Phase 3 FTP/HTTPS release](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/) (including per-chromosome VCFs and `integrated_call_samples_v3.20130502.ALL.panel`).
  - **Gene annotations & ID mapping** (`--gene-annot`, `--gene-pos`): [GENCODE Human](https://www.gencodegenes.org/human/) ([GRCh37 Release 19](https://www.gencodegenes.org/human/release_19.html)) or Ensembl archive matching your assembly (`GRCh37` / `GRCh38`).

#### Quick start

Run the full cell-type TWAS pipeline end-to-end:

```bash
python3 medicell.py --output-dir run_out --cell-type-twas \
    --cores 4 \
    --cell-type B,CD4T,CD8T,NK,Mono,DC \
    --peer-nk 2 --peer-keep 2 \
    --training-population EUR --gwas-population EUR_EAS \
    --bulk-tpm           path/to/bulk_TPM.txt \
    --enigma-ref         path/to/sc_reference_TPM.matrix \
    --cibersortx-frax    path/to/CIBERSORTx_fractions.txt \
    --covariates         path/to/covariates.txt \
    --snp-annot-pattern  path/to/snp_annot.chr{chr}.txt \
    --genotype-pattern   path/to/genotype.chr{chr}.txt \
    --gene-annot         path/to/gene_annot.parsed.txt \
    --snp-annot-file     path/to/snp_annotation.txt \
    --gwas-manifest      path/to/gwas_manifest.tsv --gwas-id TRAIT \
    --g1000-vcf-pattern  path/to/1000G/ALL.chr{chr}.phase3...genotypes.vcf.gz \
    --g1000-panel        path/to/1000G/integrated_call_samples_v3.20130502.ALL.panel \
    --ld-population     EUR,EAS \
    --gene-pos           path/to/gene_pos_grch37.82.csv
```

#### Run modes

Use `--cell-type-twas` to run cell-type TWAS (or omit step selectors). To run a
single step or a subset, use the descriptive step flags (`--inferExp`,
`--summarizeTWAS`, etc.), positional subcommand (`medicell.py inferExp ...`),
or `--step`:

```bash
# Run only ENIGMA expression inference
python3 medicell.py --inferExp --output-dir run_out --cell-type B,CD4T \
    --bulk-tpm path/to/bulk_TPM.txt --enigma-ref path/to/sc_reference_TPM.matrix \
    --cibersortx-frax path/to/CIBERSORTx_fractions.txt

# Run only the TWAS summary step, using existing TWAS results in run_out
python3 medicell.py --summarizeTWAS --output-dir run_out --cell-type B \
    --gene-pos path/to/gene_pos_grch37.82.csv

# Combine multiple step flags (or use --step normExp,peerCov)
python3 medicell.py --normExp --peerCov --output-dir run_out --cell-type B \
    --peer-nk 2 --peer-keep 2 --covariates path/to/covariates.txt
```

`--cell-type-twas`, `--step`, and `--<step>` flags are mutually exclusive (combining
multiple `--<step>` flags is supported). Selected steps always execute in
pipeline order, regardless of argument order; duplicates run only once.
Only selected steps run: prerequisites are **not** run automatically.

Canonical step names:

| Step (`--<step>`) | Required data arguments |
|---|---|
| `inferExp` | `--bulk-tpm`, `--enigma-ref`, `--cibersortx-frax` |
| `normExp` | (uses `inferExp` output) |
| `peerCov` | `--covariates` |
| `trainModel` | `--snp-annot-pattern`, `--genotype-pattern`, `--gene-annot` |
| `buildDB` | (uses `trainModel` output) |
| `alignGWAS` | `--snp-annot-file`, `--gwas-manifest`, `--gwas-id` |
| `metaGWAS` *(optional)* | (multi-study meta; skipped with `--skip-gwas-meta` or `--gwas-summary`) |
| `filterGWAS` *(optional)* | (post-meta QC; skipped with `--skip-gwas-meta` or `--gwas-summary`) |
| `extractLD` | `--snp-annot-pattern` and an LD label; fresh extraction also requires `--g1000-vcf-pattern` plus either panel/populations or a custom sample list (below) |
| `buildLD` | LD label matching `extractLD` (e.g. `--ld-panel-id EUR_EAS`); uses `buildDB` + `extractLD` output |
| `runTWAS` | LD label matching `buildLD`; uses `buildDB` + `buildLD` + `filterGWAS` / `--gwas-summary` |
| `summarizeTWAS` | `--gene-pos` |

Other steps use upstream results and need no additional original data
arguments. For multiple steps, provide the union of their required inputs.
Existing tool and environment options still apply.

#### GWAS modes

For raw/multi-cohort GWAS inputs, `alignGWAS` / `metaGWAS` / `filterGWAS` use an explicit manifest (`--gwas-manifest`):

- `--gwas-manifest FILE` — TSV with one row per GWAS study and the exact columns:

  ```
  study_id  path  build  effect_scale  chr_col  pos_col  ea_col  oa_col
  effect_mode  effect_col  se_col  p_col  eaf_col  n_mode  n_value  n_col
  ```

  `path` must be absolute; `effect_scale` is `linear` or `log_odds`;
  `effect_mode` is `beta_se`, `or_se` (SE of the log-OR) or `or_p` (SE
  back-computed from OR and P); `n_mode` is `none`, `constant` (`n_value`)
  or `column` (`n_col`). Unused optional columns are left empty. Runs produce
  the `{gwas_id}_meta` output prefix and filter policy `none` by default.

`metaGWAS` and `filterGWAS` are **optional** and only needed for multi-study
meta-analysis (e.g., combining multiple GWAS cohorts). A pre-QC'd single-study
GWAS can run either:

- directly with `--cell-type-twas --gwas-summary FILE --gwas-id TRAIT` (automatically skips
  `alignGWAS`, `metaGWAS`, and `filterGWAS`; `FILE` must include columns
  `MarkerName`, `Allele1`, `Allele2`, `Effect`, `StdErr`, `P-value`), or
- with `--cell-type-twas --gwas-manifest SINGLE_STUDY.tsv --skip-gwas-meta --gwas-id TRAIT`
  (runs `alignGWAS` to harmonize alleles against `--snp-annot-file` and skips
  `metaGWAS` / `filterGWAS`).

The active GWAS configuration is recorded under `{output-dir}/`, so re-running
`metaGWAS`/`filterGWAS`/`runTWAS` in the same output directory recovers it.
`--gwas-id` is a trait label used in output names and reports.

#### Explicit analysis configuration

- `--cell-type` is always required and must match the reference cell-type names.
- `--peer-nk` and `--peer-keep` are required only for `peerCov`. Use `0`/`0`
  for known covariates only; no PEER factors are inferred in this mode.
- `--twas-model-set filtered-signif|unfiltered` (default `filtered-signif`) selects the database for `runTWAS`. `buildDB` always retains `{ct}_models_unfiltered.db` for `buildLD` SNP lookup and generates `{ct}_models_filtered_signif.db` by filtering whole genes (`R^2 > 0.01` and CV `p < 0.05`, dropping unqualified genes entirely).
- `--training-population` is optional metadata for `buildDB` (default `unspecified`).

Sample IDs default to exact matching and gene annotations default to the
standard schema. Old inputs requiring R-style sample names or a missing
`gene_id` column must explicitly select `--sample-id-policy legacy-rnames`
or `--gene-annot-format legacy-name-is-id`, respectively. Use separate output
directories for separate cohorts. `--ld-panel-id` names the LD panel independently
of the training population.

#### LD population selection and reuse

There is **no default LD ancestry**. Select the samples explicitly using the
standard 1000 Genomes panel (`sample`, `pop`, `super_pop` columns):

```bash
python3 medicell.py --extractLD --output-dir run_out --cell-type B,CD4T \
    --chromosome 10 --snp-annot-pattern 'path/to/snp_annot.chr{chr}.txt' \
    --g1000-vcf-pattern 'path/to/1000G/chr{chr}.vcf.gz' \
    --g1000-panel path/to/integrated_call_samples_v3.20130502.ALL.panel \
    --ld-population EUR,EAS
```

`EUR,EAS` selects the union of both superpopulations. Subpopulations such as
`CEU,GBR` also work, as does a mixture such as `EUR,CEU` (samples are included
once). Codes are case-insensitive; the generated list preserves panel row
order. Unknown/unrepresented codes, malformed panels, fewer than two samples,
or any selected sample missing from a VCF cause an error rather than silently
changing the population. AF is computed on the input VCF **before** sample
subsetting, preserving the original pipeline semantics.

Alternatively, supply a custom one-ID-per-line list:

```bash
python3 medicell.py --extractLD --output-dir run_out --cell-type B,CD4T \
    --chromosome 10 --snp-annot-pattern 'path/to/snp_annot.chr{chr}.txt' \
    --g1000-vcf-pattern 'path/to/1000G/chr{chr}.vcf.gz' \
    --g1000-sample-list path/to/custom_samples.txt --ld-panel-id CUSTOM
```

These two sample-selection modes are mutually exclusive. `--ld-panel-id` is
only an output label, not a population filter. Label precedence is an explicit
`--ld-panel-id`, then selected populations joined by `_` (`EUR,EAS` ->
`EUR_EAS`), then an explicit/recovered `--gwas-population` label. The latter is
metadata only and never selects VCF samples. LD steps fail if no label can be
resolved. Reuse the **same label** in later invocations:

```bash
python3 medicell.py --buildLD --output-dir run_out --cell-type B,CD4T \
    --chromosome 10 --ld-panel-id EUR_EAS
```

Pre-extracted dosage files cannot be population-filtered because they do not
carry sample identities. They must already contain the intended samples:

```bash
python3 medicell.py --extractLD --output-dir run_out --cell-type B,CD4T \
    --chromosome 10 --snp-annot-pattern 'path/to/snp_annot.chr{chr}.txt' \
    --ld-dosage-dir path/to/already_subset_dosages --ld-panel-id EUR_EAS
```

This last mode aligns existing `chr10_EUR_EAS.txt.gz` dosages; it does not
extract a new subset. Do not combine it with `--ld-population`/`--g1000-panel`.
Legacy combinations with `--g1000-sample-list` warn that the list is not applied.
Fresh extraction writes `chr{chr}_{panel}.samples.txt` and per-chromosome
metadata recording selection mode/source, populations, sample count, and
sample-list SHA-256. Re-extraction under an existing label rejects a different
or unverifiable sample list; use another label/directory instead.

#### Parameters

`--cell-type` and `--output-dir` are always required. Data inputs are required
according to the selected steps above; tuning options retain their defaults:

| Parameter | Description |
|---|---|
| `--output-dir` | run directory; all results are written here |
| `--bulk-tpm` | bulk TPM expression matrix (genes x samples) |
| `--enigma-ref` | single-cell reference matrix (TPM, aggregated by cell type) |
| `--cibersortx-frax` | externally estimated CIBERSORTx cell-type fractions passed into `inferExp` (ENIGMA) instead of internal fraction estimation |
| `--covariates` | covariates txt, first column = sample ID, then covariate columns (required for `peerCov`; format below) |
| `--cat-cov` | comma-separated categorical covariate columns to dummy-encode (default none) |
| `--min-level-count` | drop categorical levels with fewer samples (default 5) |
| `--peer-nk` | PEER hidden factors per cell type; explicit value required for `peerCov` |
| `--peer-keep` | PEER factors kept; explicit value required for `peerCov`; must be ≤ `--peer-nk` |
| `--snp-annot-pattern` | per-chromosome SNP annotation, with `{chr}` placeholder |
| `--genotype-pattern` | per-chromosome genotype dosage, with `{chr}` placeholder |
| `--gene-annot` | gene annotation (TSS-collapsed `start == end`, or with `strand`/`tss` column to resolve TSS) |
| `--snp-annot-file` | single-file genotype panel SNP annotation (for GWAS align) |
| `--g1000-vcf-pattern` | 1000 Genomes Phase 3 VCF pattern, with `{chr}` placeholder |
| `--g1000-panel` | Standard 1000G sample/pop/super_pop panel; required with `--ld-population` |
| `--ld-population` | Comma-separated superpopulations/subpopulations, e.g. `EUR,EAS` or `CEU,GBR`; no default |
| `--g1000-sample-list` | Explicit custom sample list matching the desired LD ancestry; alternative to panel/population selection |
| `--gene-pos` | gene position annotation CSV (GRCh37, with gene_id/gene_name columns) |

Input contracts:

| Parameter | Description |
|---|---|
| `--sample-id-policy` | `exact` (default) or explicitly selected `legacy-rnames` |
| `--cov-layout` | `auto`, `samples` or `covariates` (default auto) |
| `--gene-annot-format` | `standard` (default) or explicitly selected `legacy-name-is-id` |
| `--genome-build` | `GRCh37` (default) or `GRCh38`; declared for this cohort's coordinates, no liftover is performed |
| `--training-population` | optional population label stored with the trained models (default `unspecified`) |
| `--gwas-population` | GWAS ancestry metadata; fallback LD label only when no explicit panel label/populations are supplied; never filters samples |
| `--ld-panel-id` | LD output label; explicit label > selected populations joined by `_` > explicit/recovered `--gwas-population`; no ancestry default |
| `--twas-model-set` | `filtered-signif` (default; gene-level filter `R^2 > 0.01` & CV `p < 0.05`) or `unfiltered` for `runTWAS`; `buildDB` always retains `unfiltered` DB for `buildLD` |
| `--gwas-filter-policy` | `none` (default for `--gwas-manifest`) or `legacy` (filters discordant study effect directions and heterogeneity `I^2 > 50%` & `P_het < 0.05`, matching the manuscript heterogeneity filter) |
| `--maf` | MAF threshold for `trainModel` genotypes in `[0, 0.5]` (default `0.01`; manuscript used `0.05`) |
| `--maf-policy` | `filter` (drop variants `< --maf`) or `verify` (fail if input genotype violates `--maf`) |

##### Covariates file format

Tab- or space-separated with a header. Two layouts are auto-detected:

- **Recommended**: rows = samples, first column = sample ID, then one covariate
  column each. Numeric columns pass through as-is.
- **Legacy** (OneK1K-style): rows = covariates, columns = samples, first column
  = covariate names.

Columns listed in `--cat-cov` are treated as categorical and dummy-encoded,
and levels with fewer than `--min-level-count` samples are dropped.

```
id	age	sex	pc1	...	RIN	Sclerosis	Batch
sample1	54	0	0.01	...	7.2	0.15	3
sample2	47	1	-0.02	...	6.8	0.04	1
```
To reuse a phenotype table stored in an RData file (e.g. the kidney
`QTLData.RData` with `AAglomPhe2`/`AAtubPhe2`), export it once:

```r
load("QTLData.RData")
# put numeric covariates first, then the categorical ones you will list in --cat-cov
write.table(cbind(id = rownames(AAglomPhe2), AAglomPhe2),
            "glom_covariates.txt", sep = "\t", quote = FALSE)
```

then run with `--covariates glom_covariates.txt --cat-cov Pairend,Gender,Batch`.

Run control:

| Parameter | Description |
|---|---|
| `--alpha` | ENIGMA alpha (default 0.1) |
| `--tpm-min` | `normExp` gene filter: min inferred TPM (default 0.1) |
| `--min-pct` | `normExp` gene filter: min sample fraction, 0–1 (default 0.01) |
| `--min-samples` | `normExp` gene filter: min sample count floor (default 5) |
| `--cell-type-twas` | run the full cell-type TWAS pipeline (all 12 TWAS steps; default when no step selector is specified) |
| `--step STEP [STEP ...]` | run a subset in pipeline order (space/comma-separated) |
| `--<step>` | single-step flags (e.g. `--inferExp`, `--summarizeTWAS`), combinable across steps |
| `--chromosome` | comma-separated chromosomes (default 1–22) |
| `--cell-type` | explicit space/comma-separated cell-type list; required |
| `--cores` | unified parallel cores/workers across all pipeline steps (default 4) |
| `--seed` | explicit `trainModel` seed; forces serial inner training (`--training-cores 1`) |
| `--training-cores` | inner `trainModel` cores per `(cell_type, chr)` job (defaults from `--cores`) |
| `--ld-dosage-dir` | reuse pre-extracted 1000G dosages, skip `extractLD` extraction |
| `--gwas-id` | trait label (required for `--gwas-manifest` and standalone `summarizeTWAS` without `gwas_run.json`; auto-recovered from `gwas_run.json` when present) |
| `--gwas-summary` | pre-QC'd GWAS summary for `runTWAS`; automatically skips `alignGWAS`/`metaGWAS`/`filterGWAS` when used with `--cell-type-twas` |
| `--skip-gwas-meta` | skip optional `metaGWAS`/`filterGWAS` for a single pre-QC'd study in `--gwas-manifest` |

Environment/tools (defaults match `envs/*.yml` and bundled `tools/`):

| Parameter | Description |
|---|---|
| `--r-env` / `--peer-env` / `--py-env` | conda envs (default `R4.4.3` / `r3.6.3` / `imlatools`) |
| `--metaxcan-dir` | MetaXcan checkout (default `tools/MetaXcan`) |
| `--metal-bin` | METAL binary (default `tools/METAL/metal`) |
| `--bcftools` / `--bcf-plugins` | bcftools executable / plugin dir |

`trainModel` always uses the bundled training core, `script/helpers/gtex_v7_nested_cv_elnet.R`.

#### Pipeline steps

Executed in dependency order:

| Step | What it does |
|---|---|
| `inferExp` | ENIGMA trace-norm deconvolution (`preprocess = "log"`, `beta = 1`, default `--alpha 0.1`) using externally estimated CIBERSORTx cell fractions |
| `normExp` | filter low-expression genes (`TPM > --tpm-min` in at least `max(ceil(--min-pct x N), --min-samples)` samples), followed by per-gene rank-based inverse normal transformation (INT) per cell type |
| `peerCov` | PEER factors + covariates for model training (parallelized across cell types) |
| `trainModel` | nested-CV elastic-net GReX models (`alpha = 0.5`, `±1 Mb` cis-window around TSS, 5-fold outer / 10-fold inner CV; PrediXcan framework [4]; parallelized across cell types x chromosomes and genes) |
| `buildDB` | build `{ct}_models_unfiltered.db` (kept for `buildLD` SNP lookup) and gene-filtered `{ct}_models_filtered_signif.db` (`R^2 > 0.01`, CV `p < 0.05`; whole failed genes removed) |
| `alignGWAS` | align GWAS study/studies to the genotype panel (and write direct TWAS input when meta is skipped) |
| `metaGWAS` | *(optional)* METAL inverse-variance meta-analysis for multi-study GWAS |
| `filterGWAS` | *(optional)* post-meta heterogeneity filtering (`I^2 > 50%` and `P_het < 0.05`, plus discordant-direction removal under `--gwas-filter-policy legacy`) |
| `extractLD` | 1000 Genomes Phase 3 [7] reference dosages for GWAS-ancestry-matched samples aligned to the panel annotation (parallelized across chromosomes) |
| `buildLD` | LD covariance matrices per cell type (parallelized across cell types) |
| `runTWAS` | S-PrediXcan association per cell type (parallelized across cell types) |
| `summarizeTWAS` | per-cell-type Benjamini–Hochberg FDR (`< 0.05`) and Bonferroni (`0.05 / N`, where `N` is the number of modeled genes tested in that cell type) result summary |

`trainModel` dominates total runtime (roughly proportional to cell types x
chromosomes). `--cores` parallelizes both `(cell_type, chromosome)` jobs and
inner gene training, and `--step` / `--chromosome` can also split disjoint
subsets across separate sessions into the same output directory.

`buildDB` accepts only the current 24-column `trainModel` summaries with
explicit `gene_name` and `gene_id`. Old 23-column summaries are rejected; rerun
`trainModel` rather than relying on automatic column repair. The significant-model thresholds
remain `zscore_pval < 0.05` and `rho_avg_squared > 0.01`. No intermediate
`{ct}_models.db` is created. Existing cached databases are not deleted.

#### Outputs

All outputs are organized by stage into subdirectories under `{output-dir}/`:

| Stage | Key output files | Description |
|---|---|---|
| Deconvolution (`inferExp`) | `enigma.cse.trace_alpha_{alpha}.RData`, `myenigma_alpha_{alpha}.RData` | Deconvolved expression array and fitted ENIGMA object |
| Expression & covariates (`normExp`, `peerCov`) | `{ct}_transformed_expression.txt`, `{ct}_covariates.txt`, `{ct}_peer_res.RData` | Filtered + INT expression (`samples x genes`), model covariates, and raw PEER factors |
| Model training (`trainModel`) | `Model_training_{ct}_chr{n}_model_summaries.txt`, `_summary.txt`, `_weights.txt` | Per-chromosome elastic-net model summaries and SNP weights |
| Prediction databases (`buildDB`) | `{ct}_models_unfiltered.db`, `{ct}_models_filtered_signif.db` | SQLite databases (all models for LD covariance and unfiltered TWAS; `R^2 > 0.01`, `CV p < 0.05` filtered models for `runTWAS`) |
| GWAS processing (`alignGWAS`, `metaGWAS`, `filterGWAS`) | `gwas_run.json`, `{gwas_id}_meta1.tbl`, `{gwas_id}_meta_filt.tsv` | Recorded GWAS configuration, METAL meta-analysis output, and filtered GWAS statistics |
| LD reference (`extractLD`, `buildLD`) | `chr{n}_{panel}.txt.gz`, `chr{n}.txt.gz`, `{ct}.txt.gz` | Extracted and panel-aligned 1000G dosages and per-cell-type LD covariances |
| TWAS (`runTWAS`) | `{ct}.csv`, `{ct}.log` | Per-cell-type S-PrediXcan associations and logs |
| Summary (`summarizeTWAS`) | `allcelltype_result.csv`, `Bonfsig_allcelltype_result.csv`, `FDRsig_allcelltype_result.csv`, `BonFDRsig_allcelltype_result.csv` | Combined TWAS summary across cell types with FDR and Bonferroni significance tables |

`{ct}` = cell type, `{n}` = chromosome, `{alpha}` = the `--alpha` value,
`{panel}` = `--ld-panel-id`.

### 2. Cell-type-resolved perturbagen prioritization

This module is run separately with `medicell.py lincs` (or `medicell.py --lincs`).
It uses the cell-type-resolved TWAS results and cell-type expression profiles
to identify the cell types in which each perturbagen, whether a compound or a
genetic perturbation, is most likely to act. LINCS L1000 perturbation signatures
are tested for enrichment with `fgsea`, and the MediCell scoring algorithm
(step 3) then assigns each enriched perturbagen a score in every cell type:

1. **`prepLincs`**: Splits TWAS summary
   statistics by z-score sign (`pos`: `zscore > 0`, `neg`: `zscore < 0`) and
   prepares a gene-symbol x cell-type expression matrix: pass `--exp-matrix` to
   supply an external matrix (such as cell-type-aggregated single-cell
   expression profiles), or omit it to average `inferExp` ENIGMA expression
   across samples per cell type.
2. **`enrichLincs`**: Tests FDR-significant directional TWAS genes
   (`--twas-padj-cutoff 0.05`, `minSize = 10`, `maxSize = 500`) for enrichment
   with `fgsea` [10] against `data/ref/lincs/LINCS_PRL_top250_human.gmt` (or a
   custom `--lincs-gmt`). In the default GMT, LINCS L1000 Phase I/II level 5
   moderated Z-score (MODZ) signatures [8, 9] are consolidated per perturbagen
   across cell lines, concentrations, and exposure durations using the Prototype
   Ranked List (PRL) method (Spearman's footrule distance, Kruskal's algorithm,
   and Borda rank aggregation [11–13]), retaining the top and bottom 250 genes.
   Hits are annotated with L1000 Phase 1/2 perturbation metadata (`GSE92742` and
   `GSE70138` in `data/ref/lincs/`) and filtered by NES direction and
   significance (default `NES < 0`; the manuscript retained FDR-adjusted
   P-value `< 0.05` via `--lincs-sig-col padj --lincs-sig-cutoff 0.05`, whereas
   the CLI default is `--lincs-sig-col pval`).
3. **`scoreLincs`**: Extracts leading-edge genes and per-cell-type TWAS
   z-scores for the selected perturbagens, standardizes expression across cell
   types (`expZscore`), and applies the MediCell scoring algorithm below to
   produce a perturbagen x cell-type score matrix.

#### Scoring algorithm

For each leading-edge gene $g$ in cell type $c$, the magnitude of its genetic
association is quantified as the absolute cell-type-resolved TWAS Z-score:

$$\beta_{(g,c)} = \lvert Z_{(g,c)}^{\mathrm{TWAS}} \rvert$$

The relative expression specificity of gene $g$ in cell type $c$ is standardized
across all cell types within the tissue compartment:

$$Z_{(g,c)}^{\mathrm{expr}} = \frac{E_{(g,c)} - \mu_{(g)}}{\sigma_{(g)}}$$

where $E_{(g,c)}$ is the expression level of gene $g$ in cell type $c$, and
$\mu_{(g)}$ and $\sigma_{(g)}$ are the mean and standard deviation of its
expression across all cell types in that compartment. For each perturbagen $j$,
its cell-type-resolved score in cell type $c$ sums the product across its
leading-edge genes $\mathrm{LE}_j$:

$$S_{(j,c)} = \sum_{g \in \mathrm{LE}_j} \left[\beta_{(g,c)} \times Z_{(g,c)}^{\mathrm{expr}}\right]$$

When multiple significant leading-edge gene sets are identified for the same
perturbagen within a tissue compartment, contributions across all corresponding
gene sets are aggregated. For visualization in the manuscript (up to 50
perturbagens per compartment), entries with Broad Institute identifiers
(`BRD-*`) and consensus shRNA control signatures (`trt_sh.css`) are excluded
(`--exclude-pert-pattern "^BRD-|trt_sh\.css"`), and remaining hits are
ranked in ascending order of nominal GSEA P-value (`--lincs-rank-by pval`,
`--top-n 50`).

The `R4.4.3` environment defined in `envs/R4.4.3.yml` includes `fgsea`,
`dplyr`, `tidyr`, `data.table`, and `readxl` (for `.xlsx` inputs) required by
the LINCS perturbagen prioritization module, used by default (or override
via `--lincs-env <env>`). Large
GMT files (`data/ref/lincs/*.gmt`, >100 MB) are excluded from Git tracking; stage
them locally under `data/ref/lincs/` or pass `--lincs-gmt`.

#### Quick start

```bash
# 1) Continue from an existing TWAS output directory (reuses inferExp ENIGMA + summarizeTWAS outputs)
python3 medicell.py lincs \
    --output-dir run_out \
    --gene-pos path/to/gene_pos_grch37.82.csv \
    --label cohort --direction both

# 2) Run standalone from an external TWAS table (CSV/TSV/XLSX) + expression matrix
python3 medicell.py lincs \
    --output-dir lincs_out \
    --twas-file path/to/twas.xlsx --twas-sheet eGFR_pbmc_neg \
    --exp-matrix path/to/exp_matrix.csv \
    --trait eGFR --label pbmc --direction neg

# 3) Run with custom TWAS column names and a custom GMT (skipping Broad pert_info)
python3 medicell.py lincs \
    --output-dir lincs_out \
    --twas-file custom_twas.csv \
    --twas-gene-col Symbol --twas-celltype-col CellType \
    --twas-zscore-col Zscore --twas-padj-col FDR \
    --exp-matrix custom_exp.csv \
    --lincs-gmt custom.gmt \
    --lincs-pert-phase1 "" --lincs-pert-phase2 "" \
    --trait MyTrait --label MyCohort --direction pos

# 4) Score directly from a pre-computed LINCS enrichment CSV (skip enrichLincs)
python3 medicell.py lincs \
    --output-dir lincs_out \
    --twas-file path/to/twas.csv --exp-matrix path/to/exp_matrix.csv \
    --lincs-sig-csv path/to/LINCS_sig.csv \
    --trait MyTrait --label MyCohort --direction pos
```

#### Key options (`python3 medicell.py lincs --help`)

| Option | Default | Description |
|---|---|---|
| `--output-dir` | required | Output root (may reuse an existing TWAS `--output-dir` to read its ENIGMA deconvolution and TWAS summary outputs). |
| `--cores` | `4` | Unified parallel worker/core budget across all steps (`--training-cores` / `--lincs-cores` still work as overrides). |
| `--step` / `--<step>` | `prepLincs,enrichLincs,scoreLincs` | Steps to run (defaults to `prepLincs,scoreLincs` with `--lincs-sig-csv`). |
| `--trait` | auto / `trait` | Output trait tag; auto-reads `gwas_id` from the recorded GWAS metadata in `--output-dir` if present. |
| `--label` / `--tissue` | `cohort` | Cohort/compartment label used in output file names (no tissue presets). |
| `--direction` | `pos` | TWAS z-score direction: `pos` (`>0`), `neg` (`<0`), or `both`. |
| `--cell-type` | all | Optional comma/space-separated subset of cell types (`scoreLincs` requires `>= 2`). |
| `--twas-file` | from TWAS summary | TWAS summary table (defaults to `allcelltype_result.csv` or `FDRsig_allcelltype_result.csv` in `--output-dir`; supports `.csv`, `.tsv`, `.txt`, or `.xlsx` with `--twas-sheet`). |
| `--twas-gene-col`, `--twas-zscore-col`, `--twas-padj-col`, `--twas-celltype-col` | auto-detect | Explicit column names if your TWAS table uses non-standard headers. |
| `--twas-padj-cutoff`, `--twas-zscore-cutoff` | `0.05`, `0.25` | Adjusted P-value upper bound and minimum `\|z-score\|` filter applied before `fgsea`. |
| `--exp-matrix` | from `inferExp` | Pre-built gene-symbol x cell-type CSV (rows = genes, columns = cell types). |
| `--enigma-rdata` | from `--output-dir` | Explicit `inferExp` ENIGMA RData path when reusing deconvolution output without `--exp-matrix`. |
| `--lincs-gmt` | `data/ref/lincs/LINCS_PRL_top250_human.gmt` | Perturbation/gene-set GMT file (`--lincs-pert-phase1/2 ""` disables extra annotation). |
| `--lincs-min-size`, `--lincs-max-size` | `10`, `500` | Gene-set size bounds (`minSize` and `maxSize`) passed to `fgsea`. |
| `--lincs-sig-col`, `--lincs-sig-cutoff`, `--lincs-nes-filter` | `pval`, `0.05`, `neg` | Significance filter (`pval` or `padj`) and NES direction (`neg`, `pos`, `all`); manuscript used `padj`, `0.05`, `neg` for FDR `< 0.05` and `NES < 0`. |
| `--top-n`, `--lincs-rank-by`, `--exclude-pert-pattern` | `50`, `pval`, `^BRD-\|trt_sh\.css` | Top perturbations kept in `scoreLincs` (matches manuscript display filtering); pass `--exclude-pert-pattern ""` to keep all. |

#### LINCS outputs

Outputs are organized by stage under `<output-dir>/`:

| Stage | Key output files | Description |
|---|---|---|
| Prepared inputs (`prepLincs`) | `{trait}_{label}_{dir}.csv`, `{trait}_{label}_twas_all.tsv`, `{label}_exp_matrix.csv` | Directional TWAS subset for `fgsea`, normalized `Gene`/`CellType`/`Zscore` table, and gene x cell-type expression matrix |
| Perturbation enrichment (`enrichLincs`) | `LINCS_all_{trait}_{label}_{dir}.csv`, `LINCS_sig_{trait}_{label}_{dir}.csv` | All `fgsea`-tested perturbations and filtered LINCS hits |
| Perturbagen scoring (`scoreLincs`) | `{label}_{trait}_{dir}.SpeciGenes.txt`, `.LeadingGenesPool.txt`, `.LeadingGenesDrugPairs.txt`, `.twas_zscore.txt`, `.drug_celltype_score.RData`, `.drug_celltype_score.csv` | Top perturbagen leading-edge gene sets, extracted TWAS z-scores, and final perturbagen x cell-type score matrix |

## Testing

The repository includes test scripts under `test/`, but does not distribute
biological test data. The full smoke suite requires a separately provisioned,
authorized chromosome 10 fixture under the ignored `test/data/` directory.
Its expected layout is documented in `test/README.md`. The focused runtime/LD
tests generate their own synthetic inputs and do not require that private
fixture (installed runtimes and bcftools are still required).

### Running the full test suite

Ensure the three conda environments (`R4.4.3`, `r3.6.3`, `imlatools`) and
separately provided `tools/` and authorized `test/data/` fixture are available,
then run from the repository root:

```bash
bash test/run_full.sh
```

`test/run_full.sh` creates a temporary output directory (`test/results/full.XXXXXX`)
and runs two stages sequentially:

1. **Cell-type TWAS**: runs `python3 -u medicell.py --cell-type-twas`
   in single-core mode (`--cores 1 --training-cores 1`) on `CD4T,B` and
   chromosome `10`, then validates all outputs with `test/check_results.py`
   (`test/data/manifest.json` SHA-256 checksums, all 12 pipeline steps, SQLite
   models, LD covariances, S-PrediXcan outputs, and TWAS summary tables).
2. **LINCS prioritization**: invokes `bash test/run_lincs.sh <twas_out_dir>`
   and validates outputs with `test/check_lincs_results.py` (standalone
   directional `prepLincs -> enrichLincs -> scoreLincs` score symmetry,
   single-cell-type rejection, and—when `data/ref/lincs/` is unpacked—Broad
   `LINCS_PRL_top250_human.gmt` annotation/scoring and the full TWAS-to-LINCS
   handoff).

### Running LINCS tests standalone

To verify only the LINCS workflow without running the TWAS pipeline:

```bash
bash test/run_lincs.sh
```

Without `data/ref/lincs/` unpacked, standalone mode still exercises the
self-contained synthetic GMT fixture and single-cell-type error guard; with
`data/ref/lincs/` present, it additionally tests Broad GMT enrichment and
Phase 1/2 perturbation annotation. Passing an existing TWAS output directory as
an argument (`bash test/run_lincs.sh <twas_out_dir>`) also runs the end-to-end
handoff check.

## Scope and citation

This repository provides the core MediCell computational workflow:
cell-type-resolved TWAS (`medicell.py --cell-type-twas`) and cell-type-resolved
perturbagen prioritization (`medicell.py lincs`). Study-specific downstream
analyses reported in the manuscript—such as multivariate adaptive shrinkage
(`mashr`), DAVID Gene Ontology enrichment, and external benchmarking against
scPrediXcan—are outside `medicell.py`.

If you use MediCell in your research, please cite:

> *MediCell: Dissecting how genetic variants influence disease through cell-type-dependent gene regulation* (manuscript submitted).

## References

1. Newman AM, Steen CB, Liu CL, et al. Determining cell type abundance and expression from bulk tissues with digital cytometry (CIBERSORTx). Nature Biotechnology 2019;37(7):773-782. doi:10.1038/s41587-019-0114-2
2. Wang W, Zhou X, Wang J, et al. Approximate estimation of cell-type resolution transcriptome in bulk tissue through matrix completion (ENIGMA). Briefings in Bioinformatics 2023;24(5):bbad273. doi:10.1093/bib/bbad273. Software: https://github.com/WWXkenmo/ENIGMA
3. Stegle O, Parts L, Piipari M, Winn J, Durbin R. Using probabilistic estimation of expression residuals (PEER) to obtain increased power and interpretability of gene expression analyses. Nature Protocols 2012;7(3):500-507. doi:10.1038/nprot.2011.457. Software: https://github.com/PMBio/peer
4. Gamazon ER, Wheeler HE, Shah KP, et al. A gene-based association method for mapping traits using reference transcriptome data (PrediXcan). Nature Genetics 2015;47(9):1091-1098. doi:10.1038/ng.3367
5. Barbeira AN, Dickinson SP, Bonazzola R, et al. Exploring the phenotypic consequences of tissue specific gene expression variation inferred from GWAS summary statistics (S-PrediXcan / MetaXcan). Nature Communications 2018;9(1):1825. doi:10.1038/s41467-018-03621-1. Software: https://github.com/hakyimlab/MetaXcan
6. Willer CJ, Li Y, Abecasis GR. METAL: fast and efficient meta-analysis of genomewide association scans. Bioinformatics 2010;26(17):2190-2191. doi:10.1093/bioinformatics/btq340. Software: https://github.com/statgen/METAL
7. The 1000 Genomes Project Consortium, Auton A, Brooks LD, et al. A global reference for human genetic variation. Nature 2015;526(7571):68-74. doi:10.1038/nature15393
8. Subramanian A, Narayan R, Corsello SM, et al. A next generation connectivity map: L1000 platform and the first 1,000,000 profiles. Cell 2017;171(6):1437-1452.e17. doi:10.1016/j.cell.2017.10.049. Data: GSE92742 and GSE70138
9. Keenan AB, Jenkins SL, Jagodnik KM, et al. The Library of Integrated Network-based Cellular Signatures NIH program: system-level cataloging of human cells response to perturbations. Cell Systems 2018;6(1):13-24. doi:10.1016/j.cels.2017.11.001. Portal: https://www.lincsproject.org/
10. Korotkevich G, Sukhov V, Budin N, Shpak B, Artyomov MN, Sergushichev A. Fast gene set enrichment analysis (fgsea). bioRxiv 2016:060012. doi:10.1101/060012. Software: https://bioconductor.org/packages/fgsea/
11. Iorio F, Bosotti R, Scacheri E, et al. Discovery of drug mode of action and drug repositioning from transcriptional responses. Proceedings of the National Academy of Sciences 2010;107(33):14621-14626. doi:10.1073/pnas.1000138107
12. Diaconis P, Graham RL. Spearman's footrule as a measure of disarray. Journal of the Royal Statistical Society Series B 1977;39(2):262-268. doi:10.1111/j.2517-6161.1977.tb01624.x
13. Lin S. Space oriented rank-based data integration. Statistical Applications in Genetics and Molecular Biology 2010;9(1):Article 20. doi:10.2202/1544-6115.1534
