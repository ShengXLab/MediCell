# Analysis Workflow Pipeline

The cell-type TWAS workflow is summarized in seven stages. These are overview
stages, not the number of individual driver steps. Genotype quality control and
CIBERSORTx cell-fraction estimation are external preprocessing steps.

The [workflow diagram](docs/workflow.png) also shows the optional downstream
LINCS-based perturbagen prioritization module. Biological inputs and private test fixtures are not
included in this repository.

## 1. Cell proportion estimation and cell-type-specific expression deconvolution

Prepare CIBERSORTx inputs following its official guidelines. We suggest using
cell-type marker genes identified with Seurat's FindMarkers function when
building the signature reference panel. Supply the resulting cell fractions
to ENIGMA; normalize the single-cell reference and bulk expression to TPM.

- `script/M01_ENIGMA.R` (driver step `inferExp`) performs ENIGMA deconvolution.
- `script/M02_DataProcess_exp_fordb.R` (driver step `normExp`) filters lowly
  expressed genes and applies the inverse-normal transform.
- Protein-coding gene selection, if required, must be performed separately;
  `normExp` does not automatically perform that selection.

## 2. Genotype preprocessing

Perform quality control and filtering on genotypes matched to the bulk RNA-seq
samples, then prepare genotype dosages and SNP/gene annotations. This is
external preprocessing, not an additional `medicell.py` driver step.

## 3. Covariate selection

Use `script/M02_DataProcess_covariance_for_db.R` (driver step `peerCov`) to
estimate PEER factors and combine them with supplied sample covariates.

## 4. TWAS model training and weight databases

Use `script/M03_ModelTraining.R` (driver step `trainModel`, with
`script/helpers/gtex_v7_nested_cv_elnet.R`) to train elastic-net GReX models.
Then use `script/M04_Makedb.R` (driver step `buildDB`) to create the SQLite
weight databases for S-PrediXcan.

## 5. LD covariance preparation from an ancestry-matched 1000 Genomes reference

Use `script/M06_LD.sh` (driver step `extractLD`) for reference dosage extraction
or alignment, and `script/M06_Makeld.sh` (driver step `buildLD`) for the SNP
dosage covariance matrices used by S-PrediXcan. These are LD covariance
matrices, not LD scores or sample covariates.

For VCF extraction, select populations explicitly with a 1000 Genomes panel,
or provide a custom reference sample list. Reusing already extracted dosage
files does not newly filter them by population.

## 6. S-PrediXcan analysis

Use `script/M05_DataProcess_GWAS_align4METAL.R` (driver step `alignGWAS`) for
GWAS allele harmonization. Multi-study inputs can use
`script/M05_DataProcess_GWAS_metal.sh` (driver step `metaGWAS`) and
`script/M05_DataProcess_GWAS_metal_filter.R` (driver step `filterGWAS`) for
meta-analysis and filtering as needed; already prepared single-study inputs
do not require meta-analysis.

Run `script/M07_TWAS.sh` (driver step `runTWAS`) for S-PrediXcan association
with the cell-type weight databases and LD covariance matrices.

## 7. Downstream statistical analysis

Use `script/M08_ResultStatistic.R` (driver step `summarizeTWAS`) to summarize
TWAS associations and multiple-testing results.

Optional LINCS-based perturbagen prioritization is available through
`medicell.py lincs`; see [README.md](README.md) for its inputs and commands.
