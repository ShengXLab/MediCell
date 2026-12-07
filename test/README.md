# MediCell End-to-End Test

This directory contains automated verification scripts for the full MediCell
workflow (`M01`–`M08` TWAS plus `L01`–`L03` LINCS), not biological datasets.
Real test fixtures and their historical Git versions are excluded from this
source-only branch. Provision any authorized private chromosome 10 fixture
locally under `test/data/`; biological fixture files remain ignored and must
not be committed. The non-biological `test/data/gwas_manifest.tsv` configuration
is retained; it names expected GWAS inputs but includes no GWAS records or
participant data.
The runtime/LD focused tests and standalone synthetic LINCS fixture do not
require those private inputs, but do require their installed software runtimes.

## Full smoke command (private fixture required)

```bash
bash test/run_full.sh
```

`test/run_full.sh` runs in single-core mode (`--cores 1 --training-cores 1`) on
chromosome 10 across two target cell types (`CD4T,B`), verifies all TWAS
outputs via `test/check_results.py`, and then invokes `test/run_lincs.sh` to
verify the LINCS workflow (including the `M01` + `M08` -> `L01`–`L03` handoff
when `data/ref/lincs/` is unpacked).

## Focused runtime and LD regression checks

```bash
bash setup.sh --check-only
conda run -n imlatools python -I -B test/test_runtime_setup.py
conda run -n imlatools python -I -B test/test_ld_populations.py
```

The runtime test covers the installation entry point, R-library isolation,
and rejection of an empty package library in both R runtimes. It also launches
real R 4.4.3/R 3.6.3 with incompatible library variables and failing startup
profiles, through both Conda and `--env-base`, directly and inside Bash. `setup.sh --check-only` additionally tests installed ENIGMA APIs and
a native PEER fit. To exercise the source-build path even when packages are
already installed, use `bash setup.sh --skip-env-create --reinstall` (optionally
with `--enigma-src` and `--peer-src` for offline pinned sources).

The LD test uses synthetic panels and a four-sample VCF: population unions and
order, invalid/ambiguous selectors, label reuse, custom-list/cached-input
compatibility, and real bcftools extraction with pre-subset AF and collision
protection. Run it in `imlatools` so the bcftools test is not skipped. The
full smoke test retains its explicit custom sample-list workflow.

The final small-data TWAS-to-LINCS handoff can fail when the selected
direction retains only one overlapping cell type. The existing cross-cell-type
scoring guard then reports `requires at least 2 overlapping cell types`;
this has also occurred before the runtime/LD changes. Do not remove that guard
to make a smoke test pass. Report the full-suite result separately from the
focused tests and the 12-step TWAS check.

## Expected private chromosome 10 fixture layout (not included)

| Item | Summary |
|---|---|
| Discovery cohort | 50 randomly sampled samples (`seed=2026`), anonymized as `S001`–`S050` |
| Bulk and ENIGMA reference | 150 genes; 6 reference cell types (`Mono,NK,CD4T,B,CD8T,DC`) |
| Known covariates | Sex, age, and 10 genotype principal components |
| PEER | Two factors estimated and retained (`--peer-nk 2 --peer-keep 2`) |
| Target cell types & chromosome | `CD4T,B`, chromosome 10 (`--chromosomes 10`) |
| Target genes | 14 protein-coding `chr10` genes (`C10orf128`, `PPA1`, `MGMT`, `AKR1C2`, `C10orf32`, `ADARB2`, `GDI2`, `STOX1`, `ACTA2`, `VCL`, `CCSER2`, `GSTO1`, `NEBL`, `DPYSL4`) |
| Genotypes | 197 non-palindromic `chr10` SNPs |
| GWAS | Two-study GRCh37 `beta_se` manifest (`bentham`, `jiang`, 197 SNPs each) |
| LD reference | 30 randomly sampled 1000 Genomes samples (15 EUR + 15 EAS, `seed=2026`) |
| Training seed / cores | `42` / `1` |
| Input directory size | ~250 KiB (`manifest.json` stores file SHA-256 checksums) |

## Verification checks

- `test/check_results.py` validates `test/data/manifest.json` SHA-256 checksums,
  execution of all 12 pipeline steps (`inferExp` through `summarizeTWAS`),
  non-empty `CD4T` and `B` SQLite databases (`unfiltered`), finite LD
  covariances, non-empty `chr10` TWAS results, and `M08_summary/` tables.
- `test/check_lincs_results.py` checks standalone directional `prepLincs ->
  enrichLincs -> scoreLincs` score symmetry, Broad `LINCS_PRL_top250_human.gmt`
  annotation/scoring (when `data/ref/lincs/` is present), single-cell-type
  rejection, and the full 3-step `M01` + `M08` -> `L01`–`L03` handoff yielding
  a populated `CD4T`/`B` drug-scoring matrix.

These small fixtures are intended purely as an executable software smoke test,
not for biological association inference.
