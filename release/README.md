# Distribution archives

The original distribution files are kept separately from ordinary Git blobs.
This index and `SHA256SUMS` describe the existing archives; neither file means
that GitHub Release attachments have already been uploaded. The reference
archive is larger than GitHub's 100 MiB regular-Git-file limit and belongs in
Release assets, not normal Git history.

| Archive | Bytes | Contents |
|---|---:|---|
| `medicell-software.tar.gz` | 1,458,612 | Historical pipeline code, environment YAMLs, METAL, MetaXcan, and bundled ENIGMA/PEER libraries |
| `medicell-ref-data.tar.gz` | 158,148,261 | Public LINCS GMT libraries and GSE92742/GSE70138 perturbation annotations |

The existing archives date from 2026-11-17 and are preserved byte-for-byte;
they were not rebuilt during repository restoration. Their pipeline source
predates later environment/LD fixes. Do not extract the historical software
archive over a current checkout. Use the current Git code and `setup.sh`;
extract only the required METAL/MetaXcan tools from the old software archive.
The bundled R libraries are historical copies, not a substitute for the current
installer checks. Third-party components retain their own licenses; in
particular the bundled PEER metadata specifies CC BY-NC-SA 3.0.

## Integrity and extraction

Download or obtain the two authorized archives into this directory, then from
the repository root run:

```bash
(cd release && sha256sum -c SHA256SUMS)
tar xzf release/medicell-software.tar.gz --strip-components=1 -C . MediCell/tools/METAL MediCell/tools/MetaXcan
tar xzf release/medicell-ref-data.tar.gz -C data
bash setup.sh
```

The software archive has 178 regular members and the reference archive has six.
No biological test fixtures, trained cohort models, or original Git-history
backup are part of these archives. Archive membership and text/reference
formats were inspected; the archived binaries were not rebuilt or certified
as a fresh portable runtime.

The reference archive's legacy README mentions `LINCS_20260917.R`, but that
example script is not present in the original archive. The maintained LINCS
entrypoints are `script/L01_lincs_prepare.R`, `script/L02_lincs_enrichment.R`,
and `script/L03_lincs_drug_score.sh`.

Private cohort inputs, expression/genotype fixtures, trained models and history
backups must not be added to distribution assets.
