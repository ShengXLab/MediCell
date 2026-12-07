# MediCell Reference Databases (`data/ref/`)

The Git checkout does not include reference database payloads. The original
public LINCS archive is described in the [distribution asset index](../../release/README.md),
including its SHA-256 checksum and historical packaging notes. Obtain it
separately and place the contents under `MediCell/data/ref/`; private cohort
inputs and trained models must not be added here.

If an authorized `medicell-ref-data.tar.gz` archive was supplied separately,
the expected extraction command is:

```bash
tar xzf medicell-ref-data.tar.gz -C /path/to/MediCell/data
```

Expected contents after extraction:

- `data/ref/lincs/`:
  - `LINCS_PRL_top250_human.gmt`
  - `LINCS_PRL_top250.gmt`
  - `GSE92742_Broad_LINCS_pert_info.txt.gz`
  - `GSE70138_Broad_LINCS_pert_info_2017-03-06.txt.gz`
