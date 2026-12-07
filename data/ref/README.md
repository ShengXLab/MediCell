# MediCell Reference Databases (`data/ref/`)

This source-only repository includes no reference databases or reference
release archive. Obtain the required LINCS reference assets separately through
authorized sources and place them under `MediCell/data/ref/`.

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
