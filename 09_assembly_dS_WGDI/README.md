# Synonymous divergence between assemblies (Supplementary Fig. 10)

FC vs icTriCast1.1: collinear 1:1 autosomal pairs (WGDI 0.71) and best-hit Y pairs (identity >= 80%, coverage >= 70%); Ks = YN00.

| Step | File | Content |
|---|---|---|
| 1 | `01_wgdi_inputs.ipynb` | WGDI inputs (gene sets, longest isoforms; cluster) |
| 2 | `02_wgdi.sh` | DIAMOND 2.1.10 (both directions) + WGDI 0.71: -d, -icl (collinearity), -ks (MAFFT 7.525 / PAL2NAL 14.1 / yn00 PAML 4.10.7), -bi, -kp, -pf, -c. |
| 3 | `03_ks_suppfig10.ipynb` | Ks of 1:1 pairs and Supplementary Fig. 10 |

Helper / original files (`lib/`): `run_wgdi.sh`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`01_wgdi_inputs.ipynb`](01_wgdi_inputs.ipynb), [`03_ks_suppfig10.ipynb`](03_ks_suppfig10.ipynb).

### Figures

**Y_besthit_ks**

![Y_besthit_ks](figures/Y_besthit_ks.png)

**ds_boxplot_1to1**

![ds_boxplot_1to1](figures/ds_boxplot_1to1.png)

**ks_distributions**

![ks_distributions](figures/ks_distributions.png)

### Tables

- [`blocks_A.tsv`](tables/blocks_A.tsv)
- [`blocks_Y.tsv`](tables/blocks_Y.tsv)
- [`pairs_Y_1to1.tsv`](tables/pairs_Y_1to1.tsv)
- [`pairs_Y_besthit_1to1.tsv`](tables/pairs_Y_besthit_1to1.tsv)
- [`pairs_Y_collinear_1to1.tsv`](tables/pairs_Y_collinear_1to1.tsv)
