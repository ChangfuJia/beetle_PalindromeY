# Gene conversion between the palindrome arms (Fig. 3; Supplementary Figs 13-16; Tables S10-S12)

Collapsed reference (no left arm / left border), per-pool and merged mapping, freebayes, analysable-window mask, ASVs, read linkage / detectability / tracts,
figures, the point-mutation null model and the GC-bias test.

| Step | File | Content |
|---|---|---|
| 1 | `01_collapsed_reference_mapping.sh` | Y_noLeftArmBorder = complete Y from 1,655,000 (+ unplaced Y unitigs); new = complete - 1,655,000. minimap2 2.31 map-hifi per pool (cleaned reads with |
| 2 | `02_freebayes_collapsed.sh` | freebayes 1.3.2 (10-kb chunks in the original run) for FC and ALL140 over the right border + arm (new 1,990,000-3,689,732); bcftools 1.23.1 norm. |
| 3 | `03_analysable_windows.ipynb` | Analysable 1-kb windows (collinear >= 80%; depth ratio 1.6-2.4) |
| 4 | `04_ASVs_suppfig13.ipynb` | ASVs (MAF 0.40-0.50 in FC and the 140 males) and Supplementary Fig. 13 |
| 5 | `05_linkage_detectability_tracts.ipynb` | Read linkage, detectability and putative tracts (merged 140 males) |
| 6 | `06_fig3_suppfig14_15.ipynb` | Fig. 3c-d and Supplementary Figs 14-15 |
| 7 | `07_null_model_suppfig16.ipynb` | Point-mutation null model and Supplementary Fig. 16 |
| 8 | `08_gc_bias.ipynb` | GC-biased conversion test on the converted sites |

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`03_analysable_windows.ipynb`](03_analysable_windows.ipynb), [`04_ASVs_suppfig13.ipynb`](04_ASVs_suppfig13.ipynb), [`05_linkage_detectability_tracts.ipynb`](05_linkage_detectability_tracts.ipynb), [`06_fig3_suppfig14_15.ipynb`](06_fig3_suppfig14_15.ipynb), [`07_null_model_suppfig16.ipynb`](07_null_model_suppfig16.ipynb), [`08_gc_bias.ipynb`](08_gc_bias.ipynb).

### Figures

**gc_allele_bars_det80**

![gc_allele_bars_det80](figures/gc_allele_bars_det80.png)

**gc_overview_det80**

![gc_overview_det80](figures/gc_overview_det80.png)

**gc_panels_det80**

![gc_panels_det80](figures/gc_panels_det80.png)

**maf_border_to_arm**

![maf_border_to_arm](figures/maf_border_to_arm.png)

**mutation_null_conservative_1x**

![mutation_null_conservative_1x](figures/mutation_null_conservative_1x.png)

### Tables

- [`ALL140_pairs.tsv`](tables/ALL140_pairs.tsv)
- [`conservative_null_summary.tsv`](tables/conservative_null_summary.tsv)
- [`gc_density_bar_det80_w20kb.tsv`](tables/gc_density_bar_det80_w20kb.tsv)
- [`gc_density_windows_det80_w20kb_perkb.tsv`](tables/gc_density_windows_det80_w20kb_perkb.tsv)
- [`maf_border_to_arm_sites.tsv`](tables/maf_border_to_arm_sites.tsv)
- [`marker_sites.tsv`](tables/marker_sites.tsv)
- [`window_mask_1kb.tsv`](tables/window_mask_1kb.tsv)
