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

**gc_bias**

![gc_bias](figures/gc_bias.png)

**gc_overview_det80**

![gc_overview_det80](figures/gc_overview_det80.png)

**gc_panels_det80**

![gc_panels_det80](figures/gc_panels_det80.png)

**maf_border_to_arm**

![maf_border_to_arm](figures/maf_border_to_arm.png)

**mutation_null**

![mutation_null](figures/mutation_null.png)

**mutation_null_conservative**

![mutation_null_conservative](figures/mutation_null_conservative.png)

**mutation_null_conservative_1x**

![mutation_null_conservative_1x](figures/mutation_null_conservative_1x.png)

### Tables

- [`ALL140_pairs.tsv`](tables/ALL140_pairs.tsv)
- [`ALL140_single_switch_junctions.tsv`](tables/ALL140_single_switch_junctions.tsv)
- [`ALL140_single_switch_reads.tsv`](tables/ALL140_single_switch_reads.tsv)
- [`ALL140_tracts.tsv`](tables/ALL140_tracts.tsv)
- [`GA_pairs.tsv`](tables/GA_pairs.tsv)
- [`GA_single_switch_junctions.tsv`](tables/GA_single_switch_junctions.tsv)
- [`GA_single_switch_reads.tsv`](tables/GA_single_switch_reads.tsv)
- [`GA_tracts.tsv`](tables/GA_tracts.tsv)
- [`border_homology_summary.tsv`](tables/border_homology_summary.tsv)
- [`border_homology_windows.tsv`](tables/border_homology_windows.tsv)
- [`border_snvs.tsv`](tables/border_snvs.tsv)
- [`collapsed_reads_per_kb.tsv`](tables/collapsed_reads_per_kb.tsv)
- [`conservative_null_summary.tsv`](tables/conservative_null_summary.tsv)
- [`gc_bias_sites_det60.tsv`](tables/gc_bias_sites_det60.tsv)
- [`gc_bias_sites_det80.tsv`](tables/gc_bias_sites_det80.tsv)
- [`gc_bias_summary.tsv`](tables/gc_bias_summary.tsv)
- [`gc_density_bar_det80_w20kb.tsv`](tables/gc_density_bar_det80_w20kb.tsv)
- [`gc_density_windows_det80_w20kb_perkb.tsv`](tables/gc_density_windows_det80_w20kb_perkb.tsv)
- [`gc_tracts_det80.tsv`](tables/gc_tracts_det80.tsv)
- [`maf_border_to_arm_sites.tsv`](tables/maf_border_to_arm_sites.tsv)
- [`maf_border_to_arm_summary.tsv`](tables/maf_border_to_arm_summary.tsv)
- [`maf_border_to_arm_windows20kb.tsv`](tables/maf_border_to_arm_windows20kb.tsv)
- [`marker_sites.tsv`](tables/marker_sites.tsv)
- [`mutation_candidates.tsv`](tables/mutation_candidates.tsv)
- [`mutation_spectrum.tsv`](tables/mutation_spectrum.tsv)
- [`null_summary.tsv`](tables/null_summary.tsv)
- [`read_classes.tsv`](tables/read_classes.tsv)
- [`site_flags.tsv`](tables/site_flags.tsv)
- [`window_mask_10kb.tsv`](tables/window_mask_10kb.tsv)
- [`window_mask_1kb.tsv`](tables/window_mask_1kb.tsv)
- [`window_mask_2kb.tsv`](tables/window_mask_2kb.tsv)
- [`window_mask_5kb.tsv`](tables/window_mask_5kb.tsv)
- [`window_mask_size_comparison.tsv`](tables/window_mask_size_comparison.tsv)
- [`zone_summary.tsv`](tables/zone_summary.tsv)
