# Structural regions of the Y (Fig. 1a, 1f; Fig. 2a, 2c; Supplementary Figs 4, 11)

Self-alignment (arm / spacer edges), arm-to-arm identity and the high / low-similarity boundary, ModDotPlot self-identity and the border / middle spacer split,
the Fig. 1 overview, half-vs-half synteny and identity violins, border-spacer collinearity, and SNP MAFs of the FC pool and the public male.

| Step | File | Content |
|---|---|---|
| 1 | `01_self_alignment.sh` | Chain-only self-alignment (no base-level alignment). Hits >= 2 kb (either strand) counted in 1-kb bins; density jumps from ~0 to > 100 per kb at the |
| 2 | `02_arm_and_half_alignments.sh` | minimap2 2.31. Arm-to-arm (high / low boundary; asm5 rerun gave the same boundary) and left half vs right half (Fig. 2a / 2c). |
| 3 | `03_moddotplot.sh` | ModDotPlot 1.0.0 static, 1-kb windows (defaults k = 21, modimizer sketch 1000, delta 0.5). -id 95 = Fig. 1f / border spacers; -id 70 = identity density. |
| 4 | `04_public_male_snps.sh` | Public male HiFi (SRR20818908, icTriCast1 / GA2): download, map to FC_noY + one-arm Y, freebayes 1.3.2, bcftools norm (Supplementary Fig. 4d). |
| 5 | `05_fig1_overview.ipynb` | Fig. 1 - Y overview |
| 6 | `06_strata_boundary_suppfig4.ipynb` | High / low-similarity boundary and Supplementary Fig. 4 |
| 7 | `07_fig2a_c_half_synteny.ipynb` | Fig. 2a and 2c - arm-to-arm synteny and identity by region |
| 8 | `08_border_spacers_suppfig11.ipynb` | Border / middle spacer split and Supplementary Fig. 11 |

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`05_fig1_overview.ipynb`](05_fig1_overview.ipynb), [`06_strata_boundary_suppfig4.ipynb`](06_strata_boundary_suppfig4.ipynb), [`07_fig2a_c_half_synteny.ipynb`](07_fig2a_c_half_synteny.ipynb), [`08_border_spacers_suppfig11.ipynb`](08_border_spacers_suppfig11.ipynb).

### Figures

**Y_half_synteny_id90_nopad_merged**

![Y_half_synteny_id90_nopad_merged](figures/Y_half_synteny_id90_nopad_merged.png)

**Y_hap2_backbone_hap1.self_dotplot**

![Y_hap2_backbone_hap1.self_dotplot](figures/Y_hap2_backbone_hap1.self_dotplot.png)

**Y_moddotplot_identity_density_70_100_theme**

![Y_moddotplot_identity_density_70_100_theme](figures/Y_moddotplot_identity_density_70_100_theme.png)

**Y_overview_v8_log2ratio_malePE_sym_theme**

![Y_overview_v8_log2ratio_malePE_sym_theme](figures/Y_overview_v8_log2ratio_malePE_sym_theme.png)

**Y_zone_violin_identity_test**

![Y_zone_violin_identity_test](figures/Y_zone_violin_identity_test.png)

**Y_zone_violin_merged**

![Y_zone_violin_merged](figures/Y_zone_violin_merged.png)

**border_spacer_compare_bothstrands**

![border_spacer_compare_bothstrands](figures/border_spacer_compare_bothstrands.png)

**moddot_isolation_profile**

![moddot_isolation_profile](figures/moddot_isolation_profile.png)

**stratum_multiscale_2kb1kb_maf_FC_NCBI_rightref**

![stratum_multiscale_2kb1kb_maf_FC_NCBI_rightref](figures/stratum_multiscale_2kb1kb_maf_FC_NCBI_rightref.png)

**stratum_multiscale_asm5_drop0_rightref**

![stratum_multiscale_asm5_drop0_rightref](figures/stratum_multiscale_asm5_drop0_rightref.png)

### Tables

- [`Y_zone_violin_identity_test.tsv`](tables/Y_zone_violin_identity_test.tsv)
- [`border_spacer_windows.tsv`](tables/border_spacer_windows.tsv)
- [`border_spacer_windows_bothstrands.tsv`](tables/border_spacer_windows_bothstrands.tsv)
- [`moddot_isolation_grid.tsv`](tables/moddot_isolation_grid.tsv)
- [`moddot_isolation_profile.tsv`](tables/moddot_isolation_profile.tsv)
- [`monomers_by_zone.tsv`](tables/monomers_by_zone.tsv)
- [`stratum_boundary_rightref_asm5_drop0_rightref.tsv`](tables/stratum_boundary_rightref_asm5_drop0_rightref.tsv)
- [`windows_id90_nopad_merged.tsv`](tables/windows_id90_nopad_merged.tsv)
- [`zone_tiles.tsv`](tables/zone_tiles.tsv)
- [`zone_variants.tsv`](tables/zone_variants.tsv)
- [`zones.tsv`](tables/zones.tsv)
