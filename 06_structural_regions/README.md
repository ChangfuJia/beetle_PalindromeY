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
