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
