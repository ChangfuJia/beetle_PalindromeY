# Satellite DNA and transposable elements (Fig. 1d-e; Supplementary Figs 5-7, 9, 12)

TRASH2 de novo tandem repeats, RepeatMasker with the published satellite library, unified satellite annotation, SAT310 discovery and annotation, EDTA TEs and
their cleaning, satellite distribution / nearest-neighbour figures, cassettes, spacer rows and TCAST-island border symmetry.

| Step | File | Content |
|---|---|---|
| 1 | `01_trash2.sh` | TRASH 2 (github.com/vlothec/TRASH_2, commit f290a5efe2341b5525711dcaabfbfc9087edf3cb; R 4.4.3, MAFFT 7.526, HMMER 3.4), default settings. |
| 2 | `02_repeatmasker_satellite_library.sh` | RepeatMasker 4.1.7-p1 with the published satellite library (Cast1-9 consensus, Pavlek et al. 2015; Tcast1a GQ890671.3; Tcast1b 360 bp). |
| 3 | `03_edta.sh` | EDTA v2.3 on the FC assembly used for annotation. |
| 4 | `04_repeatmasker_SAT310.sh` | SAT310: RepeatMasker 4.1.7-p1 with the SF1 consensus (291 bp; SAT310_SF1.fa); features kept downstream when >= 30 bp of the 176-bp core (116-291) align. |
| 5 | `05_satellite_unification.ipynb` | Unified satellite annotation (one family per base) |
| 6 | `06_SAT310_discovery.ipynb` | SAT310 discovery behind EDTA family TE_00000290 |
| 7 | `07_SAT310_annotation.ipynb` | SAT310 annotation on the Y (satellites_Y_final_v2.gff3, TE_Y_final_v2.gff3) |
| 8 | `08_TE_cleaning.ipynb` | Removal of satellite-derived TE calls |
| 9 | `09_suppfig5_satellite_distribution.ipynb` | Supplementary Fig. 5 - satellite distribution and nearest-satellite distances |
| 10 | `10_cassettes_suppfig6_9.ipynb` | TCAST cassettes (Supplementary Figs 6 and 9) |
| 11 | `11_suppfig7_spacer_rows.ipynb` | Supplementary Fig. 7 - satellites and TEs across the Y spacer (8 rows) |
| 12 | `12_moddotplot_tcast_islands.sh` | ModDotPlot 1.0.0 self-identity of each chromosome's TCAST-rich island (+ ~0.5 Mb flanks), 1-kb windows (lib/run_zoom.sh, lib/zoom_prep.py). |
| 13 | `13_suppfig12_island_border_symmetry.ipynb` | Supplementary Fig. 12 - sequence symmetry at TCAST-island borders |

Helper / original files (`lib/`): `run_zoom.sh`, `zoom_prep.py`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`05_satellite_unification.ipynb`](05_satellite_unification.ipynb), [`06_SAT310_discovery.ipynb`](06_SAT310_discovery.ipynb), [`07_SAT310_annotation.ipynb`](07_SAT310_annotation.ipynb), [`08_TE_cleaning.ipynb`](08_TE_cleaning.ipynb), [`09_suppfig5_satellite_distribution.ipynb`](09_suppfig5_satellite_distribution.ipynb), [`10_cassettes_suppfig6_9.ipynb`](10_cassettes_suppfig6_9.ipynb), [`11_suppfig7_spacer_rows.ipynb`](11_suppfig7_spacer_rows.ipynb), [`13_suppfig12_island_border_symmetry.ipynb`](13_suppfig12_island_border_symmetry.ipynb).

### Figures

**TCAST_satellite_chrom_and_nearest**

![TCAST_satellite_chrom_and_nearest](figures/TCAST_satellite_chrom_and_nearest.png)

**Y_cassette_examples**

![Y_cassette_examples](figures/Y_cassette_examples.png)

**Y_spacer_satellite_structure_v2**

![Y_spacer_satellite_structure_v2](figures/Y_spacer_satellite_structure_v2.png)

**border_mirror_scatter_moddot**

![border_mirror_scatter_moddot](figures/border_mirror_scatter_moddot.png)

**cassette_bp_proportion**

![cassette_bp_proportion](figures/cassette_bp_proportion.png)

**cassette_class_comparison**

![cassette_class_comparison](figures/cassette_class_comparison.png)

**tcast_density_islands**

![tcast_density_islands](figures/tcast_density_islands.png)

### Tables

- [`TE_Y_removed_v2.tsv`](tables/TE_Y_removed_v2.tsv)
- [`border_mirror_0.10.tsv`](tables/border_mirror_0.10.tsv)
- [`cassette_bp_by_chrom.tsv`](tables/cassette_bp_by_chrom.tsv)
- [`cassette_bp_units.tsv`](tables/cassette_bp_units.tsv)
- [`cassette_class_by_chrom.tsv`](tables/cassette_class_by_chrom.tsv)
- [`cassette_classes_all.tsv`](tables/cassette_classes_all.tsv)
- [`satellites_genome_final.family_summary.tsv`](tables/satellites_genome_final.family_summary.tsv)
- [`satellites_genome_final.trash_class_map.tsv`](tables/satellites_genome_final.trash_class_map.tsv)
- [`spacer_sat310_cast7_units.tsv`](tables/spacer_sat310_cast7_units.tsv)
- [`spacer_tcast_arrays.tsv`](tables/spacer_tcast_arrays.tsv)
- [`tcast_density_island.tsv`](tables/tcast_density_island.tsv)
- [`tcast_nearest_TE_ranking.tsv`](tables/tcast_nearest_TE_ranking.tsv)
- [`tcast_nearest_TE_removed.tsv`](tables/tcast_nearest_TE_removed.tsv)
- [`tcast_nearest_family_ranking_v2.tsv`](tables/tcast_nearest_family_ranking_v2.tsv)
- [`te_family_flags.tsv`](tables/te_family_flags.tsv)
- [`y_spacer_occupancy.tsv`](tables/y_spacer_occupancy.tsv)
