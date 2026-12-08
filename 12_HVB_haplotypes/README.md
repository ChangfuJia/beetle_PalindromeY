# Hypervariable blocks, local haplotypes and split unitigs (Fig. 5; Supplementary Figs 18-20)

Variant set and per-read carried variants, HVBs, block identity vs baseline, read -> unitig assignment (GraphAligner), alternative-haplotype unitigs and
windowed identity, and split-mapped unitigs with their arcs.

| Step | File | Content |
|---|---|---|
| 1 | `01_read_carriers.sh` | Variants carried by each read alignment (lib/read_carriers.py; pysam), one run per pool on MD-tagged BAMs (samtools calmd) of the complete-Y alignments. |
| 2 | `02_unitig_alignments.sh` | minimap2 2.31 of unitigs to the complete Y backbone: block unitigs (alternative haplotypes) and all unitigs of the 7 Y graphs (split scan). |
| 3 | `03_variant_set.ipynb` | Variant set for HVBs (freebayes + cuteSV, >= 2 reads; 1-2-bp indels QUAL >= 20) |
| 4 | `04_hypervariable_blocks.ipynb` | Split-read catalogue and HVBs (>= 15 carried variants per read in 1-kb windows, 500-bp step; >= 2 reads) |
| 5 | `05_fig5a_block_identity.ipynb` | Fig. 5a - block identity vs baseline |
| 6 | `06_local_haplotypes_fig5_suppfig18.ipynb` | Local haplotypes: read -> unitig, block unitigs, windowed identity (Fig. 5c-d; Supplementary Fig. 18) |
| 7 | `07_split_unitigs_suppfig19_20.ipynb` | Split-mapped unitigs (Supplementary Figs 19-20) |

Helper / original files (`lib/`): `read_carriers.py`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`03_variant_set.ipynb`](03_variant_set.ipynb), [`04_hypervariable_blocks.ipynb`](04_hypervariable_blocks.ipynb), [`05_fig5a_block_identity.ipynb`](05_fig5a_block_identity.ipynb), [`06_local_haplotypes_fig5_suppfig18.ipynb`](06_local_haplotypes_fig5_suppfig18.ipynb), [`07_split_unitigs_suppfig19_20.ipynb`](07_split_unitigs_suppfig19_20.ipynb).

### Figures

**Y_arcs_two_examples**

![Y_arcs_two_examples](figures/Y_arcs_two_examples.png)

**Y_blocks_panel_a_v2**

![Y_blocks_panel_a_v2](figures/Y_blocks_panel_a_v2.png)

**Y_blocks_panel_a_v2_legend**

![Y_blocks_panel_a_v2_legend](figures/Y_blocks_panel_a_v2_legend.png)

**block_identity_overview_arrow**

![block_identity_overview_arrow](figures/block_identity_overview_arrow.png)

**hyperblocks_T15_saFilt**

![hyperblocks_T15_saFilt](figures/hyperblocks_T15_saFilt.png)

**split_utg_arcs**

![split_utg_arcs](figures/split_utg_arcs.png)

**split_utg_synteny**

![split_utg_synteny](figures/split_utg_synteny.png)

**unitig_identity_1kb_zoom**

![unitig_identity_1kb_zoom](figures/unitig_identity_1kb_zoom.png)

**unitig_identity_1kb_zoom_v2**

![unitig_identity_1kb_zoom_v2](figures/unitig_identity_1kb_zoom_v2.png)

### Tables

- [`baseline_identity_windows.tsv`](tables/baseline_identity_windows.tsv)
- [`baseline_unitigs_zoom.tsv`](tables/baseline_unitigs_zoom.tsv)
- [`baseline_unitigs_zoom_v2.tsv`](tables/baseline_unitigs_zoom_v2.tsv)
- [`block_identity_points.tsv`](tables/block_identity_points.tsv)
- [`block_size_distribution_saFilt.tsv`](tables/block_size_distribution_saFilt.tsv)
- [`blocks_T10_saFilt.tsv`](tables/blocks_T10_saFilt.tsv)
- [`blocks_T15_saFilt.tsv`](tables/blocks_T15_saFilt.tsv)
- [`linkage_summary_saFilt.tsv`](tables/linkage_summary_saFilt.tsv)
- [`sa_junction_summary.tsv`](tables/sa_junction_summary.tsv)
- [`sa_junctions_GA.tsv`](tables/sa_junctions_GA.tsv)
- [`sa_junctions_merged.tsv`](tables/sa_junctions_merged.tsv)
- [`sa_reads_classified.tsv`](tables/sa_reads_classified.tsv)
- [`singleton_segments_T10_saFilt.tsv`](tables/singleton_segments_T10_saFilt.tsv)
- [`singleton_segments_T15_saFilt.tsv`](tables/singleton_segments_T15_saFilt.tsv)
- [`singleton_segments_T5_saFilt.tsv`](tables/singleton_segments_T5_saFilt.tsv)
- [`split_candidate_loci.tsv`](tables/split_candidate_loci.tsv)
- [`split_candidate_pieces.tsv`](tables/split_candidate_pieces.tsv)
- [`split_candidate_pieces_flagged.tsv`](tables/split_candidate_pieces_flagged.tsv)
- [`split_candidate_reads.tsv`](tables/split_candidate_reads.tsv)
- [`split_candidates.tsv`](tables/split_candidates.tsv)
- [`split_candidates_filtered.tsv`](tables/split_candidates_filtered.tsv)
- [`split_utg_TE_clean.tsv`](tables/split_utg_TE_clean.tsv)
- [`split_utg_annot_summary.tsv`](tables/split_utg_annot_summary.tsv)
- [`split_utg_arcs.tsv`](tables/split_utg_arcs.tsv)
- [`split_utg_breakpoints.tsv`](tables/split_utg_breakpoints.tsv)
- [`split_utg_junctions.tsv`](tables/split_utg_junctions.tsv)
- [`split_utg_representatives.tsv`](tables/split_utg_representatives.tsv)
- [`split_utg_satellite_blocks.tsv`](tables/split_utg_satellite_blocks.tsv)
- [`split_utg_satellite_unified.tsv`](tables/split_utg_satellite_unified.tsv)
