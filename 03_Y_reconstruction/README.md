# Reconstruction of the palindromic Y (Supplementary Figs 2-3) and the FC reference

Read-to-graph alignment (GraphAligner), telomeres (tidk), re-assembly of the Y reads with hifiasm --hom-cov, haplotig purging, and the FC_final_ref reference.

| Step | File | Content |
|---|---|---|
| 1 | `01_graphaligner_reads_to_graph.sh` | GraphAligner 1.0.17, sensitive MEM seeding (no preset). Reads = cleaned Y HiFi reads of a pool; graph = the pool's Y raw-unitig graph. |
| 2 | `02_tidk_telomeres.sh` | tidk 0.2.41, Tribolium telomeric repeat TCAGG; default 10-kb windows and 1-kb windows. |
| 3 | `03_hifiasm_Y_reassembly.sh` | Y reads = reads aligning to the Y-subgraph unitigs (minimap2 map-hifi to the whole r_utg graph), re-assembled with hifiasm 0.25.0-r726 --hom-cov. |
| 4 | `04_purge_haplotigs.sh` | purge_haplotigs 1.1.3 coverage statistics on the primary contigs, then the custom curation against icTriCast1.1 (lib/autosome_curation_pipeline.sh, |
| 5 | `05_build_fc_reference.sh` | FC_final_ref.fa = FC primary contigs whose sequence is not covered by the complete Y (minimap2 asm20) + the complete Y (backbone + 17 unplaced Y unitigs). |
| 6 | `06_graphaligner_read_paths.ipynb` | GraphAligner read paths per pool |
| 7 | `07_telomere_summary.ipynb` | Telomeric arrays at the Y-graph ends (Supplementary Fig. 3c) |

Helper / original files (`lib/`): `autosome_curation_pipeline.sh`, `build_fc_reference.sh`, `pools_homcov_full.tsv`, `pools_homcov_half.tsv`, `reassemble_homcov.sh`, `rescue_from_uncovered_iterative.sh`, `run_pool_Yreads_hifiasm.sh`, `trim_rescued_overlaps.sh`, `y_contig_cov.py`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`06_graphaligner_read_paths.ipynb`](06_graphaligner_read_paths.ipynb), [`07_telomere_summary.ipynb`](07_telomere_summary.ipynb).

### Tables

- [`graphalign_summary.tsv`](tables/graphalign_summary.tsv)
- [`telomere_arrays_w1k.tsv`](tables/telomere_arrays_w1k.tsv)
- [`telomere_terminal_summary.tsv`](tables/telomere_terminal_summary.tsv)
