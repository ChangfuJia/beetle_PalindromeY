# Identification of the Y-linked assembly graph (Supplementary Fig. 1; Y-mer / female-mer counts)

Assembly graphs (hifiasm), 31-mer databases (yak), the Y-read scan (patched hifiasm trio-binning module), per-unitig Y-read support and depth, the six
Y-linkage levels, subgraph extraction, and the male- vs female-specific 31-mer comparison.

| Step | File | Content |
|---|---|---|
| 1 | `01_hifiasm_assembly.sh` | hifiasm 0.25.0-r726, default parameters, one assembly per pool. The raw unitig graph <pool>.bp.r_utg.gfa is used downstream. |
| 2 | `02_yak_kmer_counting.sh` | yak 0.1-r76-dirty, canonical 31-mers (default k). With -b37, yak fills a Bloom filter from the FIRST input and counts the SECOND input, |
| 3 | `03_hifiasm_Yread_scan.sh` | Per-read Y-mer statistics with a patched hifiasm 0.25.0-r726: lib/hifiasm_0.25.0_Trio.cpp replaces src Trio.cpp (adds the Y-read report to the |
| 4 | `04_unitig_read_mapping_and_depth.sh` | Reads and known Y sequence against the unitig sequences of one pool's raw unitig graph (from lib/annotate_y_graph_simple.sh). |
| 5 | `05_unitig_Y_support_and_depth.ipynb` | Per-unitig Y-read support and relative depth |
| 6 | `06_unitig_levels_and_subgraph.sh` | Six Y-linkage levels -> Bandage colours (first rule met): 1 female_rel < 0.01 & strong; 2 M:F > 3 & strong; 3 strong; 4 moderate; 5 weak; 6 none. |
| 7 | `07_sex_specific_kmers.ipynb` | Y-mers vs female-specific 31-mers |

Helper / original files (`lib/`): `annotate_y_graph_simple.sh`, `extract_gfa_subset.pl`, `extract_selected_subgraph.pl`, `hifiasm_0.25.0_Trio.cpp`, `make_bandage_color_rutg_csv.sh`, `merge_y_gfa_results.sh`

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`05_unitig_Y_support_and_depth.ipynb`](05_unitig_Y_support_and_depth.ipynb), [`07_sex_specific_kmers.ipynb`](07_sex_specific_kmers.ipynb).

### Figures

**sex_specific_kmers_freq_FC**

![sex_specific_kmers_freq_FC](figures/sex_specific_kmers_freq_FC.png)
