#!/usr/bin/env bash
# Six Y-linkage levels -> Bandage colours (first rule met): 1 female_rel < 0.01 & strong; 2 M:F > 3 & strong; 3 strong; 4 moderate; 5 weak; 6 none.
# Levels 1-2 (#B2182B, #EF8A62) seed the subgraph, extended through graph links (depth 15), then nodes / edges curated in BandageNG.
set -euo pipefail
bash lib/make_bandage_color_rutg_csv.sh FC.segment_annotation.tsv FC.segment_annotation.color.csv
perl lib/extract_gfa_subset.pl --csv FC.segment_annotation.color.csv --gfa FC_300PM_CELL1_merged.bp.r_utg.gfa --seed-colors '#B2182B,#EF8A62' --depth 15 --out FC_y_subset
# manual curation in BandageNG -> FC_Y_selected_nodes.txt / FC_Y_selected_edges.txt
perl lib/extract_selected_subgraph.pl --gfa FC_300PM_CELL1_merged.bp.r_utg.gfa --nodes FC_Y_selected_nodes.txt --edges FC_Y_selected_edges.txt --out FC_Y_final_rutg.gfa
