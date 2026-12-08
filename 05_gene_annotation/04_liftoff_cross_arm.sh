#!/usr/bin/env bash
# Liftoff v1.6.3: the 79 EGAPx arm protein-coding genes projected onto the complete Y itself (opposite-arm copies); -polish adds valid_ORF.
# (Command reconstructed from the analysis log; parameters as used.)
set -euo pipefail
liftoff -g arm_genes.gff3 -o lifted.gff3 -u unmapped_features.txt -copies -sc 0.90 -polish -m minimap2 Y_final_complete.fa Y_final_complete.fa
