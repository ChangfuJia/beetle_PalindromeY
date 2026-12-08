#!/usr/bin/env bash
# FC_final_ref.fa = FC primary contigs whose sequence is not covered by the complete Y (minimap2 asm20) + the complete Y (backbone + 17 unplaced Y unitigs).
# Full logic in lib/build_fc_reference.sh. Contigs were assigned to chromosomes by alignment to icTriCast1.1 (results/chrom_assign/contig2chrom.tsv).
set -euo pipefail
minimap2 -x asm20 -f 0.001 -t 24 --secondary=no Y_final_complete.fa FC_p_ctg.fa > FC_vs_Y.paf
python lib/y_contig_cov.py FC_p_ctg.fa.fai FC_vs_Y.paf > FC_Y_coverage.tsv          # then remove Y-covered contigs and append Y_final_complete.fa
