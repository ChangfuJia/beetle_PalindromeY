#!/usr/bin/env bash
# Y reads = reads aligning to the Y-subgraph unitigs (minimap2 map-hifi to the whole r_utg graph), re-assembled with hifiasm 0.25.0-r726 --hom-cov.
# The original pool script (lib/run_pool_Yreads_hifiasm.sh) first used --hom-cov = the full 51-mer peak (FC 374, lib/pools_homcov_full.tsv) and
# re-ran with half of it (FC 187, lib/pools_homcov_half.tsv; lib/reassemble_homcov.sh); the FC hap1 / hap2 contigs on disk come from --hom-cov 187.
set -euo pipefail
HOM=${1:-187}; T=40
awk '/^S\t/{print ">"$2"\n"$3}' FC_300PM_CELL1_merged.bp.r_utg.gfa > rutg.fa
minimap2 -t $T -c -x map-hifi rutg.fa FC_300PM_CELL1_merged.fasta > FC.paf
awk 'NR==FNR{y[$1]=1; next} ($6 in y) && $2 >= 1000 {print $1}' FC_Y_selected_nodes.txt FC.paf | sort -u > FC.Yreads.txt
seqkit grep -f FC.Yreads.txt FC_300PM_CELL1_merged.fasta > FC_Yreads.fa
hifiasm -o FC_Y -t $T --hom-cov $HOM FC_Yreads.fa
