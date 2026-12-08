#!/usr/bin/env bash
# purge_haplotigs 1.1.3 coverage statistics on the primary contigs, then the custom curation against icTriCast1.1 (lib/autosome_curation_pipeline.sh,
# lib/rescue_from_uncovered_iterative.sh, lib/trim_rescued_overlaps.sh). No RagTag run was found in the project records.
set -euo pipefail
ID=FC_300PM_CELL1_merged
minimap2 -ax map-pb -t 8 $ID.bp.p_ctg.fasta $ID.fasta | samtools view -hF 256 - | samtools sort -@ 8 -o $ID.aligned.bam
purge_haplotigs hist -b $ID.aligned.bam -g $ID.bp.p_ctg.fasta -d 600
purge_haplotigs contigcov -i $ID.aligned.bam.600.gencov -l 10 -m 70 -h 190 -o $ID.aligned.bam.600.gencov.stats.csv
