#!/usr/bin/env bash
# minimap2 2.31 -ax map-hifi per pool to the complete Y; samtools 1.23.1. *_Yreads.fasta -> cuteSV BAMs; cleaned reads with base qualities -> freebayes BAMs.
set -euo pipefail
for P in FA FB FC GA MA MB MC; do
  minimap2 -ax map-hifi -t 40 -R "@RG\tID:$P\tSM:$P\tPL:PACBIO" Y_final_complete.fa ${P}_Yreads.fasta | samtools sort -@ 8 -m 2G -o $P.sorted.bam - && samtools index $P.sorted.bam
  minimap2 -ax map-hifi -t 40 -R "@RG\tID:$P\tSM:$P\tPL:PACBIO" Y_final_complete.fa $P.Y.cleaned.realqual.fastq | samtools sort -@ 8 -o $P.cY.realqual.bam - && samtools index $P.cY.realqual.bam
done
