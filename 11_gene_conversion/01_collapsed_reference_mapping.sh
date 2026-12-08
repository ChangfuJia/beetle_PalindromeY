#!/usr/bin/env bash
# Y_noLeftArmBorder = complete Y from 1,655,000 (+ unplaced Y unitigs); new = complete - 1,655,000. minimap2 2.31 map-hifi per pool (cleaned reads with
# base qualities), ALL140 = the 7 BAMs merged (one read group per pool kept for the per-pool breakdown).
set -euo pipefail
minimap2 -d Y_noLeftArmBorder.map-hifi.mmi -x map-hifi Y_noLeftArmBorder.fa
for P in FA FB FC GA MA MB MC; do
  minimap2 -ax map-hifi -t 44 -R "@RG\tID:$P\tSM:$P\tPL:PACBIO" Y_noLeftArmBorder.map-hifi.mmi $P.Y.cleaned.realqual.fastq | samtools sort -@ 4 -m 2G -o bam/$P.bam - && samtools index bam/$P.bam
done
samtools merge -@ 8 -f bam/ALL140.bam bam/{FA,FB,FC,GA,MA,MB,MC}.bam && samtools index bam/ALL140.bam
