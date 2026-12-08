#!/usr/bin/env bash
# Female pool (trimmed Illumina 2 x 151 bp, 417,872,514 reads) -> FC_final_ref.fa with minibwa 0.6-r416 (default preset).
set -euo pipefail
T=24; REF=FC_final_ref.fa
[ -s $REF.mbw ] || minibwa index -t 16 $REF
minibwa map -t $T -R '@RG\tID:FC_female_S271\tSM:FC_female\tPL:ILLUMINA' $REF FC_female_S271_R1_paired.fastq.gz FC_female_S271_R2_paired.fastq.gz \
  | samtools view -b -@ 4 -o FC_female_minibwa.unsorted.bam -
samtools sort -@ 16 -m 4G -o FC_female_minibwa.bam FC_female_minibwa.unsorted.bam && samtools index FC_female_minibwa.bam
mosdepth -t 6 -n --by 10000 female_minibwa_q0 FC_female_minibwa.bam
mosdepth -t 6 -n -Q 1 --by 10000 female_minibwa_q1 FC_female_minibwa.bam
