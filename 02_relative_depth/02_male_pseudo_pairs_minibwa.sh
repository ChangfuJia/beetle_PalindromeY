#!/usr/bin/env bash
# Male HiFi reads cut into 2 x 151-bp pseudo pairs with the female insert size (lib/hifi_to_pseudo_pe.py), mapped like the female reads.
# minibwa 0.6-r416; samtools 1.23.1; mosdepth 0.3.3 (q0 = no MAPQ filter, q1 = MAPQ >= 1), 10-kb windows.
set -euo pipefail
T=24; REF=FC_final_ref.fa
python lib/hifi_to_pseudo_pe.py FC_300PM_CELL1_merged.fasta tmp/male_pseudo 0 pigz
[ -s $REF.mbw ] || minibwa index -t 16 $REF
minibwa map -t $T -R '@RG\tID:FC_male_pseudoPE\tSM:FC_male\tPL:PSEUDO' $REF tmp/male_pseudo_R1.fq.gz tmp/male_pseudo_R2.fq.gz | samtools view -b -o FC_male_pseudo.unsorted.bam -
samtools sort -@ 16 -m 4G -o FC_male_pseudo.bam FC_male_pseudo.unsorted.bam && samtools index FC_male_pseudo.bam
mosdepth -t 6 -n --by 10000 male_pseudo_q0 FC_male_pseudo.bam
mosdepth -t 6 -n -Q 1 --by 10000 male_pseudo_q1 FC_male_pseudo.bam
