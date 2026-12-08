#!/usr/bin/env bash
# minimap2 2.31 -ax map-hifi, competitive mapping; samtools 1.23.1; mosdepth 0.3.3 (defaults: no MAPQ filter, -F 1796), 10-kb windows.
set -euo pipefail
T=24; READS=FC_300PM_CELL1_merged.fasta
# (a) Supplementary Fig. 2: FC contigs without the Y + the one-arm Y (Y_edited_noLeftIR = complete Y from 1,415,000)
cat FC_noY.fa Y_edited_noLeftIR.fa > FC_noY_Ynoleft.fa
minimap2 -ax map-hifi -t $T -R '@RG\tID:FC\tSM:FC\tPL:PACBIO' FC_noY_Ynoleft.fa $READS | samtools sort -@ 8 -o fc_male_hifi.bam -
samtools index fc_male_hifi.bam
mosdepth -t 4 -n --by 10000 fc_male_hifi fc_male_hifi.bam
# (b) Fig. 1 / male:female ratio with HiFi reads: FC_final_ref.fa = FC contigs without the Y + the complete Y
minimap2 -ax map-hifi -t $T FC_final_ref.fa $READS | samtools sort -@ 8 -o FC_male_hifi.bam - && samtools index FC_male_hifi.bam
mosdepth -t 6 -n --by 10000 male_hifi_q0 FC_male_hifi.bam
