#!/usr/bin/env bash
# TrimmomaticPE (settings from the trimming logs; installed version 0.39 - the logs do not print the version).
set -euo pipefail
for S in FC_female_S271 FC_M_S313_L001 FC_F_S312_L001; do
  trimmomatic PE ${S}_R1_001.fastq ${S}_R2_001.fastq ${S}_R1_paired.fastq ${S}_R1_unpaired.fastq ${S}_R2_paired.fastq ${S}_R2_unpaired.fastq \
    ILLUMINACLIP:TruSeq3-PE-2.fa:2:30:10:2:keepBothReads LEADING:3 TRAILING:3 MINLEN:75
done
