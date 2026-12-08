#!/usr/bin/env bash
# yak 0.1-r76-dirty, canonical 31-mers (default k). With -b37, yak fills a Bloom filter from the FIRST input and counts the SECOND input,
# so both inputs must be the same read stream (singletons are filtered; stored count ~ true count - 1).
set -euo pipefail
MALE=FC_300PM_CELL1_merged.fasta                      # HiFi reads, reference male pool (20 males)
F1=FC_female_S271_R1_paired.fastq.gz; F2=FC_female_S271_R2_paired.fastq.gz   # trimmed Illumina reads, female pool (50 females)
yak count -b37 -t 32 -o FC_300PM_CELL1_merged.yak $MALE                     # single input: yak reads it twice
yak count -b37 -t 32 -o FC_female_S271.R1R2.yak <(zcat $F1 $F2) <(zcat $F1 $F2)
# NOTE: the original Y-read scan used `yak count -b37 -t 8 -o FC_female_S271.yak <(zcat $F1) <(zcat $F2)`, which counts R2 only
# (female 31-mer peak 97 instead of 196); the whole-read table above is the corrected version.
