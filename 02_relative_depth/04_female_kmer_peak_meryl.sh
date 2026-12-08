#!/usr/bin/env bash
# Female 31-mer histogram (Meryl 1.4.2) -> homozygous peak 196.7 (parabolic fit) -> base-coverage equivalent 196.7 x 151 / 121 = 245.5x.
set -euo pipefail
meryl count k=31 threads=32 output FCfemale_k31.meryl FC_female_S271_R1_paired.fastq.gz FC_female_S271_R2_paired.fastq.gz
meryl histogram FCfemale_k31.meryl > FCfemale_k31.hist
