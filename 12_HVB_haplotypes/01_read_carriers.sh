#!/usr/bin/env bash
# Variants carried by each read alignment (lib/read_carriers.py; pysam), one run per pool on MD-tagged BAMs (samtools calmd) of the complete-Y alignments.
set -euo pipefail
for P in FA FB FC GA MA MB MC; do python lib/read_carriers.py calmd/$P.md.bam variants.tsv $P out/$P; done
