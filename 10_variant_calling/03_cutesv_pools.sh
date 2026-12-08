#!/usr/bin/env bash
# cuteSV 2.1.3 per pool (command from the VCF headers; default clustering parameters).
set -euo pipefail
for P in FA FB FC GA MA MB MC; do
  mkdir -p wd_$P
  cuteSV $P.sorted.bam Y_final_complete.fa $P.cutesv.vcf wd_$P --threads 6 --min_support 2 --min_mapq 20 --max_size -1 --min_size 50 --report_readid --genotype --sample $P
done
