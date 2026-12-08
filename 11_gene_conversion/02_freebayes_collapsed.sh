#!/usr/bin/env bash
# freebayes 1.3.2 (10-kb chunks in the original run) for FC and ALL140 over the right border + arm (new 1,990,000-3,689,732); bcftools 1.23.1 norm.
set -euo pipefail
for SET in FC ALL140; do
  freebayes -f Y_noLeftArmBorder.fa -r Y_hap2_backbone_hap1_noLeftArmBorder:1990000-3689732 --pooled-continuous --min-alternate-count 3 \
    --min-alternate-fraction 0.01 --min-base-quality 0 --skip-coverage 20000 bam/$SET.bam > $SET.vcf
  bcftools norm -f Y_noLeftArmBorder.fa -m -any -Ou $SET.vcf | bcftools norm -d exact -Oz -o $SET.borderarm.freebayes.normalized.vcf.gz && bcftools index -t $SET.borderarm.freebayes.normalized.vcf.gz
done
