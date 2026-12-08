#!/usr/bin/env bash
# freebayes 1.3.2 per pool on the complete Y (100-kb chunks in the original run), pooled-continuous; bcftools 1.23.1 norm. No depth / AF filter here.
set -euo pipefail
for P in FA FB FC GA MA MB MC; do
  freebayes -f Y_final_complete.fa -r Y_hap2_backbone_hap1 --pooled-continuous --min-alternate-count 3 --min-alternate-fraction 0.01 $P.cY.realqual.bam > $P.fb.raw.vcf
  bgzip -f $P.fb.raw.vcf && tabix -f -p vcf $P.fb.raw.vcf.gz
done
