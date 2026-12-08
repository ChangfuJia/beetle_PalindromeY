#!/usr/bin/env bash
# Public male HiFi (SRR20818908, icTriCast1 / GA2): download, map to FC_noY + one-arm Y, freebayes 1.3.2, bcftools norm (Supplementary Fig. 4d).
set -euo pipefail
prefetch --max-size 20G -O . SRR20818908 && fastq-dump -O . SRR20818908/SRR20818908.sra
minimap2 -ax map-hifi -t 12 FC_noY_Ynoleft.fa SRR20818908.fastq | samtools sort -@ 8 -o ncbi_SRR20818908.bam - && samtools index ncbi_SRR20818908.bam
freebayes -f FC_noY_Ynoleft.fa --pooled-continuous --min-alternate-count 3 --min-alternate-fraction 0.01 -r Y_hap2_backbone_hap1_noLeftIR ncbi_SRR20818908.bam > NCBI.vcf
bcftools sort -Ou NCBI.vcf | bcftools norm -f FC_noY_Ynoleft.fa -m- -Ou | bcftools norm -f FC_noY_Ynoleft.fa -d exact -Oz -o NCBI.freebayes.normalized.vcf.gz
