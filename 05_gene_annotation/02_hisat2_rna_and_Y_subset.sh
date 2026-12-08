#!/usr/bin/env bash
# HISAT2 2.2.1 (--dta) of the FC female and male RNA libraries to the soft-masked whole FC assembly; merged BAM; pairs with a primary alignment on a
# Y contig (+ mates) extracted as the EGAPx RNA evidence (5,992 pairs: 3,553 male, 2,439 female). samtools.
set -euo pipefail
T=24
hisat2-build -p $T FC_final_ref.fa.masked hisat_idx
hisat2 -p $T --dta -x hisat_idx -1 FC_F_S312_L001_R1_paired.fastq -2 FC_F_S312_L001_R2_paired.fastq | samtools sort -@ 8 -o FC_F.rna.bam
hisat2 -p $T --dta -x hisat_idx -1 FC_M_S313_L001_R1_paired.fastq -2 FC_M_S313_L001_R2_paired.fastq | samtools sort -@ 8 -o FC_M.rna.bam
samtools merge -f -@ 8 FC_rna.bam FC_F.rna.bam FC_M.rna.bam && samtools index FC_rna.bam
YREG=$(grep -E 'Y_hap2_backbone_hap1|unplaced_utg' FC_final_ref.fa.fai | cut -f1 | tr '\n' ' ')
samtools view -F 0x900 FC_rna.bam $YREG | cut -f1 | sort -u > FC_Ynames.txt
samtools view -b -N FC_Ynames.txt FC_rna.bam | samtools collate -u -O - tmp_fc | samtools fastq -1 FC_Y_RNA_R1.fastq -2 FC_Y_RNA_R2.fastq -0 /dev/null -s /dev/null -n
gzip -f FC_Y_RNA_R1.fastq FC_Y_RNA_R2.fastq
