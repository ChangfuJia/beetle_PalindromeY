#!/bin/bash
###############################################################################
# Build the FC final reference.
#  1. FC primary contigs (from GFA).
#  2. Align to our complete Y  (minimap2 asm20, --secondary=no).
#  3. Remove contigs whose (merged) coverage by the Y is >= YCOV_MIN  ("whole
#     best hit to the Y") -> FC contigs with the Y part removed.
#  4. Append our complete Y  -> FC_final_ref.fa.
#  Also stages NCBI X and NCBI proteins for the downstream pipelines.
###############################################################################
set -euo pipefail
RR=/home/changfu/HIFI_DNA/15.FC_sexchrom
GFA=/home/changfu/HIFI_DNA/0.assembly_test/FC_300PM_CELL1_merged.bp.p_ctg.gfa
Y=/home/changfu/HIFI_DNA/13.Ypool_snp_sv/ref/Y_final_complete.fa
NCBI=/home/changfu/HIFI_DNA/1.HIFI_mapping/GCF_031307605.1_icTriCast1.1_genomic.fa
NCBI_PROT_GZ=/home/changfu/HIFI_DNA/1.HIFI_mapping/GCF_031307605.1_icTriCast1.1_protein.faa.gz
YCOV_MIN=0.50           # contig removed if >= this fraction is covered by Y
T=46
source $HOME/miniforge3/etc/profile.d/conda.sh; conda activate xscaf
mkdir -p $RR/ref $RR/logs

# 1. GFA -> FASTA
awk '/^S/{print ">"$2"\n"$3}' $GFA > $RR/ref/FC_p_ctg.fa
samtools faidx $RR/ref/FC_p_ctg.fa

# 2. align FC contigs -> complete Y
#   -f 0.001 filters the ultra-frequent minimizers of the collapsed-IR palindrome
#   in the complete Y (otherwise the repeat anchors make asm20 intractable);
#   single-copy Y homology used to call Y-derived contigs is unaffected.
minimap2 -x asm20 -f 0.001 -t $T --secondary=no $Y $RR/ref/FC_p_ctg.fa \
    > $RR/ref/FC_vs_Y.paf 2> $RR/logs/fc_vs_y.log

# 3. per-contig Y coverage -> remove Y-derived contigs
python3 $RR/scripts/y_contig_cov.py $RR/ref/FC_p_ctg.fa.fai $RR/ref/FC_vs_Y.paf \
    > $RR/ref/contig_Y_cov.tsv
awk -v m=$YCOV_MIN 'NR>1 && $3>=m{print $1}' $RR/ref/contig_Y_cov.tsv > $RR/ref/Y_contigs_removed.txt
cut -f1 $RR/ref/FC_p_ctg.fa.fai | grep -vwF -f $RR/ref/Y_contigs_removed.txt > $RR/ref/keep_contigs.txt
echo "removed $(wc -l < $RR/ref/Y_contigs_removed.txt) Y-derived contigs; kept $(wc -l < $RR/ref/keep_contigs.txt)"
samtools faidx $RR/ref/FC_p_ctg.fa $(cat $RR/ref/keep_contigs.txt) > $RR/ref/FC_noY.fa

# 4. append our complete Y
cat $RR/ref/FC_noY.fa $Y > $RR/ref/FC_final_ref.fa
samtools faidx $RR/ref/FC_final_ref.fa
echo "FC_final_ref.fa : $(wc -l < $RR/ref/FC_final_ref.fa.fai) seqs, $(awk '{s+=$2}END{printf "%.1f Mb",s/1e6}' $RR/ref/FC_final_ref.fa.fai)"

# stage NCBI X (synteny) + NCBI proteins (annotation)
samtools faidx $NCBI NC_087403.1 > $RR/ref/NCBI_X_NC_087403.1.fa; samtools faidx $RR/ref/NCBI_X_NC_087403.1.fa
zcat $NCBI_PROT_GZ > $RR/ref/GCF_031307605.1_icTriCast1.1_protein.faa
echo "staged NCBI X + NCBI proteins"
touch $RR/logs/fcref.done
