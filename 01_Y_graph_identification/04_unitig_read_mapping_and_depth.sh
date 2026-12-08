#!/usr/bin/env bash
# Reads and known Y sequence against the unitig sequences of one pool's raw unitig graph (from lib/annotate_y_graph_simple.sh).
# pbmm2 1.17.0, minimap2 2.17-r941, samtools 1.10, seqtk, mosdepth 0.3.3.
set -euo pipefail
GFA=FC_300PM_CELL1_merged.bp.r_utg.gfa; HIFI=FC_300PM_CELL1_merged.fasta; F1=FC_female_S271_R1_paired.fastq.gz; F2=FC_female_S271_R2_paired.fastq.gz
KNOWNY=Beetle_Y.fa; T=24; O=FC.Y_annotate.r_utg.dir; mkdir -p $O
cut -f1 FC.stats.tsv | awk 'NR>1' > $O/yreads.names
seqtk subseq $HIFI $O/yreads.names | gzip > $O/Yreads.fq.gz
awk '/^S\t/{print ">"$2"\n"$3}' $GFA > $O/graph.fa
awk 'BEGIN{OFS="\t"} /^S\t/{print $2, length($3)}' $GFA > $O/graph.lengths.tsv
awk 'BEGIN{OFS="\t"} /^S\t/{print $2, 0, length($3)}' $GFA > $O/graph.lengths.bed
pbmm2 index $O/graph.fa $O/graph.fa.mmi
pbmm2 align $O/graph.fa.mmi $O/Yreads.fq.gz $O/Yreads_vs_graph.bam --preset CCS --sort -j $T
pbmm2 align $O/graph.fa.mmi $HIFI $O/male_vs_graph.bam --preset CCS --sort -j $T
minimap2 -ax sr -t $T $O/graph.fa $F1 $F2 | samtools sort -@ $T -o $O/female_vs_graph.bam
for b in Yreads_vs_graph male_vs_graph female_vs_graph; do samtools index $O/$b.bam; done
minimap2 -x asm5 -t $T $O/graph.fa $KNOWNY > $O/knownY_vs_graph.paf
samtools idxstats $O/Yreads_vs_graph.bam | awk 'BEGIN{OFS="\t"} $1!="*"{print $1,$3}' > $O/yread_count.tsv
mosdepth -t $T -n --by $O/graph.lengths.bed $O/male $O/male_vs_graph.bam
mosdepth -t $T -n --by $O/graph.lengths.bed $O/female $O/female_vs_graph.bam
awk 'BEGIN{OFS="\t"} {s[$6]+=$10} END{for(c in s) print c, s[c]}' $O/knownY_vs_graph.paf | sort -k1,1 > $O/knownY_bp.tsv
