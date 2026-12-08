#!/bin/bash
# Map a pool's HiFi reads to its whole r_utg graph, keep reads aligning to the
# Y-subgraph unitigs, then re-assemble those Y reads with hifiasm.
# Usage: run_pool.sh <PREFIX> <SAMPLE> <HOMCOV> [THREADS] [READS_OVERRIDE]
set -euo pipefail
PRE=$1; SAMPLE=$2; HOM=$3; TH=${4:-40}; READS_OVERRIDE=${5:-}
MINLEN=${MINLEN:-1000}

ASM=/home/changfu/HIFI_DNA/0.assembly_test
WORK=/home/changfu/HIFI_DNA/12.new_Y_assembly/Yreads_assembly
MM=/home/changfu/software/minimap2/minimap2
HIFIASM=/SciBorg/array0/changfu/HIFI_DNA/0.assembly_test/hifiasm/hifiasm

GFA=$ASM/${SAMPLE}_merged.bp.r_utg.gfa
READS=${READS_OVERRIDE:-$ASM/${SAMPLE}_merged.fasta}
YIDS=$WORK/yids/${PRE}.Yids.txt
OUT=$WORK/$PRE
mkdir -p "$OUT"; cd "$OUT"
rm -f "${PRE}.COMPLETE" "${PRE}.FAILED"
log(){ echo "[$(date '+%F %T')] $*"; }
trap 'log "ERROR (exit $?)"; touch "'"$OUT"'/'"${PRE}"'.FAILED"' ERR

log "START $PRE ($SAMPLE) hom-cov=$HOM threads=$TH host=$(hostname)"
log "reads=$READS"

# 1) whole-graph unitig sequences -> FASTA reference
if [ ! -s whole_unitigs.fasta ]; then
  log "extract whole-graph unitig FASTA from $GFA"
  awk -F'\t' '$1=="S"{print ">"$2"\n"$3}' "$GFA" > whole_unitigs.fasta
fi
log "whole-graph unitigs: $(grep -c '^>' whole_unitigs.fasta)"

# 2) map reads to the whole graph (primary + secondary)
log "minimap2 map-hifi reads -> whole graph"
$MM -x map-hifi -t "$TH" whole_unitigs.fasta "$READS" 2> minimap2.log > "${PRE}.paf"
log "minimap2 done; PAF lines=$(wc -l < ${PRE}.paf)"

# 3) Y reads = read whose PRIMARY (best) alignment is a Y unitig, >= MINLEN bp
awk -v ml="$MINLEN" 'NR==FNR{y[$1]=1;next} (/tp:A:P/)&&($6 in y)&&(($11+0)>=ml){print $1}' \
    "$YIDS" "${PRE}.paf" | sort -u > "${PRE}.Yread_ids.txt"
# inclusive set (any alignment >= MINLEN) kept for reference/QC
awk -v ml="$MINLEN" 'NR==FNR{y[$1]=1;next} ($6 in y)&&(($11+0)>=ml){print $1}' \
    "$YIDS" "${PRE}.paf" | sort -u > "${PRE}.Yread_ids.inclusive.txt"
log "Y reads (primary): $(wc -l < ${PRE}.Yread_ids.txt)  (inclusive: $(wc -l < ${PRE}.Yread_ids.inclusive.txt))"

# 4) extract those reads from merged.fasta
log "extract Y reads from $READS"
awk 'NR==FNR{k[">"$0]=1;next}/^>/{f=($1 in k)}f' "${PRE}.Yread_ids.txt" "$READS" > "${PRE}_Yreads.fasta"
log "extracted reads: $(grep -c '^>' ${PRE}_Yreads.fasta)"

# 5) hifiasm assembly of the Y reads
log "hifiasm -o ${PRE}_Y -t $TH --hom-cov $HOM"
"$HIFIASM" -o "${PRE}_Y" -t "$TH" --hom-cov "$HOM" "${PRE}_Yreads.fasta" > hifiasm.log 2>&1

PCTG="${PRE}_Y.bp.p_ctg.gfa"
if [ -s "$PCTG" ]; then
  awk -F'\t' '$1=="S"{n++;L+=length($3)} END{printf "p_ctg: %d contigs, %d bp total\n",n,L}' "$PCTG" | tee assembly_stats.txt
fi
log "DONE $PRE"
touch "${PRE}.COMPLETE"
