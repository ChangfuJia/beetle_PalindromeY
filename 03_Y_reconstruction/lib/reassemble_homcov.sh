#!/bin/bash
# Re-run hifiasm on already-extracted Y reads with a new (halved) --hom-cov.
# Reuses hifiasm's error-correction/overlap bins, so it's fast.
# Usage: reassemble.sh <PRE> <HOMCOV> [THREADS]
set -uo pipefail
PRE=$1; HOM=$2; TH=${3:-44}
WORK=/home/changfu/HIFI_DNA/12.new_Y_assembly/Yreads_assembly
HIFIASM=/SciBorg/array0/changfu/HIFI_DNA/0.assembly_test/hifiasm/hifiasm
cd "$WORK/$PRE" || { echo "no dir $WORK/$PRE"; exit 1; }
log(){ echo "[$(date '+%F %T')] $*"; }
rm -f "${PRE}.REDONE" "${PRE}.REFAILED"

READS="${PRE}_Yreads.fasta"
[ -s "$READS" ] || { log "ERROR: missing $READS"; touch "${PRE}.REFAILED"; exit 1; }
log "REASSEMBLE $PRE hom-cov=$HOM threads=$TH reads=$(grep -c '^>' "$READS")"

# preserve previous (full hom-cov) primary contigs once
[ -s "${PRE}_Y.bp.p_ctg.gfa" ] && [ ! -e "${PRE}_Y.bp.p_ctg.homcovFULL.gfa" ] && \
    cp -p "${PRE}_Y.bp.p_ctg.gfa" "${PRE}_Y.bp.p_ctg.homcovFULL.gfa"

"$HIFIASM" -o "${PRE}_Y" -t "$TH" --hom-cov "$HOM" "$READS" > "hifiasm_homcov${HOM}.log" 2>&1 || {
    log "hifiasm FAILED"; touch "${PRE}.REFAILED"; exit 1; }

PCTG="${PRE}_Y.bp.p_ctg.gfa"
if [ -s "$PCTG" ]; then
  awk -F'\t' '$1=="S"{n++;L+=length($3); if(length($3)>m)m=length($3)} END{printf "p_ctg: %d ctg, %d bp, max %d\n",n,L,m}' \
      "$PCTG" | tee "assembly_stats_homcov${HOM}.txt"
fi
log "DONE $PRE"
touch "${PRE}.REDONE"
