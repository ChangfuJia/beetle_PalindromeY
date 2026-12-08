#!/usr/bin/env bash
# hifiasm 0.25.0-r726, default parameters, one assembly per pool. The raw unitig graph <pool>.bp.r_utg.gfa is used downstream.
set -euo pipefail
THREADS=24
for POOL in FA_250PM_CELL1_merged FB_200PM_CELL1_merged FC_300PM_CELL1_merged GA1_250PM_CELL1_merged MA_200PM_CELL1_merged MB_200PM_CELL1_merged MC_250PM_CELL1_merged; do
  hifiasm -o $POOL -t $THREADS $POOL.fasta        # $POOL.fasta = HiFi reads of the pool
done
