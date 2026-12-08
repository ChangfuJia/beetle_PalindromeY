#!/usr/bin/env bash
# Per-read Y-mer statistics with a patched hifiasm 0.25.0-r726: lib/hifiasm_0.25.0_Trio.cpp replaces src Trio.cpp (adds the Y-read report to the
# trio-binning step; build with `make`). Y-mer = male count >= Y_MID_CNT and female count < Y_MIN_CNT (stored yak counts); female-specific = reverse.
# Output FC.stats.tsv: read, Y_hits, Y_blk_cov, Y_blk_max, F_hits, F_blk_cov, F_blk_max, len (reads with >= 1 Y-mer and 0 female-specific k-mers).
set -euo pipefail
export Y_MIN_CNT=3 Y_MID_CNT=3 HIFIASM_STOP_AFTER_YREADS=1 HIFIASM_YREADS=FC
hifiasm_Y -o FC_300PM_CELL1_merged -t 32 -1 FC_300PM_CELL1_merged.yak -2 FC_female_S271.R1R2.yak FC_300PM_CELL1_merged.fasta
