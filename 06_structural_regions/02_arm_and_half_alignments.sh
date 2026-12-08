#!/usr/bin/env bash
# minimap2 2.31. Arm-to-arm (high / low boundary; asm5 rerun gave the same boundary) and left half vs right half (Fig. 2a / 2c).
set -euo pipefail
minimap2 -cx asm20 --eqx left_arm.fa right_arm.fa > R_vs_L.paf
minimap2 -cx asm5  --eqx left_arm.fa right_arm.fa > R_vs_L.asm5.paf
minimap2 -cx asm5  --eqx right_arm.fa left_arm.fa > L_vs_R.asm5.paf
minimap2 -cx asm20 --eqx -t 8 top_half.fa bottom_half.fa > bottom_vs_top.asm20.paf      # complete Y cut at 2,643,500
