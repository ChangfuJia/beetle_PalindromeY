#!/usr/bin/env bash
# Chain-only self-alignment (no base-level alignment). Hits >= 2 kb (either strand) counted in 1-kb bins; density jumps from ~0 to > 100 per kb at the
# arm / spacer edges (1,415,000 and 3,872,000). The density / boundary script itself was not preserved; outputs in results/self_alignment/.
set -euo pipefail
minimap2 -x asm20 -X -N 10 Y_hap2_backbone_hap1.fa Y_hap2_backbone_hap1.fa > Y_hap2_backbone_hap1.self.pass1_approx.paf
