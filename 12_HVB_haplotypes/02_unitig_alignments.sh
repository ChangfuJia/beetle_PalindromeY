#!/usr/bin/env bash
# minimap2 2.31 of unitigs to the complete Y backbone: block unitigs (alternative haplotypes) and all unitigs of the 7 Y graphs (split scan).
set -euo pipefail
minimap2 -cx asm5 -N 50 -p 0.7 --eqx Y_hap2_backbone_hap1.fa utgs.fa > utgs.asm5.paf
minimap2 -cx asm5 -N 50 -p 0.7 --eqx Y_hap2_backbone_hap1.fa all_utg.fa > all_utg.asm5.paf
