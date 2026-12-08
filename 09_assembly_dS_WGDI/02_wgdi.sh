#!/usr/bin/env bash
# DIAMOND 2.1.10 (both directions) + WGDI 0.71: -d, -icl (collinearity), -ks (MAFFT 7.525 / PAL2NAL 14.1 / yn00 PAML 4.10.7), -bi, -kp, -pf, -c.
# Configuration files: lib/run_wgdi.sh (writes <tag>.conf; -icl multiple 1, grading 50,40,25, mg 40,40, repeat_number 10).
set -euo pipefail
for tag in A Y; do    # A = FC chr1-9 vs NCBI chr1-9; Y = one-arm Y vs NCBI Y
  g1=$( [ $tag = A ] && echo fcA || echo ourY ); g2=$( [ $tag = A ] && echo ncbiA || echo ncbiY )
  diamond makedb --in $g2.pep -d $g2 && diamond blastp -q $g1.pep -d $g2 -o $tag.blast --outfmt 6 --max-target-seqs 20 --evalue 1e-5 --more-sensitive -p 16
  diamond makedb --in $g1.pep -d $g1 && diamond blastp -q $g2.pep -d $g1 -o $tag.rev.blast --outfmt 6 --max-target-seqs 20 --evalue 1e-5 --more-sensitive -p 16
  for step in -d -icl -ks -bi -kp -pf -c; do wgdi $step $tag.conf; done
done
