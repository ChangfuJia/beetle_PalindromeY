#!/usr/bin/env bash
# FastTree 2.1.11 (GTR + gamma) on the balanced alignments.
set -euo pipefail
for F in TCAST Cast7 SAT310; do FastTree -nt -gtr -gamma tree_${F}_balanced_v2.aln.fa > tree_${F}_balanced_v2.nwk; done
