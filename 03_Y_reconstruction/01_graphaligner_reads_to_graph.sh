#!/usr/bin/env bash
# GraphAligner 1.0.17, sensitive MEM seeding (no preset). Reads = cleaned Y HiFi reads of a pool; graph = the pool's Y raw-unitig graph.
set -euo pipefail
for P in FA FB FC GA MA MB MC; do
  GraphAligner -g ${P}_Y_final_rutg.gfa -f $P.Y.cleaned.realqual.fastq -a $P.gaf -t 12 \
    --seeds-mxm-length 20 --seeds-mem-count 20000 -b 35 --multimap-score-fraction 0.9 --min-alignment-score 1000 \
    --max-trace-count 10 --precise-clipping 0.66 --clip-ambiguous-ends 100 --discard-cigar
done
# Read -> unitig rule used downstream: the unitig lies on the read's primary path and covers >= 90% of the read (parse_gaf.py / 12_HVB...).
