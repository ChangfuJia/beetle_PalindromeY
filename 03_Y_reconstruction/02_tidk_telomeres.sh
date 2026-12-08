#!/usr/bin/env bash
# tidk 0.2.41, Tribolium telomeric repeat TCAGG; default 10-kb windows and 1-kb windows.
set -euo pipefail
for fa in FC_Y_unitigs Y_final_complete; do      # FC_Y_unitigs.fa = S lines of FC_Y_final_rutg.gfa
  tidk search -s TCAGG -o ${fa}_w10k -d out ${fa}.fa
  tidk search -s TCAGG -w 1000 -o ${fa}_w1k -d out ${fa}.fa
done
