#!/usr/bin/env bash
# ModDotPlot 1.0.0 static on the TCAST zoom windows, 1-kb windows (as the Y overview), -id 80, 9 jobs x 4 processes on mank01.
set -euo pipefail
cd ~/HIFI_DNA/13.Ypool_snp_sv/moddot_autosomes
MP=/Archive/Cluster/SciBorg/array0/changfu/conda_env/envs/moddotplot/bin/moddotplot
rm -f logs/zoom_done.txt
for c in chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9; do
  ( /usr/bin/time -v $MP static -f fa_zoom/${c}_zoom.fa -w 1000 -id 80 --no-plot --no-hist --processes 4 -o out_zoom_w1000 > logs/${c}_zoom.log 2>&1; echo "$c exit $?" >> logs/zoom_done.txt ) &
done
wait; echo ALL_DONE >> logs/zoom_done.txt
