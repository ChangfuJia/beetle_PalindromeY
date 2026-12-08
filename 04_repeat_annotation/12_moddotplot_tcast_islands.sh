#!/usr/bin/env bash
# ModDotPlot 1.0.0 self-identity of each chromosome's TCAST-rich island (+ ~0.5 Mb flanks), 1-kb windows (lib/run_zoom.sh, lib/zoom_prep.py).
set -euo pipefail
for fa in zoom_fa/*.fa; do moddotplot static -f $fa -w 1000 -id 80 --no-plot --no-hist -o moddot_zoom/$(basename $fa .fa); done
