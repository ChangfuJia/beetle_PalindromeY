#!/usr/bin/env bash
# ModDotPlot 1.0.0 static, 1-kb windows (defaults k = 21, modimizer sketch 1000, delta 0.5). -id 95 = Fig. 1f / border spacers; -id 70 = identity density.
set -euo pipefail
moddotplot static -f Y_chr.fa -w 1000 -id 95 --no-plot --no-hist -o moddot
moddotplot static -f Y_chr.fa -w 1000 -id 70 --no-plot --no-hist --processes 4 -o moddot_id70
