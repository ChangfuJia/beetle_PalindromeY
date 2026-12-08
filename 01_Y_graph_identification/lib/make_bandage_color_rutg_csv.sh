#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage:"
  echo "  $0 <segment_annotation.tsv> <out.csv>"
  exit 1
fi

IN=$1
OUT=$2

awk 'BEGIN{
  FS=OFS="\t"
}
NR==1{
  for(i=1;i<=NF;i++) h[$i]=i
  next
}
{
  seg    = $h["segment"]
  weak   = $h["weakY_frac"] + 0
  mid    = $h["midY_frac"] + 0
  strong = $h["strongY_frac"] + 0
  frd    = $h["female_rel_depth"] + 0
  ratio  = $h["relative_ratio"] + 0
  len    = $h["length"] + 0

#strongY_frac
#  strongRatio = len/(strong+0.001)
#  midRatio    = len/(mid+0.001)
#  weakRatio   = len/(weak+0.001)
color = "#D9D9D9"

if (frd < 0.01 && strong > 0) {
    color = "#B2182B"   # muted red
} else if (ratio > 3 && strong > 0) {
    color = "#EF8A62"   # muted orange
} else if (strong > 0) {
    color = "#FDDBC7"   # pale warm
} else if (mid > 0) {
    color = "#D9F0D3"   # pale green
} else if (weak > 0) {
    color = "#DDEAF6"   # pale blue
} else {
    color = "#D9D9D9"
}

print seg, color
}' "$IN" | {
  echo "Name,Color"
  awk -F'\t' 'BEGIN{OFS=","} {print $1,$2}'
} > "$OUT"

echo "[DONE] wrote $OUT"
