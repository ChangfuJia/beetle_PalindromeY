#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 8 ]]; then
  echo "Usage:"
  echo "  $0 <outdir> <y_stats_tsv> <male_hifi_fq.gz> <graph.gfa> <threads> <female_r1> <female_r2> <knownY.fa>"
  exit 1
fi

OUTDIR=$1
YSTATS=$2
MALE_HIFI=$3
GFA=$4
THREADS=$5
FEMALE_R1=$6
FEMALE_R2=$7
KNOWNY=$8

need_cmd() {
  if ! command -v "$1" >/dev/null 2>&1; then
    echo "[ERR] missing dependency: $1" >&2
    exit 1
  fi
}

need_cmd awk
need_cmd cut
need_cmd seqtk
need_cmd samtools
need_cmd minimap2
need_cmd gzip
need_cmd python3
need_cmd mosdepth

HAVE_PBMM2=0
if command -v pbmm2 >/dev/null 2>&1; then
  HAVE_PBMM2=1
fi

mkdir -p "$OUTDIR"

map_hifi_reads() {
  local ref=$1
  local reads=$2
  local outbam=$3

  if [[ $HAVE_PBMM2 -eq 1 ]]; then
    if [[ ! -f "${ref}.mmi" ]]; then
      pbmm2 index "$ref" "${ref}.mmi"
    fi
    pbmm2 align "${ref}.mmi" "$reads" "$outbam" --preset CCS --sort -j "$THREADS"
  else
    minimap2 -ax map-hifi -t "$THREADS" "$ref" "$reads" \
      | samtools sort -@ "$THREADS" -o "$outbam"
  fi
  samtools index "$outbam"
}

map_short_reads() {
  local ref=$1
  local r1=$2
  local r2=$3
  local outbam=$4

  minimap2 -ax sr -t "$THREADS" "$ref" "$r1" "$r2" \
    | samtools sort -@ "$THREADS" -o "$outbam"
  samtools index "$outbam"
}

map_asm() {
  local ref=$1
  local query=$2
  local outpaf=$3
  minimap2 -x asm5 -t "$THREADS" "$ref" "$query" > "$outpaf"
}

echo "[1/10] extracting Y read names"
cut -f1 "$YSTATS" | awk 'NR>1 && $1!=""' > "${OUTDIR}/yreads.names"

echo "[2/10] extracting Y reads from male HiFi"
seqtk subseq "$MALE_HIFI" "${OUTDIR}/yreads.names" | gzip > "${OUTDIR}/Yreads.fq.gz"

echo "[3/10] extracting graph fasta"
awk '/^S\t/ {print ">"$2"\n"$3}' "$GFA" > "${OUTDIR}/graph.fa"
awk 'BEGIN{FS="\t"; OFS="\t"} /^S\t/ {print $2, length($3)}' "$GFA" > "${OUTDIR}/graph.lengths.tsv"
awk 'BEGIN{FS="\t"; OFS="\t"} /^S\t/ {print $2, 0, length($3)}' "$GFA" > "${OUTDIR}/graph.lengths.bed"

echo "[4/10] mapping candidate Y reads to graph"
map_hifi_reads "${OUTDIR}/graph.fa" "${OUTDIR}/Yreads.fq.gz" "${OUTDIR}/Yreads_vs_graph.bam"

echo "[5/10] mapping all male HiFi to graph"
map_hifi_reads "${OUTDIR}/graph.fa" "$MALE_HIFI" "${OUTDIR}/male_vs_graph.bam"

echo "[6/10] mapping female short reads to graph"
map_short_reads "${OUTDIR}/graph.fa" "$FEMALE_R1" "$FEMALE_R2" "${OUTDIR}/female_vs_graph.bam"

echo "[7/10] mapping known Y to graph"
map_asm "${OUTDIR}/graph.fa" "$KNOWNY" "${OUTDIR}/knownY_vs_graph.paf"

echo "[8/10] counting Y-read support per segment"
samtools idxstats "${OUTDIR}/Yreads_vs_graph.bam" \
  | awk 'BEGIN{FS=OFS="\t"} $1!="*" {print $1,$3}' \
  > "${OUTDIR}/yread_count.tsv"

echo "[9/10] calculating mosdepth summaries"
mosdepth -t "$THREADS" -n --by "${OUTDIR}/graph.lengths.bed" "${OUTDIR}/male" "${OUTDIR}/male_vs_graph.bam"
mosdepth -t "$THREADS" -n --by "${OUTDIR}/graph.lengths.bed" "${OUTDIR}/female" "${OUTDIR}/female_vs_graph.bam"

awk 'BEGIN{FS=OFS="\t"} {sum[$6]+=$10} END{for (c in sum) print c,sum[c]}' "${OUTDIR}/knownY_vs_graph.paf" \
  | sort -k1,1 > "${OUTDIR}/knownY_bp.tsv"

