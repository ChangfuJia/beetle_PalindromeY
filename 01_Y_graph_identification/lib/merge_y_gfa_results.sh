#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 3 ]]; then
  echo "Usage:"
  echo "  $0 <result_dir> <graph.gfa> <yreads.stats.tsv> [kmer_size]"
  exit 1
fi

OUTDIR=$1
GFA=$2
YSTATS=$3
KMER=${4:-31}

python3 - "$OUTDIR" "$GFA" "$YSTATS" "$KMER" <<'PY'
import csv, sys, os, gzip
from collections import defaultdict

outdir = sys.argv[1]
gfa = sys.argv[2]
ystats = sys.argv[3]
kmer = int(sys.argv[4])
blk_thres = kmer - 4

def load_table(path):
    d = {}
    if not os.path.exists(path):
        return d
    with open(path) as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            d[row[0]] = row
    return d

def load_bedgz(path):
    d = {}
    if not os.path.exists(path):
        return d
    with gzip.open(path, "rt") as f:
        for row in csv.reader(f, delimiter="\t"):
            if not row:
                continue
            d[row[0]] = row
    return d

lengths = load_table(os.path.join(outdir, "graph.lengths.tsv"))
knownY = load_table(os.path.join(outdir, "knownY_bp.tsv"))
male_regions = load_bedgz(os.path.join(outdir, "male.regions.bed.gz"))
female_regions = load_bedgz(os.path.join(outdir, "female.regions.bed.gz"))

read_class = {}
with open(ystats) as f:
    r = csv.reader(f, delimiter="\t")
    header = next(r)
    for row in r:
        if not row:
            continue
        read = row[0]
        y_hits = int(row[1])
        y_blk_cov = int(row[2])
        y_blk_max = int(row[3])
        f_hits = int(row[4])

        cls = "nonY"
        if f_hits == 0 and y_hits > 0:
            if y_hits >= 3 and y_blk_max >= blk_thres:
                cls = "strongY"
            elif y_hits >= 3 or y_blk_cov >= blk_thres:
                cls = "midY"
            else:
                cls = "weakY"
        read_class[read] = cls

with open(os.path.join(outdir, "read_class.tsv"), "w") as out:
    out.write("read\tclass\n")
    for r in sorted(read_class):
        out.write("%s\t%s\n" % (r, read_class[r]))

seg_counts = {}
seg_total_reads = defaultdict(set)

with open(gfa) as f:
    for line in f:
        if not line.startswith("A\t"):
            continue
        fields = line.rstrip("\n").split("\t")
        utg = fields[1]
        read = fields[4]

        seg_total_reads[utg].add(read)

        cls = read_class.get(read, "nonY")
        if cls == "nonY":
            continue

        if utg not in seg_counts:
            seg_counts[utg] = {"weakY": set(), "midY": set(), "strongY": set()}
        seg_counts[utg][cls].add(read)

male_global_num = 0.0
male_global_den = 0.0
female_global_num = 0.0
female_global_den = 0.0

for seg in lengths:
    L = float(lengths[seg][1])
    m = float(male_regions.get(seg, [seg, "0", "0", "0"])[3]) if male_regions else 0.0
    f = float(female_regions.get(seg, [seg, "0", "0", "0"])[3]) if female_regions else 0.0
    male_global_num += m * L
    male_global_den += L
    female_global_num += f * L
    female_global_den += L

male_global_mean = male_global_num / male_global_den if male_global_den > 0 else 0.0
female_global_mean = female_global_num / female_global_den if female_global_den > 0 else 0.0

with open(os.path.join(outdir, "segment_annotation.tsv"), "w") as out:
    out.write("\t".join([
        "segment","length",
        "total_reads",
        "weakY_count","midY_count","strongY_count",
        "weakY_frac","midY_frac","strongY_frac",
        "male_mean_depth","female_mean_depth",
        "male_rel_depth","female_rel_depth",
        "relative_ratio",
        "knownY_aln_bp"
    ]) + "\n")

    all_segments = set(lengths.keys()) | set(seg_total_reads.keys()) | set(seg_counts.keys())

    for seg in sorted(all_segments):
        L = float(lengths.get(seg, [seg, "0"])[1]) if seg in lengths else 0.0

        total_reads = len(seg_total_reads.get(seg, set()))
        weak_n = len(seg_counts.get(seg, {}).get("weakY", set()))
        mid_n = len(seg_counts.get(seg, {}).get("midY", set()))
        strong_n = len(seg_counts.get(seg, {}).get("strongY", set()))

        weak_frac = weak_n / total_reads if total_reads > 0 else 0.0
        mid_frac = mid_n / total_reads if total_reads > 0 else 0.0
        strong_frac = strong_n / total_reads if total_reads > 0 else 0.0

        male_mean = float(male_regions.get(seg, [seg, "0", "0", "0"])[3]) if male_regions else 0.0
        female_mean = float(female_regions.get(seg, [seg, "0", "0", "0"])[3]) if female_regions else 0.0

        male_rel = male_mean / male_global_mean if male_global_mean > 0 else 0.0
        female_rel = female_mean / female_global_mean if female_global_mean > 0 else 0.0
        rel_ratio = male_rel / female_rel if female_rel > 0 else -1.0

        ky = knownY.get(seg, [seg, "0"])[1] if knownY else "0"

        out.write("\t".join([
            seg,
            str(int(L)),
            str(total_reads),
            str(weak_n),
            str(mid_n),
            str(strong_n),
            "%.6f" % weak_frac,
            "%.6f" % mid_frac,
            "%.6f" % strong_frac,
            "%.6f" % male_mean,
            "%.6f" % female_mean,
            "%.6f" % male_rel,
            "%.6f" % female_rel,
            "%.6f" % rel_ratio,
            ky
        ]) + "\n")

with open(os.path.join(outdir, "global_depth_summary.tsv"), "w") as out:
    out.write("sample\tglobal_mean_depth\n")
    out.write("male\t%.6f\n" % male_global_mean)
    out.write("female\t%.6f\n" % female_global_mean)

print("[DONE] wrote %s" % os.path.join(outdir, "read_class.tsv"))
print("[DONE] wrote %s" % os.path.join(outdir, "segment_annotation.tsv"))
print("[DONE] wrote %s" % os.path.join(outdir, "global_depth_summary.tsv"))
PY
