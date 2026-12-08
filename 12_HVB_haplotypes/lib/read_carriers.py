#!/usr/bin/env python3
"""Per-read carriage of the variant universe (results/hyperblocks/variants.tsv: SNP / INS / DEL with >= 2 supporting reads, merged pools) on the complete Y.
Run on mank01 (annotation env pysam) on the calmd BAMs (MD tags) of each pool: every primary + supplementary alignment on the backbone (secondary skipped,
no MAPQ filter). From CIGAR + MD: mismatches (reference position, read base), insertions (position, length, sequence), deletions (position, length).
Matching: SNP = mismatch at the variant position with the variant's ALT base; INS / DEL < 50 bp = read event of the same type within 10 bp with length
within max(1 bp, 20%); INS / DEL >= 50 bp (cuteSV) = read event within 500 bp with length within 20%, OR the read is listed in the call's RNAMES.
Covered sites = universe variants whose position lies inside the alignment's reference span (index range in the position-sorted universe).
Output <out>.carriers.tsv.gz: aln_id, read, supplementary, has_SA, mapq, ref_start, ref_end, idx_lo, idx_hi (half-open index range of covered variants),
n_covered, carried (comma-separated variant ids). Usage: read_carriers.py <bam> <variants.tsv> <pool> <out>"""
import sys, re, gzip, bisect, collections, pysam
bam, vfile, pool, out = sys.argv[1:5]; YB = "Y_hap2_backbone_hap1"; MDRE = re.compile(r"(\d+)|(\^[A-Z]+)|([A-Z])")
snp = collections.defaultdict(dict); small = {"I": collections.defaultdict(list), "D": collections.defaultdict(list)}; big = {"I": collections.defaultdict(list), "D": collections.defaultdict(list)}; rn = collections.defaultdict(set); pos_sorted = []
for l in open(vfile):
    f = l.rstrip("\n").split("\t")
    if f[0] == "id": continue
    vid, t, p, ln, alt = f[0], f[1], int(f[2]), int(f[3]), f[4]; pos_sorted.append(p)
    if t == "SNP": snp[p][alt] = vid
    elif ln < 50: small["I" if t == "INS" else "D"][p // 20].append((vid, p, ln))
    else:
        big["I" if t == "INS" else "D"][p // 500].append((vid, p, ln))
        for r in f[8].split(","):
            if r: rn[r].add(vid)
pos_sorted.sort()
def match_small(t, p, ln):
    best = None
    for b in (p // 20 - 1, p // 20, p // 20 + 1):
        for vid, vp, vl in small[t].get(b, ()):
            if abs(vp - p) <= 10 and abs(vl - ln) <= max(1, 0.2 * max(vl, ln)):
                d = abs(vp - p) + abs(vl - ln)
                if best is None or d < best[0]: best = (d, vid)
    return best[1] if best else None
def match_big(t, p, ln):
    best = None
    for b in (p // 500 - 1, p // 500, p // 500 + 1):
        for vid, vp, vl in big[t].get(b, ()):
            if abs(vp - p) <= 500 and abs(vl - ln) <= 0.2 * max(vl, ln):
                d = abs(vp - p)
                if best is None or d < best[0]: best = (d, vid)
    return best[1] if best else None
o = gzip.open(f"{out}.carriers.tsv.gz", "wt"); o.write("aln_id\tread\tsupplementary\thas_SA\tmapq\tref_start\tref_end\tidx_lo\tidx_hi\tn_covered\tcarried\n"); n = 0
for r in pysam.AlignmentFile(bam).fetch(YB):
    if r.is_unmapped or r.is_secondary or not r.has_tag("MD"): continue
    n += 1; rs = r.reference_start; seq = r.query_sequence; q = p = 0; p = rs; blocks = []; carried = set(rn.get(r.query_name, ()))
    for op, ln in r.cigartuples:
        if op in (0, 7, 8): blocks.append((q, p, ln)); q += ln; p += ln
        elif op == 1:
            vid = match_small("I", p, ln) if ln < 50 else match_big("I", p, ln)
            if vid: carried.add(vid)
            q += ln
        elif op == 2:
            vid = match_small("D", p, ln) if ln < 50 else match_big("D", p, ln)
            if vid: carried.add(vid)
            p += ln
        elif op == 4: q += ln
        elif op == 3: p += ln
    br = [b[1] for b in blocks]; off = 0
    for m in MDRE.finditer(r.get_tag("MD")):
        if m.group(1): off += int(m.group(1))
        elif m.group(2): off += len(m.group(2)) - 1
        else:
            rp = rs + off; d = snp.get(rp)
            if d and seq is not None:
                i = bisect.bisect_right(br, rp) - 1; b = blocks[i]; base = seq[b[0] + (rp - b[1])]
                if base in d: carried.add(d[base])
            off += 1
    lo, hi = bisect.bisect_left(pos_sorted, rs), bisect.bisect_left(pos_sorted, r.reference_end)
    o.write(f"{n}\t{r.query_name}\t{int(r.is_supplementary)}\t{int(r.has_tag('SA'))}\t{r.mapping_quality}\t{rs}\t{r.reference_end}\t{lo}\t{hi}\t{hi - lo}\t{','.join(sorted(carried, key=lambda x: int(x[1:])))}\n")
o.close(); print(f"{pool}: {n} alignments scanned", flush=True)
