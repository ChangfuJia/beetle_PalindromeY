#!/usr/bin/env python3
"""Fraction of each FC contig covered by alignments to the complete Y.
Usage: y_contig_cov.py FC_p_ctg.fa.fai FC_vs_Y.paf  > contig_Y_cov.tsv
Merges query-coordinate intervals per contig (so overlapping Y hits are not
double-counted) and reports covered fraction. Contigs with a high fraction are
Y-derived and are removed from the reference."""
import sys
fai, paf = sys.argv[1], sys.argv[2]
clen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(fai)}
iv = {}
besttarget = {}
for line in open(paf):
    f = line.split("\t")
    q, qs, qe = f[0], int(f[2]), int(f[3])
    iv.setdefault(q, []).append((qs, qe))
    nm = int(f[9])                       # matching bases (to pick the dominant Y hit)
    if nm > besttarget.get(q, (0, ""))[0]:
        besttarget[q] = (nm, f[5])

print("contig\tlength\tY_cov_fraction\tbest_Y_target")
for c in sorted(clen, key=lambda x: -clen[x]):
    ivs = sorted(iv.get(c, []))
    covered = 0; ce = -1
    for s, e in ivs:
        if s > ce:
            covered += e - s; ce = e
        elif e > ce:
            covered += e - ce; ce = e
    frac = covered / clen[c] if clen[c] else 0
    tgt = besttarget.get(c, (0, "-"))[1]
    print(f"{c}\t{clen[c]}\t{frac:.3f}\t{tgt}")
