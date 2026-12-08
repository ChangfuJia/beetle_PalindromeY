#!/usr/bin/env python3
"""Cut FC male HiFi reads into pseudo paired-end short reads that mimic the FC female Illumina library (2 x 151 bp).
Input: the HiFi FASTA used for the male depth (0.assembly_test/FC_300PM_CELL1_merged.fasta, no base qualities). Per HiFi read: fragments are tiled
CONTIGUOUSLY from a random offset in [0, 376); fragment (insert) lengths drawn from N(376, 71) rounded and clipped to [200, 760] = the minibwa-inferred FR
insert distribution of FC_female_S271 (25/50/75% 327/370/421, mean 376.4, sd 70.8); fragments running past the read end are dropped. Pair = R1 = first
151 bp of the fragment (read strand), R2 = reverse complement of its last 151 bp; read name <HiFi name>_<fragment start0> (same in R1 and R2); constant
quality Q30 ('?'). Reads shorter than 200 bp are skipped. numpy seed 11.
Usage: hifi_to_pseudo_pe.py <in.fasta> <out prefix> [max HiFi reads]  -> <prefix>_R1.fq.gz, <prefix>_R2.fq.gz (pigz -1), <prefix>.stats.tsv"""
import sys, subprocess, numpy as np
FA, PFX = sys.argv[1], sys.argv[2]; MAXR = int(sys.argv[3]) if len(sys.argv) > 3 else 0
L, MU, SD, IMIN, IMAX = 151, 376, 71, 200, 760
QUAL = b"?" * L; RC = bytes.maketrans(b"ACGTNacgtn", b"TGCANtgcan")
rng = np.random.default_rng(11)
PIGZ = sys.argv[4] if len(sys.argv) > 4 else "pigz"
def gz(p): return subprocess.Popen([PIGZ, "-p", "6", "-1"], stdin=subprocess.PIPE, stdout=open(p, "wb"), bufsize=1 << 22)
p1, p2 = gz(f"{PFX}_R1.fq.gz"), gz(f"{PFX}_R2.fq.gz"); w1, w2 = p1.stdin, p2.stdin
nread = nbase = nskip = npair = 0
def emit(name, seq):
    global npair
    n = len(seq)
    k = n // IMIN + 2
    ins = np.clip(np.rint(rng.normal(MU, SD, k)).astype(np.int64), IMIN, IMAX)
    ends = int(rng.integers(0, MU)) + np.cumsum(ins); keep = ends <= n
    o1, o2 = [], []
    for e, i in zip(ends[keep].tolist(), ins[keep].tolist()):
        s = e - i; nm = b"@" + name + b"_" + str(s).encode()
        o1.append(nm + b"\n" + seq[s:s + L] + b"\n+\n" + QUAL + b"\n")
        o2.append(nm + b"\n" + seq[e - L:e].translate(RC)[::-1] + b"\n+\n" + QUAL + b"\n")
    w1.write(b"".join(o1)); w2.write(b"".join(o2)); npair += len(o1)
name, chunks = None, []
with open(FA, "rb", buffering=1 << 24) as f:
    for line in f:
        if line[:1] == b">":
            if name is not None:
                seq = b"".join(chunks); nread += 1; nbase += len(seq)
                if len(seq) >= IMIN: emit(name, seq)
                else: nskip += 1
                if MAXR and nread >= MAXR: name = None; break
            name, chunks = line[1:].split()[0], []
        else: chunks.append(line.rstrip())
    if name is not None:
        seq = b"".join(chunks); nread += 1; nbase += len(seq)
        if len(seq) >= IMIN: emit(name, seq)
        else: nskip += 1
w1.close(); w2.close(); p1.wait(); p2.wait()
with open(f"{PFX}.stats.tsv", "w") as o:
    o.write(f"hifi_reads\t{nread}\nhifi_bases\t{nbase}\nhifi_reads_skipped_lt{IMIN}\t{nskip}\npairs\t{npair}\nreads\t{2 * npair}\n"
            f"pseudo_bases\t{2 * npair * L}\nbase_fraction\t{2 * npair * L / max(1, nbase):.6f}\n")
print(open(f"{PFX}.stats.tsv").read(), end="")
