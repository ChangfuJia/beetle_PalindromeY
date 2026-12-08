#!/usr/bin/env python3
"""Cut the TCAST zoom windows (zoom_windows.tsv, 0-based half-open, from tcast_regions.py) out of fa/<chr>.fa -> fa_zoom/<chr>_zoom.fa (mank01)."""
import os
os.makedirs("fa_zoom", exist_ok=True)
for l in list(open("zoom_windows.tsv"))[1:]:
    c, z0, z1, *_ = l.split("\t"); z0, z1 = int(z0), int(z1)
    s = "".join(x.strip() for x in open(f"fa/{c}.fa") if x[0] != ">")[z0:z1]
    with open(f"fa_zoom/{c}_zoom.fa", "w") as o: o.write(f">{c}_zoom\n" + "\n".join(s[i:i + 80] for i in range(0, len(s), 80)) + "\n")
    print(c, z0, z1, len(s), "N", s.upper().count("N"))
