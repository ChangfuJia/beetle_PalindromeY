# SNPs and structural variants (Fig. 4; Supplementary Fig. 17; Table S13)

Per-pool HiFi mapping to the complete Y, freebayes SNPs, cuteSV insertions / deletions >= 50 bp, cross-pool SV merging, TCAST association and the Fig. 4 panels.

| Step | File | Content |
|---|---|---|
| 1 | `01_map_pools.sh` | minimap2 2.31 -ax map-hifi per pool to the complete Y; samtools 1.23.1. *_Yreads.fasta -> cuteSV BAMs; cleaned reads with base qualities -> freebayes BAMs. |
| 2 | `02_freebayes_pools.sh` | freebayes 1.3.2 per pool on the complete Y (100-kb chunks in the original run), pooled-continuous; bcftools 1.23.1 norm. No depth / AF filter here. |
| 3 | `03_cutesv_pools.sh` | cuteSV 2.1.3 per pool (command from the VCF headers; default clustering parameters). |
| 4 | `04_snp_and_sv_sets.ipynb` | SNP union and merged INS / DEL (Fig. 4a sets) |
| 5 | `05_tcast_sv_suppfig17.ipynb` | TCAST-associated SVs and Supplementary Fig. 17 |
| 6 | `06_fig4.ipynb` | Fig. 4 - variant densities and SV lengths |
