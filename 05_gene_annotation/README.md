# Protein-coding gene annotation (Fig. 1c; Table S4)

RNA-seq trimming and alignment, the Y-aligned RNA subset used by EGAPx, EGAPx, cross-arm Liftoff, and the lift of the final GFF to the one-arm Y.

| Step | File | Content |
|---|---|---|
| 1 | `01_trimmomatic.sh` | TrimmomaticPE (settings from the trimming logs; installed version 0.39 - the logs do not print the version). |
| 2 | `02_hisat2_rna_and_Y_subset.sh` | HISAT2 2.2.1 (--dta) of the FC female and male RNA libraries to the soft-masked whole FC assembly; merged BAM; pairs with a primary alignment on a |
| 3 | `03_egapx.sh` | EGAPx v1.0 (NCBI Gnomon; Nextflow 23.10.1, Apptainer). Input YAML (lib/egapx_input.yaml): genome = Y_final_complete.fa, taxid 7070, |
| 4 | `04_liftoff_cross_arm.sh` | Liftoff v1.6.3: the 79 EGAPx arm protein-coding genes projected onto the complete Y itself (opposite-arm copies); -polish adds valid_ORF. |
| 5 | `05_gff_to_one_arm_Y.ipynb` | Final gene GFF lifted to the one-arm (collapsed) Y |

## Outputs (executed notebooks)
Notebooks were executed with their outputs embedded (open them on GitHub to see printed summaries and figures inline): [`05_gff_to_one_arm_Y.ipynb`](05_gff_to_one_arm_Y.ipynb).
