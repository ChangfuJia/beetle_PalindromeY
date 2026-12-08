#!/usr/bin/env bash
# EGAPx v1.0 (NCBI Gnomon; Nextflow 23.10.1, Apptainer). Input YAML (lib/egapx_input.yaml): genome = Y_final_complete.fa, taxid 7070,
# short_reads = FC_Y_RNA_R1/R2.fastq.gz. gnomon_biotype -max_prok_hits_pct 100 (contamination screen disabled: TE ORFs on the Y hit prokaryotes).
set -euo pipefail
python3 ui/egapx.py egapx_input.yaml -e singularity --no-config-check -w work -o out
