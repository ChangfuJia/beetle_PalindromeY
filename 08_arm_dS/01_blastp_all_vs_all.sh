#!/usr/bin/env bash
# BLAST+ 2.14.1 all-vs-all of the arm proteins, tabular output (options beyond the defaults were not recorded).
set -euo pipefail
makeblastdb -in arm_proteins.fa -dbtype prot -out armdb
blastp -query arm_proteins.fa -db armdb -outfmt 6 -num_threads 8 -out arm.blast
