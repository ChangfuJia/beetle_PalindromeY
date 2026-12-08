#!/usr/bin/env bash
# TRASH 2 (github.com/vlothec/TRASH_2, commit f290a5efe2341b5525711dcaabfbfc9087edf3cb; R 4.4.3, MAFFT 7.526, HMMER 3.4), default settings.
set -euo pipefail
Rscript TRASH_2/src/TRASH.R -f FC_edta_input.fa -o genome_out -p 46
