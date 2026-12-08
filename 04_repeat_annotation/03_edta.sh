#!/usr/bin/env bash
# EDTA v2.3 on the FC assembly used for annotation.
set -euo pipefail
perl EDTA.pl --genome FC_edta_input.fa --species others --step all --sensitive 1 --anno 1 --threads 48
