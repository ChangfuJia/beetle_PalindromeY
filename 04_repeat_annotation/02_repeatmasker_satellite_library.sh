#!/usr/bin/env bash
# RepeatMasker 4.1.7-p1 with the published satellite library (Cast1-9 consensus, Pavlek et al. 2015; Tcast1a GQ890671.3; Tcast1b 360 bp).
set -euo pipefail
RepeatMasker -engine rmblast -nolow -pa 16 -lib satellite_library.fa -dir satlib_genome FC_final_ref.fa      # -> satlib_genome.RepeatMasker.out
