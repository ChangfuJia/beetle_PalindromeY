#!/usr/bin/env bash
# SAT310: RepeatMasker 4.1.7-p1 with the SF1 consensus (291 bp; SAT310_SF1.fa); features kept downstream when >= 30 bp of the 176-bp core (116-291) align.
set -euo pipefail
RepeatMasker -engine rmblast -nolow -no_is -pa 16 -lib SAT310_SF1.fa -dir sat310_Y Y_final_complete.fa
RepeatMasker -engine rmblast -nolow -no_is -pa 16 -lib SAT310_SF1.fa -dir sat310_genome FC_final_ref.fa   # -> genome_SAT310.out
