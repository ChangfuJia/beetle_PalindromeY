#!/usr/bin/env bash
# One gene pair: MAFFT v7.526 protein alignment -> PAL2NAL v14.1 codon alignment (gapped codons removed) -> codeml (PAML 4.10.7) pairwise ML.
set -euo pipefail
cd ${1:?pair directory}
mafft --quiet --amino pair.pep > pair.aln.pep
pal2nal.pl pair.aln.pep pair.cds -output paml -nogap > pair.codon.paml
cat > codeml.ctl <<CTL
      seqfile = pair.codon.paml
      outfile = codeml.out
     treefile = /dev/null
        noisy = 0
      verbose = 0
      runmode = -2
      seqtype = 1
    CodonFreq = 2
        model = 0
      NSsites = 0
        icode = 0
    fix_kappa = 0
        kappa = 2
    fix_omega = 0
        omega = 0.5
        getSE = 1
       method = 0
CTL
codeml codeml.ctl
