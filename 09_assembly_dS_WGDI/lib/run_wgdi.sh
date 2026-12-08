#!/bin/bash
# WGDI 0.71 (conda env wgdi) collinearity + Ks for (A) FC autosomes vs NCBI chr1-9 and (Y) our one-arm Y vs the NCBI Y. Inputs from prep_wgdi_inputs.py.
# Steps per comparison: diamond blastp (query genome1 vs subject genome2, 20 targets, e 1e-5) -> wgdi -icl (collinearity) -> wgdi -ks (mafft + pal2nal + yn00,
# Ka/Ks NG86 + YN00 per collinear pair) -> wgdi -bi (block info with Ks) -> wgdi -kp (ks peaks: block filtering) -> wgdi -pf (Gaussian fit of block Ks) -> wgdi -c.
set -uo pipefail
W=~/HIFI_DNA/13.Ypool_snp_sv/wgdi; I=$W/input; E=~/conda_env/envs/wgdi/bin; export PATH=$E:$PATH; cd $W; mkdir -p A Y
run_pair () {   # tag g1 g2 ks_area
  tag=$1; g1=$2; g2=$3; ksa=$4; d=$W/$tag; cd $d
  cat $I/$g1.pep $I/$g2.pep > all.pep; cat $I/$g1.cds $I/$g2.cds > all.cds
  if [ ! -s $tag.blast ]; then
    $E/diamond makedb --in $I/$g2.pep -d $g2 > /dev/null 2>&1
    $E/diamond blastp -q $I/$g1.pep -d $g2 -o $tag.blast --outfmt 6 --max-target-seqs 20 --evalue 1e-5 --more-sensitive -p 16 > diamond.log 2>&1
    $E/diamond makedb --in $I/$g1.pep -d $g1 > /dev/null 2>&1
    $E/diamond blastp -q $I/$g2.pep -d $g1 -o $tag.rev.blast --outfmt 6 --max-target-seqs 20 --evalue 1e-5 --more-sensitive -p 16 >> diamond.log 2>&1
  fi
  echo "[$tag] blast: $(wc -l < $tag.blast) hits ($(cut -f1 $tag.blast | sort -u | wc -l) query genes with a hit)"
  cat > $tag.conf <<EOF
[dotplot]
blast = $tag.blast
gff1 = $I/$g1.gff
gff2 = $I/$g2.gff
lens1 = $I/$g1.lens
lens2 = $I/$g2.lens
genome1_name = $g1
genome2_name = $g2
multiple = 1
score = 100
evalue = 1e-5
repeat_number = 10
position = order
blast_reverse = false
ancestor_left = none
ancestor_top = none
markersize = 0.5
figsize = 10,10
savefig = $tag.dotplot.png

[collinearity]
gff1 = $I/$g1.gff
gff2 = $I/$g2.gff
lens1 = $I/$g1.lens
lens2 = $I/$g2.lens
blast = $tag.blast
blast_reverse = false
multiple = 1
process = 16
evalue = 1e-5
score = 100
grading = 50,40,25
mg = 40,40
pvalue = 1
repeat_number = 10
positions = order
savefile = $tag.collinearity

[ks]
cds_file = all.cds
pep_file = all.pep
align_software = mafft
pairs_file = $tag.collinearity
ks_file = $tag.ks

[blockinfo]
blast = $tag.blast
gff1 = $I/$g1.gff
gff2 = $I/$g2.gff
lens1 = $I/$g1.lens
lens2 = $I/$g2.lens
collinearity = $tag.collinearity
score = 100
evalue = 1e-5
repeat_number = 20
position = order
ks = $tag.ks
ks_col = ks_NG86
savefile = $tag.blockinfo.csv

[kspeaks]
blockinfo = $tag.blockinfo.csv
pvalue = 0.2
tandem = true
block_length = 5
ks_area = $ksa
multiple = 1
homo = -1,1
fontsize = 9
area = $ksa
figsize = 10,6.18
savefig = $tag.kspeaks.png
savefile = $tag.kspeaks.csv

[peaksfit]
blockinfo = $tag.kspeaks.csv
mode = median
bins_number = 200
ks_area = $ksa
fontsize = 9
area = $ksa
figsize = 10,6.18
savefig = $tag.peaksfit.png

[correspondence]
blockinfo = $tag.blockinfo.csv
gff1 = $I/$g1.gff
gff2 = $I/$g2.gff
lens1 = $I/$g1.lens
lens2 = $I/$g2.lens
tandem = true
tandem_length = 200
pvalue = 0.2
block_length = 5
multiple = 1
homo = -1,1
savefile = $tag.correspondence.csv
EOF
  $E/wgdi -d $tag.conf > dotplot.log 2>&1; echo "[$tag] dotplot rc=$?"
  $E/wgdi -icl $tag.conf > icl.log 2>&1; echo "[$tag] icl rc=$? blocks=$(grep -c '^# Alignment' $tag.collinearity 2>/dev/null)"
  $E/wgdi -ks $tag.conf > ks.log 2>&1; echo "[$tag] ks rc=$? pairs=$(($(wc -l < $tag.ks) - 1))"
  $E/wgdi -bi $tag.conf > bi.log 2>&1; echo "[$tag] blockinfo rc=$? rows=$(($(wc -l < $tag.blockinfo.csv) - 1))"
  $E/wgdi -kp $tag.conf > kp.log 2>&1; echo "[$tag] kspeaks rc=$?"
  $E/wgdi -pf $tag.conf > pf.log 2>&1; echo "[$tag] peaksfit rc=$?"; grep -i -A3 "mean\|sigma\|fit" pf.log | head -12
  $E/wgdi -c $tag.conf > c.log 2>&1; echo "[$tag] correspondence rc=$?"
}
run_pair A fcA ncbiA 0,0.2
run_pair Y ourY ncbiY 0,0.5
echo "WGDI DONE"
