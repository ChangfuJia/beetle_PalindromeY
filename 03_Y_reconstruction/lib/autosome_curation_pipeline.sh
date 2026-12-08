#!/usr/bin/env bash
set -euo pipefail

########################################
# defaults
########################################
ASM=""
NCBI=""
COVCSV=""
OUT="curation_pairwise_v2"

THREADS=16
NCBI_PRESET="asm5"
PAIR_PRESET="asm20"
MIN_MAPQ=20
MIN_ALN=10000

CONTIG_MERGE_DIST=50000
GROUP_MERGE_DIST=100000

EXTREME_CUT=80
UNIQUE_FRAC_KEEP=0.10
UNIQUE_BP_KEEP=5000
SELF_QCOV_PURGE=0.90
PARALLEL_JOBS=8

usage() {
cat <<EOF
Usage:
  bash autosome_curation_pairwise_v2.sh \\
    -a assembly.fa \\
    -r ncbi.fa \\
    -c coverage_stats.csv \\
    -o out_prefix \\
    [options]

Required:
  -a   Draft assembly FASTA
  -r   NCBI reference FASTA
  -c   coverage_stats.csv from purge_haplotigs contigcov
  -o   Output prefix

Options:
  -t   Threads for draft-vs-NCBI minimap2 [default: 16]
  -x   Minimap2 preset for draft-vs-NCBI [default: asm5]
  -y   Minimap2 preset for within-group pairwise comparison [default: asm20]
  -q   Minimum MAPQ [default: 20]
  -m   Minimum alignment length bp [default: 10000]
  -d   Merge distance for fragmented hits of the same contig [default: 50000]
  -g   Merge distance for grouping contig blocks [default: 100000]
  -e   Remove-extreme cutoff: perc_low+perc_high >= e [default: 80]
  -u   Keep-partial-unique if unique target fraction >= u [default: 0.10]
  -b   Keep-partial-unique if unique target bp >= b [default: 5000]
  -p   Purge-candidate if shorter query covered by longer target >= p [default: 0.90]
  -j   Parallel pairwise jobs [default: 8]

Example:
  bash autosome_curation_pairwise_v2.sh \\
    -a draft.fa \\
    -r ncbi.fa \\
    -c coverage_stats.csv \\
    -o run1 \\
    -t 16 -x asm5 -y asm20 -q 20 -m 10000 -d 50000 -g 100000 -e 80 -u 0.10 -b 5000 -p 0.90 -j 8
EOF
}

while getopts ":a:r:c:o:t:x:y:q:m:d:g:e:u:b:p:j:h" opt; do
  case $opt in
    a) ASM="$OPTARG" ;;
    r) NCBI="$OPTARG" ;;
    c) COVCSV="$OPTARG" ;;
    o) OUT="$OPTARG" ;;
    t) THREADS="$OPTARG" ;;
    x) NCBI_PRESET="$OPTARG" ;;
    y) PAIR_PRESET="$OPTARG" ;;
    q) MIN_MAPQ="$OPTARG" ;;
    m) MIN_ALN="$OPTARG" ;;
    d) CONTIG_MERGE_DIST="$OPTARG" ;;
    g) GROUP_MERGE_DIST="$OPTARG" ;;
    e) EXTREME_CUT="$OPTARG" ;;
    u) UNIQUE_FRAC_KEEP="$OPTARG" ;;
    b) UNIQUE_BP_KEEP="$OPTARG" ;;
    p) SELF_QCOV_PURGE="$OPTARG" ;;
    j) PARALLEL_JOBS="$OPTARG" ;;
    h) usage; exit 0 ;;
    \?) echo "Unknown option: -$OPTARG" >&2; usage; exit 1 ;;
    :) echo "Option -$OPTARG requires an argument." >&2; usage; exit 1 ;;
  esac
done

[[ -n "$ASM" && -n "$NCBI" && -n "$COVCSV" && -n "$OUT" ]] || { usage; exit 1; }

ASM=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$ASM")
NCBI=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$NCBI")
COVCSV=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$COVCSV")

[[ -f "$ASM" ]] || { echo "Assembly not found: $ASM" >&2; exit 1; }
[[ -f "$NCBI" ]] || { echo "NCBI ref not found: $NCBI" >&2; exit 1; }
[[ -f "$COVCSV" ]] || { echo "Coverage CSV not found: $COVCSV" >&2; exit 1; }

mkdir -p "${OUT}"/{00_refalign,01_groups,02_pairs,03_tables,04_logs,05_group_fastas,06_contig_fastas,scripts,tmp}

########################################
# Step 1. Assembly vs NCBI
########################################
echo "[1/8] Assembly vs NCBI..."
minimap2 -t "${THREADS}" -x "${NCBI_PRESET}" --secondary=no "${NCBI}" "${ASM}" \
  > "${OUT}/00_refalign/asm_vs_ncbi.paf" \
  2> "${OUT}/04_logs/asm_vs_ncbi.log"

########################################
# Step 2. Assign preferred chromosome
########################################
cat > "${OUT}/scripts/01_assign_preferred_chr.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($paf, $min_mapq, $min_aln, $out1, $out2) = @ARGV;
die "usage: $0 in.paf min_mapq min_aln contig_chr.tsv kept_hits.tsv\n" unless @ARGV == 5;

my %sum; my %hits;

open my $IN, "<", $paf or die "Cannot open $paf: $!";
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    next unless @f >= 12;
    my ($q,$qlen,$qs,$qe,$strand,$t,$tlen,$ts,$te,$match,$alen,$mapq)=@f[0..11];
    next if $mapq < $min_mapq;
    next if $alen < $min_aln;

    push @{ $hits{$q} }, [@f];
    $sum{$q}{$t}{span} += ($te-$ts);
    $sum{$q}{$t}{aln}  += $alen;
}
close $IN;

open my $A, ">", $out1 or die "Cannot write $out1: $!";
print $A join("\t", qw(contig preferred_chr total_target_span total_aln_bp)), "\n";

open my $B, ">", $out2 or die "Cannot write $out2: $!";
print $B join("\t", qw(contig qlen qstart qend strand chr tlen tstart tend match alnlen mapq)), "\n";

for my $q (sort keys %hits) {
    my ($best_chr,$best_score,$best_span,$best_aln)=("",-1,0,0);

    for my $chr (keys %{ $sum{$q} }) {
        my $span = $sum{$q}{$chr}{span};
        my $aln  = $sum{$q}{$chr}{aln};
        my $score = $span * 1000 + $aln;
        if ($score > $best_score) {
            ($best_chr,$best_score,$best_span,$best_aln)=($chr,$score,$span,$aln);
        }
    }

    print $A join("\t",$q,$best_chr,$best_span,$best_aln), "\n";

    for my $r (@{ $hits{$q} }) {
        my @f=@$r;
        my ($q2,$qlen,$qs,$qe,$strand,$t,$tlen,$ts,$te,$match,$alen,$mapq)=@f[0..11];
        next unless $t eq $best_chr;
        print $B join("\t",$q2,$qlen,$qs,$qe,$strand,$t,$tlen,$ts,$te,$match,$alen,$mapq), "\n";
    }
}

close $A;
close $B;
PERL
chmod +x "${OUT}/scripts/01_assign_preferred_chr.pl"

perl "${OUT}/scripts/01_assign_preferred_chr.pl" \
  "${OUT}/00_refalign/asm_vs_ncbi.paf" \
  "${MIN_MAPQ}" "${MIN_ALN}" \
  "${OUT}/01_groups/contig_preferred_chr.tsv" \
  "${OUT}/01_groups/kept_hits_same_chr.tsv"

########################################
# Step 3. Two-layer grouping
########################################
cat > "${OUT}/scripts/02_make_groups.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($hits_tsv, $contig_chr_tsv, $merge_dist_contig, $merge_dist_group, $out_groups, $out_blocks, $out_contig_blocks) = @ARGV;
die "usage: $0 kept_hits_same_chr.tsv contig_preferred_chr.tsv merge_dist_contig merge_dist_group contig_groups.tsv group_blocks.tsv contig_merged_blocks.tsv\n"
    unless @ARGV == 7;

my %preferred_chr;
open my $CHR, "<", $contig_chr_tsv or die "Cannot open $contig_chr_tsv: $!";
<$CHR>;
while (<$CHR>) {
    chomp;
    next if /^\s*$/;
    my ($contig, $chr, $span, $aln) = split /\t/;
    $preferred_chr{$contig} = $chr;
}
close $CHR;

my %contig_hits;
open my $IN, "<", $hits_tsv or die "Cannot open $hits_tsv: $!";
<$IN>;
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my ($contig, $qlen, $qs, $qe, $strand, $chr, $tlen, $ts, $te, $match, $aln, $mapq) = split /\t/;
    next unless exists $preferred_chr{$contig};
    next unless $chr eq $preferred_chr{$contig};
    push @{ $contig_hits{$chr}{$contig} }, [$ts, $te];
}
close $IN;

sub merge_intervals {
    my ($dist, @in) = @_;
    @in = sort { $a->[0] <=> $b->[0] || $a->[1] <=> $b->[1] } @in;
    return () unless @in;

    my @m;
    my ($s, $e) = @{ shift @in };

    for my $x (@in) {
        my ($a, $b) = @$x;
        if ($a <= $e + $dist) {
            $e = $b if $b > $e;
        } else {
            push @m, [$s, $e];
            ($s, $e) = ($a, $b);
        }
    }
    push @m, [$s, $e];
    return @m;
}

my %contig_blocks;
open my $CB, ">", $out_contig_blocks or die "Cannot write $out_contig_blocks: $!";
print $CB join("\t", qw(contig chr block_start block_end)), "\n";

for my $chr (sort keys %contig_hits) {
    for my $contig (sort keys %{ $contig_hits{$chr} }) {
        my @merged = merge_intervals($merge_dist_contig, @{ $contig_hits{$chr}{$contig} });
        for my $iv (@merged) {
            my ($s, $e) = @$iv;
            push @{ $contig_blocks{$chr} }, [$s, $e, $contig];
            print $CB join("\t", $contig, $chr, $s, $e), "\n";
        }
    }
}
close $CB;

open my $GB, ">", $out_blocks or die "Cannot write $out_blocks: $!";
print $GB join("\t", qw(group_id chr start end contigs)), "\n";

open my $GO, ">", $out_groups or die "Cannot write $out_groups: $!";
print $GO join("\t", qw(contig group_id chr group_start group_end)), "\n";

my $gid = 0;
for my $chr (sort keys %contig_blocks) {
    my @a = sort { $a->[0] <=> $b->[0] || $a->[1] <=> $b->[1] } @{ $contig_blocks{$chr} };
    next unless @a;

    my ($s, $e) = ($a[0][0], $a[0][1]);
    my %members = ($a[0][2] => 1);

    for my $i (1 .. $#a) {
        my ($ts, $te, $contig) = @{ $a[$i] };

        if ($ts <= $e + $merge_dist_group) {
            $e = $te if $te > $e;
            $members{$contig} = 1;
        } else {
            $gid++;
            my @cs = sort keys %members;
            print $GB join("\t", "G$gid", $chr, $s, $e, join(",", @cs)), "\n";
            print $GO join("\t", $_, "G$gid", $chr, $s, $e), "\n" for @cs;

            ($s, $e) = ($ts, $te);
            %members = ($contig => 1);
        }
    }

    $gid++;
    my @cs = sort keys %members;
    print $GB join("\t", "G$gid", $chr, $s, $e, join(",", @cs)), "\n";
    print $GO join("\t", $_, "G$gid", $chr, $s, $e), "\n" for @cs;
}

close $GB;
close $GO;
PERL
chmod +x "${OUT}/scripts/02_make_groups.pl"

perl "${OUT}/scripts/02_make_groups.pl" \
  "${OUT}/01_groups/kept_hits_same_chr.tsv" \
  "${OUT}/01_groups/contig_preferred_chr.tsv" \
  "${CONTIG_MERGE_DIST}" \
  "${GROUP_MERGE_DIST}" \
  "${OUT}/01_groups/contig_groups.tsv" \
  "${OUT}/01_groups/group_blocks.tsv" \
  "${OUT}/01_groups/contig_merged_blocks.tsv"

########################################
# Step 4. Coverage labels
########################################
cat > "${OUT}/scripts/03_label_cov.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($csv, $extreme_cut, $out) = @ARGV;
die unless @ARGV == 3;

open my $IN, "<", $csv or die "Cannot open $csv: $!";
open my $OUT, ">", $out or die "Cannot write $out: $!";
<$IN>;

print $OUT join("\t", qw(contig perc_low perc_hap perc_dip perc_high cov_label)), "\n";

while (<$IN>) {
    chomp; s/\r$//;
    next if /^\s*$/;
    my @f = split /,/, $_;
    next unless @f >= 9;

    my ($contig,$reassign,$bases_hap_dip,$bases_low_high,$bases_all,$plow,$phap,$pdip,$phigh)=@f[0..8];
    $plow += 0; $phap += 0; $pdip += 0; $phigh += 0;

    my $label = "MIXED";
    if (($plow + $phigh) >= $extreme_cut) {
        $label = "REMOVE_EXTREME";
    } elsif ($phap > $pdip) {
        $label = "HAPLIKE";
    } else {
        $label = "PRIMARYLIKE";
    }

    print $OUT join("\t",$contig,$plow,$phap,$pdip,$phigh,$label), "\n";
}
close $IN;
close $OUT;
PERL
chmod +x "${OUT}/scripts/03_label_cov.pl"

perl "${OUT}/scripts/03_label_cov.pl" \
  "${COVCSV}" "${EXTREME_CUT}" \
  "${OUT}/03_tables/cov_labels.tsv"

########################################
# Step 5. Unique target contribution
########################################
cat > "${OUT}/scripts/04_unique_target_bp.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($hits_tsv, $group_tsv, $merge_dist, $min_unique_bp, $out) = @ARGV;
die unless @ARGV == 5;

my %contig2group;
open my $G, "<", $group_tsv or die "Cannot open $group_tsv: $!";
<$G>;
while (<$G>) {
    chomp;
    my ($contig,$gid,$chr,$gs,$ge)=split /\t/;
    $contig2group{$contig} = $gid;
}
close $G;

my %group_hits;
open my $IN, "<", $hits_tsv or die "Cannot open $hits_tsv: $!";
<$IN>;
while (<$IN>) {
    chomp;
    my ($contig,$qlen,$qs,$qe,$strand,$chr,$tlen,$ts,$te,$match,$aln,$mapq)=split /\t/;
    my $gid = $contig2group{$contig};
    next unless $gid;
    push @{ $group_hits{$gid}{$contig} }, [$ts,$te];
}
close $IN;

sub merge_intervals {
    my ($dist, @in) = @_;
    @in = sort { $a->[0] <=> $b->[0] || $a->[1] <=> $b->[1] } @in;
    return () unless @in;
    my @m;
    my ($s,$e)=@{ shift @in };
    for my $x (@in) {
        my ($a,$b)=@$x;
        if ($a <= $e + $dist) { $e = $b if $b > $e; }
        else { push @m, [$s,$e]; ($s,$e)=($a,$b); }
    }
    push @m, [$s,$e];
    return @m;
}

sub interval_len {
    my ($arr)=@_;
    my $n=0;
    $n += $_->[1]-$_->[0] for @$arr;
    return $n;
}

sub subtract_union {
    my ($self,$other)=@_;
    my @out;
    for my $iv (@$self) {
        my ($s,$e)=@$iv;
        my @pieces = ([$s,$e]);
        for my $ov (@$other) {
            my ($os,$oe)=@$ov;
            my @next;
            for my $p (@pieces) {
                my ($ps,$pe)=@$p;
                if ($oe <= $ps || $os >= $pe) {
                    push @next, [$ps,$pe];
                } else {
                    push @next, [$ps,$os] if $os > $ps;
                    push @next, [$oe,$pe] if $oe < $pe;
                }
            }
            @pieces = @next;
            last unless @pieces;
        }
        push @out, @pieces;
    }
    return @out;
}

open my $OUT, ">", $out or die "Cannot write $out: $!";
print $OUT join("\t", qw(group_id contig target_bp unique_target_bp unique_frac)), "\n";

for my $gid (sort keys %group_hits) {
    my %merged;
    for my $c (keys %{ $group_hits{$gid} }) {
        $merged{$c} = [ merge_intervals($merge_dist, @{ $group_hits{$gid}{$c} }) ];
    }

    for my $c (sort keys %merged) {
        my @others;
        for my $d (keys %merged) {
            next if $d eq $c;
            push @others, @{ $merged{$d} };
        }
        @others = merge_intervals($merge_dist, @others);

        my @uniq = subtract_union($merged{$c}, \@others);
        @uniq = grep { ($_->[1] - $_->[0]) >= $min_unique_bp } @uniq;

        my $tot  = interval_len($merged{$c});
        my $uni  = interval_len(\@uniq);
        my $frac = $tot > 0 ? sprintf("%.4f", $uni / $tot) : 0;

        print $OUT join("\t",$gid,$c,$tot,$uni,$frac), "\n";
    }
}
close $OUT;
PERL
chmod +x "${OUT}/scripts/04_unique_target_bp.pl"

perl "${OUT}/scripts/04_unique_target_bp.pl" \
  "${OUT}/01_groups/kept_hits_same_chr.tsv" \
  "${OUT}/01_groups/contig_groups.tsv" \
  "${GROUP_MERGE_DIST}" "${UNIQUE_BP_KEEP}" \
  "${OUT}/03_tables/unique_target.tsv"

########################################
# Step 6. One FASTA per contig
########################################
echo "[6/8] Writing one FASTA per contig..."
cat > "${OUT}/scripts/05_write_single_contig_fastas.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($asm_fa, $outdir) = @ARGV;
die unless @ARGV == 2;

open my $IN, "<", $asm_fa or die "Cannot open assembly fasta $asm_fa: $!";
my ($id, $seq) = ("", "");

while (<$IN>) {
    chomp;
    if (/^>(\S+)/) {
        if ($id ne "") {
            open my $O, ">", "$outdir/$id.fa" or die "Cannot write $outdir/$id.fa: $!";
            print $O ">$id\n$seq\n";
            close $O;
        }
        $id = $1;
        $seq = "";
    } else {
        $seq .= $_;
    }
}
if ($id ne "") {
    open my $O, ">", "$outdir/$id.fa" or die "Cannot write $outdir/$id.fa: $!";
    print $O ">$id\n$seq\n";
    close $O;
}
close $IN;
PERL
chmod +x "${OUT}/scripts/05_write_single_contig_fastas.pl"

perl "${OUT}/scripts/05_write_single_contig_fastas.pl" \
  "${ASM}" \
  "${OUT}/06_contig_fastas"

########################################
# Step 7. Make pair list and run pairwise minimap2
########################################
echo "[7/8] Building within-group contig pairs..."
cat > "${OUT}/scripts/06_make_pairs.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($group_tsv, $contig_dir, $out_pairs) = @ARGV;
die unless @ARGV == 3;

my %fasta_len;
for my $f (glob("$contig_dir/*.fa")) {
    my ($id) = $f =~ /\/([^\/]+)\.fa$/;
    open my $IN, "<", $f or die "Cannot open $f: $!";
    my $seq = "";
    while (<$IN>) {
        chomp;
        next if /^>/;
        $seq .= $_;
    }
    close $IN;
    $fasta_len{$id} = length($seq);
}

my %groups;
open my $G, "<", $group_tsv or die "Cannot open $group_tsv: $!";
<$G>;
while (<$G>) {
    chomp;
    my ($c,$gid,$chr,$gs,$ge)=split /\t/;
    push @{ $groups{$gid} }, $c;
}
close $G;

open my $OUT, ">", $out_pairs or die "Cannot write $out_pairs: $!";
print $OUT join("\t", qw(group_id query_contig target_contig query_fa target_fa qlen tlen)), "\n";

my %seen_pair;

for my $gid (sort keys %groups) {
    my @c = @{ $groups{$gid} };
    next if @c < 2;

    for my $i (0..$#c-1) {
        for my $j ($i+1..$#c) {
            my ($a,$b) = ($c[$i], $c[$j]);
            my ($qa,$ta) = $fasta_len{$a} <= $fasta_len{$b} ? ($a,$b) : ($b,$a);

            my $key = join("\t", $qa, $ta);
            next if $seen_pair{$key}++;

            print $OUT join("\t",
              $gid,
              $qa,
              $ta,
              "$contig_dir/$qa.fa",
              "$contig_dir/$ta.fa",
              $fasta_len{$qa},
              $fasta_len{$ta}
            ), "\n";
        }
    }
}
close $OUT;
PERL
chmod +x "${OUT}/scripts/06_make_pairs.pl"

perl "${OUT}/scripts/06_make_pairs.pl" \
  "${OUT}/01_groups/contig_groups.tsv" \
  "${OUT}/06_contig_fastas" \
  "${OUT}/02_pairs/pairs.tsv"

tail -n +2 "${OUT}/02_pairs/pairs.tsv" > "${OUT}/tmp/pairs.body.tsv"

run_pair() {
  local gid="$1"
  local q="$2"
  local t="$3"
  local qfa="$4"
  local tfa="$5"
  local qlen="$6"
  local tlen="$7"

  minimap2 -t 1 -x "${PAIR_PRESET}" "$tfa" "$qfa" > "${OUT}/02_pairs/${gid}__${q}__vs__${t}.paf"
}
export -f run_pair
export OUT PAIR_PRESET

echo "[7/8] Running pairwise within-group minimap2..."
if command -v parallel >/dev/null 2>&1; then
  parallel -j "${PARALLEL_JOBS}" --colsep '\t' \
    run_pair {1} {2} {3} {4} {5} {6} {7} :::: "${OUT}/tmp/pairs.body.tsv"
else
  while IFS=$'\t' read -r gid q t qfa tfa qlen tlen; do
    run_pair "$gid" "$q" "$t" "$qfa" "$tfa" "$qlen" "$tlen"
  done < "${OUT}/tmp/pairs.body.tsv"
fi

find  ${OUT}/02_pairs -name "*paf" |grep -v all_pairs.paf |while read id ;do cat $id;done > "${OUT}/02_pairs/all_pairs.paf"


########################################
# Step 8. Summaries and final table
########################################
cat > "${OUT}/scripts/07_pairwise_summary.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($paf, $min_mapq, $min_aln, $out) = @ARGV;
die unless @ARGV == 4;

my %best_target_for_query;

open my $IN, "<", $paf or die "Cannot open $paf: $!";
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    next unless @f >= 12;

    my ($q,$qlen,$qs,$qe,$strand,$t,$tlen,$ts,$te,$match,$alen,$mapq)=@f[0..11];
    next if $mapq < $min_mapq;
    next if $alen < $min_aln;

    my $qcov = ($qe-$qs)/$qlen;

    if (!exists $best_target_for_query{$q} || $qcov > $best_target_for_query{$q}{qcov}) {
        $best_target_for_query{$q} = {
            target => $t,
            qcov   => $qcov,
            qspan  => ($qe-$qs)
        };
    }
}
close $IN;

open my $OUT, ">", $out or die "Cannot write $out: $!";
print $OUT join("\t", qw(query_contig best_longer_target best_query_covered_frac best_query_covered_bp)), "\n";

for my $q (sort keys %best_target_for_query) {
    print $OUT join("\t",
      $q,
      $best_target_for_query{$q}{target},
      sprintf("%.4f",$best_target_for_query{$q}{qcov}),
      $best_target_for_query{$q}{qspan}
    ), "\n";
}
close $OUT;
PERL
chmod +x "${OUT}/scripts/07_pairwise_summary.pl"

perl "${OUT}/scripts/07_pairwise_summary.pl" \
  "${OUT}/02_pairs/all_pairs.paf" \
  "${MIN_MAPQ}" "${MIN_ALN}" \
  "${OUT}/03_tables/pairwise_summary.tsv"

cat > "${OUT}/scripts/08_final_table.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($pref_chr, $groups, $cov, $uniq, $pairsum, $uniq_keep_frac, $uniq_keep_bp, $self_qcov_purge, $out) = @ARGV;
die unless @ARGV == 9;

my (%chr,%gid,%cov,%uniq,%pair);

open my $A, "<", $pref_chr or die "Cannot open $pref_chr: $!";
<$A>;
while (<$A>) {
    chomp;
    my ($c,$chrn,$span,$aln)=split /\t/;
    $chr{$c} = [$chrn,$span,$aln];
}
close $A;

open my $B, "<", $groups or die "Cannot open $groups: $!";
<$B>;
while (<$B>) {
    chomp;
    my ($c,$g,$chrn,$gs,$ge)=split /\t/;
    $gid{$c} = [$g,$chrn,$gs,$ge];
}
close $B;

open my $C, "<", $cov or die "Cannot open $cov: $!";
<$C>;
while (<$C>) {
    chomp;
    my ($c,$plow,$phap,$pdip,$phigh,$label)=split /\t/;
    $cov{$c} = [$plow,$phap,$pdip,$phigh,$label];
}
close $C;

open my $D, "<", $uniq or die "Cannot open $uniq: $!";
<$D>;
while (<$D>) {
    chomp;
    my ($g,$c,$tbp,$ubp,$ufrac)=split /\t/;
    $uniq{$c} = [$tbp,$ubp,$ufrac];
}
close $D;

open my $E, "<", $pairsum or die "Cannot open $pairsum: $!";
<$E>;
while (<$E>) {
    chomp;
    my ($q,$best,$frac,$bp)=split /\t/;
    $pair{$q} = [$best,$frac,$bp];
}
close $E;

open my $OUT, ">", $out or die "Cannot write $out: $!";
print $OUT join("\t", qw(
contig preferred_chr group_id cov_label perc_low perc_hap perc_dip perc_high
target_bp unique_target_bp unique_frac best_longer_target best_query_covered_frac final_label
)), "\n";

for my $c (sort keys %chr) {
    my ($chrn) = @{ $chr{$c} };
    my ($g)    = exists $gid{$c} ? @{ $gid{$c} }[0] : ("NA");
    my ($plow,$phap,$pdip,$phigh,$clab) = exists $cov{$c} ? @{ $cov{$c} } : (0,0,0,0,"NA");
    my ($tbp,$ubp,$ufrac) = exists $uniq{$c} ? @{ $uniq{$c} } : (0,0,0);
    my ($best,$bcov) = exists $pair{$c} ? @{ $pair{$c} }[0,1] : ("NA",0);

    my $final = "REVIEW";
    if ($clab eq "REMOVE_EXTREME") {
        $final = "REMOVE_EXTREME";
    } elsif ($ubp >= $uniq_keep_bp || $ufrac >= $uniq_keep_frac) {
        $final = "KEEP_PARTIAL_UNIQUE";
    } elsif ($clab eq "PRIMARYLIKE") {
        $final = "KEEP_PRIMARY";
    } elsif ($clab eq "HAPLIKE" && $bcov >= $self_qcov_purge) {
        $final = "PURGE_CANDIDATE";
    }

    print $OUT join("\t",
      $c,$chrn,$g,$clab,$plow,$phap,$pdip,$phigh,
      $tbp,$ubp,$ufrac,$best,$bcov,$final
    ), "\n";
}
close $OUT;
PERL
chmod +x "${OUT}/scripts/08_final_table.pl"

perl "${OUT}/scripts/08_final_table.pl" \
  "${OUT}/01_groups/contig_preferred_chr.tsv" \
  "${OUT}/01_groups/contig_groups.tsv" \
  "${OUT}/03_tables/cov_labels.tsv" \
  "${OUT}/03_tables/unique_target.tsv" \
  "${OUT}/03_tables/pairwise_summary.tsv" \
  "${UNIQUE_FRAC_KEEP}" "${UNIQUE_BP_KEEP}" "${SELF_QCOV_PURGE}" \
  "${OUT}/03_tables/final_decision_table.tsv"

echo "[done] Final table:"
echo "  ${OUT}/03_tables/final_decision_table.tsv"
