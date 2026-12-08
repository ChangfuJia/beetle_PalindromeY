#!/usr/bin/env bash
set -euo pipefail

WORKDIR=""
ASM=""
SEG=""
OUTDIR=""
PRIMARY_PATTERN="PRIMARY"

MIN_BLOCK_BP=5000
MERGE_DIST=10000

BAD_MIN_BP=2000
BAD_DIST_FROM_MAIN=50000
BAD_OTHER_COVER_BP=5000

usage() {
cat <<EOF
Usage:
  bash trim_overlap_blocks_v3.sh \
    -w WORKDIR \
    -a assembly.fa \
    -s rescue_segments.tsv \
    -o OUTDIR \
    [options]

Required:
  -w   Existing main pipeline workdir
  -a   Original assembly fasta
  -s   rescue_segments.tsv
  -o   Output directory

Optional:
  -p   grep-like pattern used to define primary from final_decision_table [default: PRIMARY]
  -m   Minimum NCBI overlap block bp for overlap arbitration [default: 5000]
  -d   Merge nearby trim intervals on query [default: 10000]
  -x   Minimum bad-middle hit bp [default: 2000]
  -y   Max allowed target distance from main chain before calling off-main-chain [default: 50000]
  -z   Minimum bp covered by other kept contigs before trimming a bad-middle block [default: 5000]

Example:
  bash trim_overlap_blocks_v3.sh \
    -w FA_250PM_CELL1_merged_auto \
    -a FA_250PM_CELL1_merged.bp.hap1.p_ctg.filter.fa \
    -s rescue_iter1/01_tables/rescue_segments.tsv \
    -o trim_v3_round1 \
    -p PRIMARY \
    -m 5000 \
    -d 10000 \
    -x 2000 \
    -y 50000 \
    -z 5000
EOF
}

while getopts ":w:a:s:o:p:m:d:x:y:z:h" opt; do
  case $opt in
    w) WORKDIR="$OPTARG" ;;
    a) ASM="$OPTARG" ;;
    s) SEG="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    p) PRIMARY_PATTERN="$OPTARG" ;;
    m) MIN_BLOCK_BP="$OPTARG" ;;
    d) MERGE_DIST="$OPTARG" ;;
    x) BAD_MIN_BP="$OPTARG" ;;
    y) BAD_DIST_FROM_MAIN="$OPTARG" ;;
    z) BAD_OTHER_COVER_BP="$OPTARG" ;;
    h) usage; exit 0 ;;
    \?) echo "Unknown option: -$OPTARG" >&2; usage; exit 1 ;;
    :) echo "Option -$OPTARG requires an argument." >&2; usage; exit 1 ;;
  esac
done

[[ -n "$WORKDIR" && -n "$ASM" && -n "$SEG" && -n "$OUTDIR" ]] || { usage; exit 1; }

WORKDIR=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$WORKDIR")
ASM=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$ASM")
SEG=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$SEG")
OUTDIR=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$OUTDIR")

FINAL="${WORKDIR}/03_tables/final_decision_table.tsv"
HITS="${WORKDIR}/01_groups/kept_hits_same_chr.tsv"
FULLPAF="${WORKDIR}/00_refalign/asm_vs_ncbi.paf"
PREFCHR="${WORKDIR}/01_groups/contig_preferred_chr.tsv"

[[ -f "$FINAL" ]] || { echo "Missing: $FINAL" >&2; exit 1; }
[[ -f "$HITS" ]] || { echo "Missing: $HITS" >&2; exit 1; }
[[ -f "$FULLPAF" ]] || { echo "Missing: $FULLPAF" >&2; exit 1; }
[[ -f "$PREFCHR" ]] || { echo "Missing: $PREFCHR" >&2; exit 1; }
[[ -f "$ASM" ]] || { echo "Missing: $ASM" >&2; exit 1; }
[[ -f "$SEG" ]] || { echo "Missing: $SEG" >&2; exit 1; }

mkdir -p "${OUTDIR}"/{scripts,01_tables,02_logs}

########################################
# Step 1. make primary.id, rescue.id, final_keep.id, and score table
########################################
cat > "${OUTDIR}/scripts/01_make_keep_and_scores.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($final_table, $primary_pattern, $rescue_seg, $out_primary, $out_rescue, $out_keep, $out_scores) = @ARGV;
die "usage: $0 final_decision_table.tsv PRIMARY_PATTERN rescue_segments.tsv primary.id rescue.id final_keep.id keep_scores.tsv\n"
  unless @ARGV == 7;

my (%primary, %rescue, %keep);

open my $IN, "<", $final_table or die "Cannot open $final_table: $!";
my $hdr = <$IN>;
chomp $hdr;
my @h = split /\t/, $hdr;
my %idx;
for my $i (0..$#h) { $idx{$h[$i]} = $i; }

for my $need (qw(contig perc_hap perc_dip perc_low perc_high target_bp unique_target_bp unique_frac best_query_covered_frac final_label)) {
    die "Missing column $need in $final_table\n" unless exists $idx{$need};
}

my %scores;
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    my $line = $_;
    my $c = $f[$idx{"contig"}];

    my $phap  = $f[$idx{"perc_hap"}] + 0;
    my $pdip  = $f[$idx{"perc_dip"}] + 0;
    my $plow  = $f[$idx{"perc_low"}] + 0;
    my $phigh = $f[$idx{"perc_high"}] + 0;
    my $tbp   = $f[$idx{"target_bp"}] + 0;
    my $ubp   = $f[$idx{"unique_target_bp"}] + 0;
    my $ufrac = $f[$idx{"unique_frac"}] + 0;
    my $bcov  = $f[$idx{"best_query_covered_frac"}] + 0;
    my $label = $f[$idx{"final_label"}];

    my $priority = ($line =~ /$primary_pattern/) ? 1000 : 0;

    my $rep_score =
        $priority
      + 3 * $pdip
      - 2 * $phap
      - 2 * ($plow + $phigh)
      + 2 * (100 * $ufrac)
      + 0.00002 * $tbp
      - 100 * $bcov;

    $scores{$c} = [$label, $rep_score, $pdip, $phap, $tbp, $ubp, $ufrac, $bcov];

    if ($line =~ /$primary_pattern/) {
        $primary{$c} = 1;
        $keep{$c} = 1;
    }
}
close $IN;

open my $R, "<", $rescue_seg or die "Cannot open $rescue_seg: $!";
my $rh = <$R>;
chomp $rh;
my @hh = split /\t/, $rh;
my %ridx;
for my $i (0..$#hh) { $ridx{$hh[$i]} = $i; }
die "Need rescue_contig column in $rescue_seg\n" unless exists $ridx{"rescue_contig"};

while (<$R>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    my $c = $f[$ridx{"rescue_contig"}];
    next unless defined $c && $c ne "";
    $rescue{$c} = 1;
    $keep{$c} = 1;
}
close $R;

open my $P, ">", $out_primary or die $!;
print $P "$_\n" for sort keys %primary;
close $P;

open my $RR, ">", $out_rescue or die $!;
print $RR "$_\n" for sort keys %rescue;
close $RR;

open my $K, ">", $out_keep or die $!;
print $K "$_\n" for sort keys %keep;
close $K;

open my $S, ">", $out_scores or die $!;
print $S join("\t", qw(contig final_label rep_score perc_dip perc_hap target_bp unique_target_bp unique_frac best_query_covered_frac)), "\n";
for my $c (sort keys %keep) {
    my @v = exists $scores{$c} ? @{$scores{$c}} : ("NA",0,0,0,0,0,0,0);
    print $S join("\t", $c, @v), "\n";
}
close $S;
PERL
chmod +x "${OUTDIR}/scripts/01_make_keep_and_scores.pl"

perl "${OUTDIR}/scripts/01_make_keep_and_scores.pl" \
  "$FINAL" \
  "$PRIMARY_PATTERN" \
  "$SEG" \
  "${OUTDIR}/01_tables/primary.id" \
  "${OUTDIR}/01_tables/rescue.id" \
  "${OUTDIR}/01_tables/final_keep.id" \
  "${OUTDIR}/01_tables/final_keep_scores.tsv"

########################################
# Step 2. overlap block arbitration
########################################
cat > "${OUTDIR}/scripts/02_overlap_block_trim.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($hits_tsv, $keep_list, $score_tsv, $min_block_bp, $merge_dist, $out_blocks, $out_report, $out_trim) = @ARGV;
die "usage: $0 kept_hits_same_chr.tsv final_keep.id final_keep_scores.tsv min_block_bp merge_dist overlap_blocks.tsv trim_report.tsv contig_trim_intervals.tsv\n"
  unless @ARGV == 8;

my %keep;
open my $K, "<", $keep_list or die "Cannot open $keep_list: $!";
while (<$K>) {
    chomp;
    next if /^\s*$/;
    $keep{$_} = 1;
}
close $K;

my %score;
open my $S, "<", $score_tsv or die "Cannot open $score_tsv: $!";
<$S>;
while (<$S>) {
    chomp;
    next if /^\s*$/;
    my ($c, $label, $rep_score, $pdip, $phap, $tbp, $ubp, $ufrac, $bcov) = split /\t/;
    $score{$c} = $rep_score + 0;
}
close $S;

my %hits;
open my $IN, "<", $hits_tsv or die "Cannot open $hits_tsv: $!";
<$IN>;
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my ($contig, $qlen, $qs, $qe, $strand, $chr, $tlen, $ts, $te, $match, $alen, $mapq) = split /\t/;
    next unless $keep{$contig};
    push @{ $hits{$chr}{$contig} }, [$qs, $qe, $ts, $te, $qlen];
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

sub intersect_segments {
    my ($a, $b) = @_;
    my @out;
    for my $x (@$a) {
        my ($xs, $xe) = @$x;
        for my $y (@$b) {
            my ($ys, $ye) = @$y;
            my $s = $xs > $ys ? $xs : $ys;
            my $e = $xe < $ye ? $xe : $ye;
            push @out, [$s, $e] if $e > $s;
        }
    }
    return @out;
}

sub interval_len {
    my ($arr) = @_;
    my $n = 0;
    $n += $_->[1] - $_->[0] for @$arr;
    return $n;
}

my %target_blocks;
for my $chr (keys %hits) {
    for my $contig (keys %{ $hits{$chr} }) {
        my @t = map { [$_->[2], $_->[3]] } @{ $hits{$chr}{$contig} };
        $target_blocks{$chr}{$contig} = [ merge_intervals(0, @t) ];
    }
}

my %all_blocks;
for my $chr (keys %target_blocks) {
    my @all;
    for my $contig (keys %{ $target_blocks{$chr} }) {
        push @all, @{ $target_blocks{$chr}{$contig} };
    }
    $all_blocks{$chr} = [ merge_intervals(0, @all) ];
}

open my $OB, ">", $out_blocks or die "Cannot write $out_blocks: $!";
print $OB join("\t", qw(block_id chr start end len n_contigs winner)), "\n";

open my $OR, ">", $out_report or die "Cannot write $out_report: $!";
print $OR join("\t", qw(
block_id chr start end len winner loser
winner_bp loser_bp winner_rep_score loser_rep_score
loser_qstart loser_qend trim_bp
)), "\n";

my %trim;
my $bid = 0;

for my $chr (sort keys %all_blocks) {
    for my $blk (@{ $all_blocks{$chr} }) {
        my ($bs, $be) = @$blk;
        my $blen = $be - $bs;
        next if $blen < $min_block_bp;

        my @block_iv = ([$bs, $be]);

        my @members;
        my %member_stats;
        for my $contig (keys %{ $target_blocks{$chr} }) {
            my @is = intersect_segments($target_blocks{$chr}{$contig}, \@block_iv);
            my $olen = interval_len(\@is);
            next if $olen <= 0;
            my $nseg = scalar(@is);
            push @members, $contig;
            $member_stats{$contig} = [$olen, $nseg];
        }

        next if @members < 2;

        @members = sort {
            $member_stats{$b}[0] <=> $member_stats{$a}[0]
            ||
            (exists $score{$b} ? $score{$b} : 0) <=> (exists $score{$a} ? $score{$a} : 0)
            ||
            $member_stats{$a}[1] <=> $member_stats{$b}[1]
        } @members;

        my $winner = $members[0];
        $bid++;
        my $block_id = "B$bid";

        print $OB join("\t",
            $block_id, $chr, $bs, $be, $blen, scalar(@members), $winner
        ), "\n";

        for my $lose (@members[1..$#members]) {
            for my $h (@{ $hits{$chr}{$lose} }) {
                my ($qs, $qe, $ts, $te, $qlen) = @$h;
                my $os = $ts > $bs ? $ts : $bs;
                my $oe = $te < $be ? $te : $be;
                next unless $oe > $os;
                my $olen = $oe - $os;
                next if $olen < $min_block_bp;

                my $frac_s = ($os - $ts) / (($te - $ts) || 1);
                my $frac_e = ($oe - $ts) / (($te - $ts) || 1);
                my $lqs = int($qs + $frac_s * ($qe - $qs));
                my $lqe = int($qs + $frac_e * ($qe - $qs));
                next unless $lqe > $lqs;

                push @{ $trim{$lose} }, [$lqs, $lqe];

                print $OR join("\t",
                    $block_id, $chr, $bs, $be, $blen, $winner, $lose,
                    $member_stats{$winner}[0],
                    $member_stats{$lose}[0],
                    (exists $score{$winner} ? $score{$winner} : 0),
                    (exists $score{$lose} ? $score{$lose} : 0),
                    $lqs, $lqe, ($lqe - $lqs)
                ), "\n";
            }
        }
    }
}
close $OB;
close $OR;

open my $OT, ">", $out_trim or die "Cannot write $out_trim: $!";
print $OT join("\t", qw(contig trim_start trim_end trim_bp)), "\n";
for my $c (sort keys %trim) {
    my @m = merge_intervals($merge_dist, @{ $trim{$c} });
    for my $iv (@m) {
        my ($s, $e) = @$iv;
        next unless $e > $s;
        print $OT join("\t", $c, $s, $e, ($e - $s)), "\n";
    }
}
close $OT;
PERL
chmod +x "${OUTDIR}/scripts/02_overlap_block_trim.pl"

perl "${OUTDIR}/scripts/02_overlap_block_trim.pl" \
  "$HITS" \
  "${OUTDIR}/01_tables/final_keep.id" \
  "${OUTDIR}/01_tables/final_keep_scores.tsv" \
  "$MIN_BLOCK_BP" \
  "$MERGE_DIST" \
  "${OUTDIR}/01_tables/overlap_blocks.tsv" \
  "${OUTDIR}/01_tables/trim_report_overlap.tsv" \
  "${OUTDIR}/01_tables/contig_trim_intervals_overlap.tsv"

########################################
# Step 2b. bad-middle trimming using FULL PAF
########################################
cat > "${OUTDIR}/scripts/02b_bad_middle_trim.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($full_paf, $pref_chr_tsv, $keep_list, $bad_min_bp, $bad_dist_from_main, $bad_other_cover_bp, $merge_dist, $out_report, $out_trim) = @ARGV;
die "usage: $0 asm_vs_ncbi.paf contig_preferred_chr.tsv final_keep.id bad_min_bp bad_dist_from_main bad_other_cover_bp merge_dist bad_middle_report.tsv contig_trim_intervals_bad.tsv\n"
  unless @ARGV == 9;

my %keep;
open my $K, "<", $keep_list or die "Cannot open $keep_list: $!";
while (<$K>) {
    chomp;
    next if /^\s*$/;
    $keep{$_} = 1;
}
close $K;

my %prefchr;
open my $P, "<", $pref_chr_tsv or die "Cannot open $pref_chr_tsv: $!";
<$P>;
while (<$P>) {
    chomp;
    next if /^\s*$/;
    my ($c,$chr,$span,$aln) = split /\t/;
    $prefchr{$c} = $chr;
}
close $P;

# all kept hits from full paf
my %hits;
open my $IN, "<", $full_paf or die "Cannot open $full_paf: $!";
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    next unless @f >= 12;
    my ($q,$qlen,$qs,$qe,$strand,$t,$tlen,$ts,$te,$match,$alen,$mapq) = @f[0..11];
    next unless $keep{$q};
    next if $alen < $bad_min_bp;
    push @{ $hits{$q} }, [$qs,$qe,$t,$ts,$te,$alen,$mapq];
}
close $IN;

sub merge_intervals {
    my ($dist, @in) = @_;
    @in = sort { $a->[0] <=> $b->[0] || $a->[1] <=> $b->[1] } @in;
    return () unless @in;
    my @m;
    my ($s,$e) = @{ shift @in };
    for my $x (@in) {
        my ($a,$b) = @$x;
        if ($a <= $e + $dist) {
            $e = $b if $b > $e;
        } else {
            push @m, [$s,$e];
            ($s,$e) = ($a,$b);
        }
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

sub intersect_len {
    my ($a,$b)=@_;
    my $sum=0;
    for my $x (@$a) {
        my ($xs,$xe)=@$x;
        for my $y (@$b) {
            my ($ys,$ye)=@$y;
            my $s = $xs > $ys ? $xs : $ys;
            my $e = $xe < $ye ? $xe : $ye;
            $sum += ($e-$s) if $e>$s;
        }
    }
    return $sum;
}

# build kept target blocks by chr for "other kept contigs cover this region?"
my %kept_target_chr;
for my $c (keys %hits) {
    for my $h (@{ $hits{$c} }) {
        my ($qs,$qe,$t,$ts,$te,$alen,$mapq)=@$h;
        push @{ $kept_target_chr{$t} }, [$ts,$te,$c];
    }
}

open my $OR, ">", $out_report or die "Cannot write $out_report: $!";
print $OR join("\t", qw(contig preferred_chr bad_chr bad_tstart bad_tend bad_bp reason qstart qend trim_bp other_cover_bp)), "\n";

my %trim;

for my $c (sort keys %hits) {
    next unless exists $prefchr{$c};
    my $main_chr = $prefchr{$c};

    # define main target range on preferred chr
    my @main_pref = grep { $_->[2] eq $main_chr } @{ $hits{$c} };
    next unless @main_pref;

    my $main_min = $main_pref[0][3];
    my $main_max = $main_pref[0][4];
    for my $h (@main_pref) {
        $main_min = $h->[3] if $h->[3] < $main_min;
        $main_max = $h->[4] if $h->[4] > $main_max;
    }

    for my $h (@{ $hits{$c} }) {
        my ($qs,$qe,$t,$ts,$te,$alen,$mapq)=@$h;
        my $reason = "";

        if ($t ne $main_chr) {
            $reason = "OFF_CHR";
        } elsif ($te < $main_min - $bad_dist_from_main || $ts > $main_max + $bad_dist_from_main) {
            $reason = "FAR_FROM_MAIN_CHAIN";
        } else {
            next;
        }

        my @bad_iv = ([$ts,$te]);
        my @others;
        if (exists $kept_target_chr{$t}) {
            for my $x (@{ $kept_target_chr{$t} }) {
                my ($xs,$xe,$xc)=@$x;
                next if $xc eq $c;
                push @others, [$xs,$xe];
            }
        }
        @others = merge_intervals(0,@others);
        my $other_cover_bp = intersect_len(\@bad_iv, \@others);

        next if $other_cover_bp < $bad_other_cover_bp;

        push @{ $trim{$c} }, [$qs,$qe];
        print $OR join("\t", $c, $main_chr, $t, $ts, $te, ($te-$ts), $reason, $qs, $qe, ($qe-$qs), $other_cover_bp), "\n";
    }
}
close $OR;

open my $OT, ">", $out_trim or die "Cannot write $out_trim: $!";
print $OT join("\t", qw(contig trim_start trim_end trim_bp)), "\n";
for my $c (sort keys %trim) {
    my @m = merge_intervals($merge_dist, @{ $trim{$c} });
    for my $iv (@m) {
        my ($s,$e)=@$iv;
        next unless $e>$s;
        print $OT join("\t", $c, $s, $e, ($e-$s)), "\n";
    }
}
close $OT;
PERL
chmod +x "${OUTDIR}/scripts/02b_bad_middle_trim.pl"

perl "${OUTDIR}/scripts/02b_bad_middle_trim.pl" \
  "$FULLPAF" \
  "$PREFCHR" \
  "${OUTDIR}/01_tables/final_keep.id" \
  "$BAD_MIN_BP" \
  "$BAD_DIST_FROM_MAIN" \
  "$BAD_OTHER_COVER_BP" \
  "$MERGE_DIST" \
  "${OUTDIR}/01_tables/bad_middle_report.tsv" \
  "${OUTDIR}/01_tables/contig_trim_intervals_bad.tsv"

########################################
# Step 2c. merge trim intervals from overlap + bad-middle
########################################
cat > "${OUTDIR}/scripts/02c_merge_trim_tables.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($trim1, $trim2, $out) = @ARGV;
die "usage: $0 contig_trim_intervals_overlap.tsv contig_trim_intervals_bad.tsv merged_trim.tsv\n"
  unless @ARGV == 3;

open my $OUT, ">", $out or die "Cannot write $out: $!";
print $OUT join("\t", qw(contig trim_start trim_end trim_bp)), "\n";

for my $f ($trim1, $trim2) {
    open my $IN, "<", $f or die "Cannot open $f: $!";
    <$IN>;
    while (<$IN>) {
        print $OUT $_;
    }
    close $IN;
}
close $OUT;
PERL
chmod +x "${OUTDIR}/scripts/02c_merge_trim_tables.pl"

perl "${OUTDIR}/scripts/02c_merge_trim_tables.pl" \
  "${OUTDIR}/01_tables/contig_trim_intervals_overlap.tsv" \
  "${OUTDIR}/01_tables/contig_trim_intervals_bad.tsv" \
  "${OUTDIR}/01_tables/contig_trim_intervals.tsv"

########################################
# Step 3. trim fasta
########################################
cat > "${OUTDIR}/scripts/03_trim_fasta.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($asm_fa, $keep_list, $trim_tsv, $out_fa, $out_summary) = @ARGV;
die "usage: $0 assembly.fa final_keep.id contig_trim_intervals.tsv trimmed_keep.fa trim_summary.tsv\n"
  unless @ARGV == 5;

my %keep;
open my $K, "<", $keep_list or die "Cannot open $keep_list: $!";
while (<$K>) {
    chomp;
    next if /^\s*$/;
    $keep{$_} = 1;
}
close $K;

my %trim;
open my $T, "<", $trim_tsv or die "Cannot open $trim_tsv: $!";
<$T>;
while (<$T>) {
    chomp;
    next if /^\s*$/;
    my ($c, $s, $e, $bp) = split /\t/;
    push @{ $trim{$c} }, [$s, $e];
}
close $T;

sub merge_intervals {
    my (@in) = @_;
    @in = sort { $a->[0] <=> $b->[0] || $a->[1] <=> $b->[1] } @in;
    return () unless @in;
    my @m;
    my ($s, $e) = @{ shift @in };
    for my $x (@in) {
        my ($a, $b) = @$x;
        if ($a <= $e) {
            $e = $b if $b > $e;
        } else {
            push @m, [$s, $e];
            ($s, $e) = ($a, $b);
        }
    }
    push @m, [$s, $e];
    return @m;
}

open my $IN, "<", $asm_fa or die "Cannot open $asm_fa: $!";
open my $OUT, ">", $out_fa or die "Cannot write $out_fa: $!";
open my $SUM, ">", $out_summary or die "Cannot write $out_summary: $!";

print $SUM join("\t", qw(contig orig_len trimmed_bp final_len kept)), "\n";

my ($id, $seq) = ("", "");

my $flush = sub {
    return if $id eq "";
    return unless $keep{$id};

    my $orig_len = length($seq);
    my $newseq = $seq;
    my $trimmed_bp = 0;

    if (exists $trim{$id}) {
        my @m = merge_intervals(@{ $trim{$id} });
        my @pieces;
        my $pos = 0;
        for my $iv (@m) {
            my ($s, $e) = @$iv;
            $s = 0 if $s < 0;
            $e = $orig_len if $e > $orig_len;
            next unless $e > $s;
            push @pieces, substr($seq, $pos, $s - $pos) if $s > $pos;
            $trimmed_bp += ($e - $s);
            $pos = $e;
        }
        push @pieces, substr($seq, $pos) if $pos < $orig_len;
        $newseq = join("", @pieces);
    }

    my $final_len = length($newseq);
    my $kept = $final_len > 0 ? 1 : 0;

    if ($kept) {
        print $OUT ">$id\n";
        my $tmp = $newseq;
        $tmp =~ s/(.{1,80})/$1\n/g;
        print $OUT $tmp;
    }

    print $SUM join("\t", $id, $orig_len, $trimmed_bp, $final_len, $kept), "\n";
};

while (<$IN>) {
    chomp;
    if (/^>(\S+)/) {
        $flush->();
        $id = $1;
        $seq = "";
    } else {
        $seq .= $_;
    }
}
$flush->();

close $IN;
close $OUT;
close $SUM;
PERL
chmod +x "${OUTDIR}/scripts/03_trim_fasta.pl"

perl "${OUTDIR}/scripts/03_trim_fasta.pl" \
  "$ASM" \
  "${OUTDIR}/01_tables/final_keep.id" \
  "${OUTDIR}/01_tables/contig_trim_intervals.tsv" \
  "${OUTDIR}/01_tables/trimmed_keep.fa" \
  "${OUTDIR}/01_tables/trim_summary.tsv"

echo "[done]"
echo "primary.id:"
echo "  ${OUTDIR}/01_tables/primary.id"
echo "rescue.id:"
echo "  ${OUTDIR}/01_tables/rescue.id"
echo "final_keep.id:"
echo "  ${OUTDIR}/01_tables/final_keep.id"
echo "overlap blocks:"
echo "  ${OUTDIR}/01_tables/overlap_blocks.tsv"
echo "overlap trim report:"
echo "  ${OUTDIR}/01_tables/trim_report_overlap.tsv"
echo "bad-middle report:"
echo "  ${OUTDIR}/01_tables/bad_middle_report.tsv"
echo "merged trim intervals:"
echo "  ${OUTDIR}/01_tables/contig_trim_intervals.tsv"
echo "trimmed fasta:"
echo "  ${OUTDIR}/01_tables/trimmed_keep.fa"
echo "trim summary:"
echo "  ${OUTDIR}/01_tables/trim_summary.tsv"
