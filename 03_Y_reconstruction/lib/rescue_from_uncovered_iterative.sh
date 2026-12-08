#!/usr/bin/env bash
set -euo pipefail

WORKDIR=""
OUTDIR=""
PRIMARY_LABEL="KEEP_PRIMARY"
EXTREME_LABEL="REMOVE_EXTREME"
MIN_UNCOVERED_BP=10000
MERGE_DIST=10000
MIN_NEW_BP=10000

usage() {
cat <<EOF
Usage:
  bash rescue_from_uncovered_iterative.sh -w WORKDIR -o OUTDIR [options]

Required:
  -w   Existing pipeline workdir
  -o   Rescue output directory

Optional:
  -l   Label treated as primary [default: KEEP_PRIMARY]
  -e   Label treated as extreme and excluded from rescue [default: REMOVE_EXTREME]
  -m   Minimum uncovered interval bp [default: 10000]
  -d   Merge distance for nearby intervals [default: 10000]
  -n   Minimum new bp a rescue contig must contribute in each iteration [default: 10000]

Example:
  bash rescue_from_uncovered_iterative.sh \
    -w FA_250PM_CELL1_merged_auto \
    -o rescue_iter1 \
    -l KEEP_PRIMARY \
    -e REMOVE_EXTREME \
    -m 10000 \
    -d 10000 \
    -n 10000
EOF
}

while getopts ":w:o:l:e:m:d:n:h" opt; do
  case $opt in
    w) WORKDIR="$OPTARG" ;;
    o) OUTDIR="$OPTARG" ;;
    l) PRIMARY_LABEL="$OPTARG" ;;
    e) EXTREME_LABEL="$OPTARG" ;;
    m) MIN_UNCOVERED_BP="$OPTARG" ;;
    d) MERGE_DIST="$OPTARG" ;;
    n) MIN_NEW_BP="$OPTARG" ;;
    h) usage; exit 0 ;;
    \?) echo "Unknown option: -$OPTARG" >&2; usage; exit 1 ;;
    :) echo "Option -$OPTARG requires an argument." >&2; usage; exit 1 ;;
  esac
done

[[ -n "$WORKDIR" && -n "$OUTDIR" ]] || { usage; exit 1; }

WORKDIR=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$WORKDIR")
OUTDIR=$(python -c 'import os,sys; print(os.path.abspath(sys.argv[1]))' "$OUTDIR")

HITS="${WORKDIR}/01_groups/kept_hits_same_chr.tsv"
FINAL="${WORKDIR}/03_tables/final_decision_table.tsv"

[[ -f "$HITS" ]] || { echo "Missing file: $HITS" >&2; exit 1; }
[[ -f "$FINAL" ]] || { echo "Missing file: $FINAL" >&2; exit 1; }

mkdir -p "${OUTDIR}"/{scripts,01_tables,02_logs}

########################################
# Step 1. Extract contig labels
########################################
cat > "${OUTDIR}/scripts/01_extract_labels.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($final_table, $primary_label, $extreme_label, $out_all, $out_primary, $out_candidate) = @ARGV;
die "usage: $0 final_decision_table.tsv PRIMARY_LABEL EXTREME_LABEL all.tsv primary.list candidate.list\n"
  unless @ARGV == 6;

open my $IN, "<", $final_table or die "Cannot open $final_table: $!";
my $hdr = <$IN>;
chomp $hdr;
my @h = split /\t/, $hdr;
my %idx;
for my $i (0..$#h) { $idx{$h[$i]} = $i; }

die "Need columns contig and final_label in $final_table\n"
  unless exists $idx{"contig"} && exists $idx{"final_label"};

open my $A, ">", $out_all or die $!;
open my $P, ">", $out_primary or die $!;
open my $C, ">", $out_candidate or die $!;

print $A join("\t", qw(contig final_label)), "\n";

while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    my $contig = $f[$idx{"contig"}];
    my $label  = $f[$idx{"final_label"}];

    print $A join("\t", $contig, $label), "\n";

    if ($label eq $primary_label) {
        print $P "$contig\n";
    }
    if ($label ne $primary_label && $label ne $extreme_label) {
        print $C "$contig\n";
    }
}
close $IN;
close $A;
close $P;
close $C;
PERL
chmod +x "${OUTDIR}/scripts/01_extract_labels.pl"

perl "${OUTDIR}/scripts/01_extract_labels.pl" \
  "$FINAL" \
  "$PRIMARY_LABEL" \
  "$EXTREME_LABEL" \
  "${OUTDIR}/01_tables/contig_labels.tsv" \
  "${OUTDIR}/01_tables/primary_contigs.list" \
  "${OUTDIR}/01_tables/rescue_candidate_contigs.list"

########################################
# Step 2. Iterative rescue
########################################
cat > "${OUTDIR}/scripts/02_rescue_from_uncovered_iterative.pl" <<'PERL'
#!/usr/bin/env perl
use strict;
use warnings;

my ($hits_tsv, $primary_list, $candidate_list, $merge_dist, $min_uncovered_bp, $min_new_bp,
    $out_uncovered, $out_all, $out_best, $out_segments) = @ARGV;

die "usage: $0 kept_hits_same_chr.tsv primary.list candidate.list merge_dist min_uncovered_bp min_new_bp uncovered.tsv candidates_all.tsv candidates_best.tsv rescue_segments.tsv\n"
  unless @ARGV == 10;

my (%is_primary, %is_candidate);

open my $P, "<", $primary_list or die "Cannot open $primary_list: $!";
while (<$P>) {
    chomp;
    next if /^\s*$/;
    $is_primary{$_} = 1;
}
close $P;

open my $C, "<", $candidate_list or die "Cannot open $candidate_list: $!";
while (<$C>) {
    chomp;
    next if /^\s*$/;
    $is_candidate{$_} = 1;
}
close $C;

my (%all_hits, %primary_hits, %candidate_hits);

open my $IN, "<", $hits_tsv or die "Cannot open $hits_tsv: $!";
<$IN>;
while (<$IN>) {
    chomp;
    next if /^\s*$/;
    my ($contig, $qlen, $qs, $qe, $strand, $chr, $tlen, $ts, $te, $match, $aln, $mapq) = split /\t/;

    push @{ $all_hits{$chr} }, [$ts, $te];

    if ($is_primary{$contig}) {
        push @{ $primary_hits{$chr} }, [$ts, $te];
    }
    if ($is_candidate{$contig}) {
        push @{ $candidate_hits{$chr}{$contig} }, [$ts, $te];
    }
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

sub interval_len {
    my ($arr) = @_;
    my $n = 0;
    $n += $_->[1] - $_->[0] for @$arr;
    return $n;
}

sub subtract_union {
    my ($self, $other) = @_;
    my @out;

    for my $iv (@$self) {
        my ($s, $e) = @$iv;
        my @pieces = ([$s, $e]);

        for my $ov (@$other) {
            my ($os, $oe) = @$ov;
            my @next;
            for my $p (@pieces) {
                my ($ps, $pe) = @$p;
                if ($oe <= $ps || $os >= $pe) {
                    push @next, [$ps, $pe];
                } else {
                    push @next, [$ps, $os] if $os > $ps;
                    push @next, [$oe, $pe] if $oe < $pe;
                }
            }
            @pieces = @next;
            last unless @pieces;
        }
        push @out, @pieces;
    }
    return @out;
}

sub intersect_len {
    my ($a, $b) = @_;
    my $sum = 0;
    for my $x (@$a) {
        my ($xs, $xe) = @$x;
        for my $y (@$b) {
            my ($ys, $ye) = @$y;
            my $s = $xs > $ys ? $xs : $ys;
            my $e = $xe < $ye ? $xe : $ye;
            $sum += ($e - $s) if $e > $s;
        }
    }
    return $sum;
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

my (%all_union, %primary_union);
for my $chr (keys %all_hits) {
    $all_union{$chr} = [ merge_intervals($merge_dist, @{ $all_hits{$chr} }) ];
}
for my $chr (keys %primary_hits) {
    $primary_union{$chr} = [ merge_intervals($merge_dist, @{ $primary_hits{$chr} }) ];
}

open my $U, ">", $out_uncovered or die "Cannot write $out_uncovered: $!";
print $U join("\t", qw(uncovered_id chr start end len)), "\n";

my @uncovered_list;
my $uid = 0;

for my $chr (sort keys %all_union) {
    my @primary = exists $primary_union{$chr} ? @{ $primary_union{$chr} } : ();
    my @uncov   = subtract_union($all_union{$chr}, \@primary);

    for my $iv (@uncov) {
        my ($s, $e) = @$iv;
        my $len = $e - $s;
        next if $len < $min_uncovered_bp;
        $uid++;
        my $id = "U$uid";
        push @uncovered_list, [$id, $chr, $s, $e, $len];
        print $U join("\t", $id, $chr, $s, $e, $len), "\n";
    }
}
close $U;

open my $O1, ">", $out_all or die "Cannot write $out_all: $!";
print $O1 join("\t", qw(
uncovered_id iter chr uncov_start uncov_end uncov_len
candidate_contig candidate_total_bp overlap_remaining_bp overlap_primary_bp
new_bp new_frac primary_overlap_frac
)), "\n";

open my $O2, ">", $out_best or die "Cannot write $out_best: $!";
print $O2 join("\t", qw(
uncovered_id iter chr uncov_start uncov_end uncov_len
best_candidate candidate_total_bp overlap_remaining_bp overlap_primary_bp
new_bp new_frac primary_overlap_frac
)), "\n";

open my $O3, ">", $out_segments or die "Cannot write $out_segments: $!";
print $O3 join("\t", qw(
uncovered_id iter chr rescue_contig seg_start seg_end seg_len
)), "\n";

for my $u (@uncovered_list) {
    my ($uid2, $chr, $us, $ue, $ulen) = @$u;
    my @remaining = ([$us, $ue]);
    my %used_contig;
    my $iter = 0;

    next unless exists $candidate_hits{$chr};

    while (1) {
        my $remaining_bp = interval_len(\@remaining);
        last if $remaining_bp < $min_new_bp;

        my @cand_rows;

        for my $contig (sort keys %{ $candidate_hits{$chr} }) {
            next if $used_contig{$contig};

            my @cand_m = merge_intervals($merge_dist, @{ $candidate_hits{$chr}{$contig} });
            my $cand_total_bp = interval_len(\@cand_m);
            next if $cand_total_bp <= 0;

            my $overlap_remaining_bp = intersect_len(\@cand_m, \@remaining);
            next if $overlap_remaining_bp < $min_new_bp;

            my @prim = exists $primary_union{$chr} ? @{ $primary_union{$chr} } : ();
            my $overlap_primary_bp = intersect_len(\@cand_m, \@prim);

            my $new_bp = $overlap_remaining_bp;
            my $new_frac = $cand_total_bp > 0 ? $new_bp / $cand_total_bp : 0;
            my $primary_overlap_frac = $cand_total_bp > 0 ? $overlap_primary_bp / $cand_total_bp : 0;

            push @cand_rows, [
                $uid2, $iter+1, $chr, $remaining[0][0], $remaining[-1][1], $remaining_bp,
                $contig, $cand_total_bp, $overlap_remaining_bp, $overlap_primary_bp,
                $new_bp, $new_frac, $primary_overlap_frac
            ];
        }

        last unless @cand_rows;

        @cand_rows = sort {
            $b->[10] <=> $a->[10]
            ||
            $a->[12] <=> $b->[12]
            ||
            $b->[7]  <=> $a->[7]
        } @cand_rows;

        print $O1 join("\t", @$_[0..12]), "\n" for @cand_rows;

        my $best = $cand_rows[0];
        print $O2 join("\t", @$best[0..12]), "\n";

        my $best_contig = $best->[6];
        $used_contig{$best_contig} = 1;

        my @cand_m = merge_intervals($merge_dist, @{ $candidate_hits{$chr}{$best_contig} });
        my @segs = intersect_segments(\@cand_m, \@remaining);

        my @valid_segs = grep { ($_->[1] - $_->[0]) >= $min_new_bp } @segs;
        last unless @valid_segs;

        for my $seg (@valid_segs) {
            my ($ss, $ee) = @$seg;
            my $len = $ee - $ss;
            print $O3 join("\t", $uid2, $iter+1, $chr, $best_contig, $ss, $ee, $len), "\n";
        }

        @remaining = subtract_union(\@remaining, \@valid_segs);
        @remaining = merge_intervals($merge_dist, @remaining);

        $iter++;
        last unless @remaining;
    }
}

close $O1;
close $O2;
close $O3;
PERL
chmod +x "${OUTDIR}/scripts/02_rescue_from_uncovered_iterative.pl"

perl "${OUTDIR}/scripts/02_rescue_from_uncovered_iterative.pl" \
  "$HITS" \
  "${OUTDIR}/01_tables/primary_contigs.list" \
  "${OUTDIR}/01_tables/rescue_candidate_contigs.list" \
  "$MERGE_DIST" \
  "$MIN_UNCOVERED_BP" \
  "$MIN_NEW_BP" \
  "${OUTDIR}/01_tables/uncovered_intervals.tsv" \
  "${OUTDIR}/01_tables/rescue_candidates_all.tsv" \
  "${OUTDIR}/01_tables/rescue_candidates_best.tsv" \
  "${OUTDIR}/01_tables/rescue_segments.tsv"

echo "[done]"
echo "Uncovered intervals:"
echo "  ${OUTDIR}/01_tables/uncovered_intervals.tsv"
echo "All iterative rescue candidates:"
echo "  ${OUTDIR}/01_tables/rescue_candidates_all.tsv"
echo "Chosen iterative rescue candidates:"
echo "  ${OUTDIR}/01_tables/rescue_candidates_best.tsv"
echo "Iterative rescue segments:"
echo "  ${OUTDIR}/01_tables/rescue_segments.tsv"
