#!/usr/bin/env perl
use strict;
use warnings;
use Getopt::Long;

my ($gfa, $nodes_file, $edges_file, $out);
GetOptions(
    "gfa=s"   => \$gfa,
    "nodes=s" => \$nodes_file,
    "edges=s" => \$edges_file,
    "out=s"   => \$out,
) or die usage();

die usage() unless $gfa && $nodes_file && $out;

# -----------------------------
# read selected nodes
# format supported:
#   utg000448l, utg000455l, utg000789l
# can span multiple lines
# -----------------------------
my %keep_node;
{
    open my $NF, "<", $nodes_file or die "Cannot open nodes file $nodes_file: $!\n";
    local $/;
    my $txt = <$NF>;
    close $NF;

    $txt =~ s/\r/\n/g;
    $txt =~ s/[\n\t]/ /g;

    my @parts = split /,/, $txt;
    for my $x (@parts) {
        $x =~ s/^\s+//;
        $x =~ s/\s+$//;
        next if $x eq '';
        $keep_node{$x} = 1;
    }
}

die "No nodes loaded from $nodes_file\n" unless %keep_node;

# -----------------------------
# read selected edges (optional)
# supported format:
#   utg000448l+ to utg016114l+
# entries separated by commas, can span lines
# -----------------------------
my %keep_edge_exact;
my %keep_edge_pair;
my $use_edges = 0;

if (defined $edges_file) {
    open my $EF, "<", $edges_file or die "Cannot open edges file $edges_file: $!\n";
    local $/;
    my $txt = <$EF>;
    close $EF;

    $txt =~ s/\r/\n/g;
    $txt =~ s/[\n\t]/ /g;

    my @parts = split /,/, $txt;
    for my $e (@parts) {
        $e =~ s/^\s+//;
        $e =~ s/\s+$//;
        next if $e eq '';

        # match: utg000448l+ to utg016114l+
        if ($e =~ /^(\S+?)([+-])\s+to\s+(\S+?)([+-])$/) {
            my ($from, $fo, $to, $to_o) = ($1, $2, $3, $4);

            my $k1 = join("\t", $from, $fo, $to, $to_o);
            my $k2 = join("\t", $to,   flip($to_o), $from, flip($fo));

            $keep_edge_exact{$k1} = 1;
            $keep_edge_exact{$k2} = 1;

            my $p = pair_key($from, $to);
            $keep_edge_pair{$p} = 1;
            $use_edges = 1;
        }
        else {
            warn "Unrecognized edge format, skipped: $e\n";
        }
    }
}

# -----------------------------
# pass through GFA and write subset
# preserve original order
# -----------------------------
open my $IN,  "<", $gfa or die "Cannot open GFA $gfa: $!\n";
open my $OUT, ">", $out or die "Cannot write output $out: $!\n";

my ($n_H, $n_S, $n_L, $n_A, $n_other) = (0,0,0,0,0);

while (<$IN>) {
    chomp;
    s/\r$//;
    next if /^\s*$/;

    my @f = split /\t/;
    my $type = $f[0];

    if ($type eq 'H') {
        print $OUT $_, "\n";
        $n_H++;
    }
    elsif ($type eq 'S') {
        my $seg = $f[1];
        if (exists $keep_node{$seg}) {
            print $OUT $_, "\n";
            $n_S++;
        }
    }
    elsif ($type eq 'L') {
        my ($from, $fo, $to, $to_o) = @f[1,2,3,4];
        my $keep = 0;

        if ($use_edges) {
            my $k = join("\t", $from, $fo, $to, $to_o);
            my $p = pair_key($from, $to);

            # strict by orientation first; if not matched, allow pair-level fallback
            $keep = 1 if exists $keep_edge_exact{$k} || exists $keep_edge_pair{$p};
        }
        else {
            $keep = 1 if exists $keep_node{$from} && exists $keep_node{$to};
        }

        if ($keep) {
            print $OUT $_, "\n";
            $n_L++;
        }
    }
    elsif ($type eq 'A') {
        my $seg = $f[1];
        if (exists $keep_node{$seg}) {
            print $OUT $_, "\n";
            $n_A++;
        }
    }
    else {
        # conservative: keep if column 2 is a kept node
        if (@f > 1 && exists $keep_node{$f[1]}) {
            print $OUT $_, "\n";
            $n_other++;
        }
    }
}

close $IN;
close $OUT;

print STDERR "Done.\n";
print STDERR "Selected nodes loaded: " . scalar(keys %keep_node) . "\n";
print STDERR "Using selected edges: " . ($use_edges ? "yes" : "no") . "\n";
print STDERR "Written H lines: $n_H\n";
print STDERR "Written S lines: $n_S\n";
print STDERR "Written L lines: $n_L\n";
print STDERR "Written A lines: $n_A\n";
print STDERR "Written other kept lines: $n_other\n";
print STDERR "Output: $out\n";

sub pair_key {
    my ($a, $b) = @_;
    return ($a le $b) ? "$a\t$b" : "$b\t$a";
}

sub flip {
    my ($x) = @_;
    return $x eq '+' ? '-' : '+';
}

sub usage {
    return <<"USAGE";
Usage:
  perl extract_selected_subgraph.pl --gfa input.gfa --nodes selected_nodes.txt --out subset.gfa
  perl extract_selected_subgraph.pl --gfa input.gfa --nodes selected_nodes.txt --edges selected_edges.txt --out subset.gfa

Supported nodes format:
  utg000448l, utg000455l, utg000789l
  (comma-separated, can span lines)

Supported edges format:
  utg000448l+ to utg016114l+, utg000789l+ to utg022143l+
  (comma-separated, can span lines)

Behavior:
  - H lines are always kept
  - S lines kept for selected nodes
  - A lines kept when their segment is selected
  - If --edges is given, only those selected links are kept
  - If --edges is absent, all L lines connecting two selected nodes are kept
USAGE
}
