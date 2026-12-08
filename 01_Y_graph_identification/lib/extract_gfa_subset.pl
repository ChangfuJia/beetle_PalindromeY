use strict;
use warnings;
use Getopt::Long;

my ($csv, $gfa, $out, $depth, $seed_colors);
$depth = 10;
$out   = "subset";

GetOptions(
    "csv=s"         => \$csv,
    "gfa=s"         => \$gfa,
    "out=s"         => \$out,
    "depth=i"       => \$depth,
    "seed-colors=s" => \$seed_colors,
) or die "Error in arguments\n";

die "Usage: perl extract_hifiasm_subset.pl --csv colors.csv --gfa asm.r_utg.gfa --seed-colors '#B2182B,#EF8A62' --depth 10 --out y_subset\n"
    unless $csv && $gfa && $seed_colors;

my %seed_color = map { uc($_) => 1 } split /,/, $seed_colors;

# -----------------------------
# 1. read Name,Color table
# -----------------------------
my %node_color;
my %is_seed;

open my $CF, "<", $csv or die "Cannot open $csv: $!\n";
my $header = <$CF>;
defined $header or die "Empty CSV: $csv\n";
chomp $header;

while (<$CF>) {
    chomp;
    next if /^\s*$/;
    my ($name, $color) = split /,/, $_, 2;
    next unless defined $name && defined $color;

    $name  =~ s/^\s+|\s+$//g;
    $color =~ s/^\s+|\s+$//g;
    $color = uc($color);

    $node_color{$name} = $color;
    $is_seed{$name} = 1 if exists $seed_color{$color};
}
close $CF;

die "No seed nodes found for colors: $seed_colors\n" unless %is_seed;

# -----------------------------
# 2. first pass: build graph from S/L
# -----------------------------
my %segments_in_gfa;
my %adj;

open my $GF1, "<", $gfa or die "Cannot open $gfa: $!\n";
while (<$GF1>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    my $type = $f[0];

    if ($type eq 'S') {
        my $seg = $f[1];
        $segments_in_gfa{$seg} = 1;
    }
    elsif ($type eq 'L') {
        my ($from, $to) = @f[1,3];
        push @{ $adj{$from} }, $to;
        push @{ $adj{$to}   }, $from;
    }
}
close $GF1;

my @seed_nodes = grep { exists $segments_in_gfa{$_} } keys %is_seed;
die "Seed colors matched CSV entries, but none of those names exist as S-segments in $gfa\n"
    unless @seed_nodes;

# -----------------------------
# 3. BFS expansion
# -----------------------------
my %dist;
my @queue = @seed_nodes;

for my $s (@seed_nodes) {
    $dist{$s} = 0;
}

while (@queue) {
    my $cur = shift @queue;
    my $d   = $dist{$cur};
    next if $d >= $depth;

    for my $nei (@{ $adj{$cur} || [] }) {
        next if exists $dist{$nei};
        $dist{$nei} = $d + 1;
        push @queue, $nei;
    }
}

my %keep = map { $_ => 1 } keys %dist;

# -----------------------------
# 4. second pass: write valid subset GFA
#    keep original order
# -----------------------------
open my $GF2, "<",  $gfa        or die "Cannot open $gfa: $!\n";
open my $OUT, ">", "$out.gfa"   or die "Cannot write $out.gfa: $!\n";

while (<$GF2>) {
    chomp;
    next if /^\s*$/;
    my @f = split /\t/;
    my $type = $f[0];

    if ($type eq 'H') {
        print $OUT $_, "\n";
    }
    elsif ($type eq 'S') {
        my $seg = $f[1];
        print $OUT $_, "\n" if $keep{$seg};
    }
    elsif ($type eq 'L') {
        my ($from, $to) = @f[1,3];
        print $OUT $_, "\n" if $keep{$from} && $keep{$to};
    }
    elsif ($type eq 'A') {
        my $seg = $f[1];
        print $OUT $_, "\n" if $keep{$seg};
    }
    else {
        # For hifiasm r_utg.gfa, H/S/L/A are the key lines.
        # Ignore unknown line types to avoid generating invalid mixed subsets.
        next;
    }
}
close $GF2;
close $OUT;

# -----------------------------
# 5. write node summary
# -----------------------------
open my $TSV, ">", "$out.nodes.tsv" or die "Cannot write $out.nodes.tsv: $!\n";
print $TSV join("\t", qw(Node Distance Color IsSeed)), "\n";

for my $node (sort { $dist{$a} <=> $dist{$b} || $a cmp $b } keys %keep) {
    my $color = exists $node_color{$node} ? $node_color{$node} : "NA";
    my $seed  = exists $is_seed{$node} ? 1 : 0;
    print $TSV join("\t", $node, $dist{$node}, $color, $seed), "\n";
}
close $TSV;

print STDERR "Seed nodes in GFA: ", scalar(@seed_nodes), "\n";
print STDERR "Nodes kept: ", scalar(keys %keep), "\n";
print STDERR "Wrote: $out.gfa\n";
print STDERR "Wrote: $out.nodes.tsv\n";
