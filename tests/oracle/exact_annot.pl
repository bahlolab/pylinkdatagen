#!/usr/bin/perl
# Print an Illumina legacy annotation without the markers that pylinkdatagen drops
# and r997 keeps, so that both programs bin the same markers.
#
#   perl exact_annot.pl ANNOT CALLDIR WSL PED > annot610.txt
#
# A marker is dropped when
#   - no pedigree sample has a call at it in the FinalReports named in the
#     whichSamplesList WSL (divergence 44: a marker needs a call in at least one
#     sample), or some pedigree sample has an insertion or deletion row (I or D) at it,
#     which `run` drops for every sample. A call is a row of an rs-named SNP whose two
#     Top alleles `recode_illumina` recodes, which is what `keep_called` sees. The
#     annotation's SNP_type gives the two alleles: the text before and after the
#     slash, both complemented when the first is alphabetically after the second, then
#     ordered as lo and hi. Only the pairs lo lo, lo hi and hi hi are calls. Any other
#     pair is unrecoded and missing, among them "--", a half call such as "A-", a
#     single base, hi lo, and bases that are not the SNP's alleles. A SNP whose
#     SNP_type cannot be parsed has no calls. A marker with no row at all has no call
#     either. Or
#   - it is on X inside a build 37 pseudoautosomal region (divergence 17).
# Other rows, and the header, are printed as they are.
#
# FinalReports are read as `linkdatagen run` reads them (parse_final_report). A file
# is gzip or bzip2 compressed when its first bytes say so, as in `open_text`, and every
# stream of it is read. Lines end in \r\n, \r or \n. The data
# start after a line that begins with "[Dat", and blank lines before the column header
# are skipped. The SNP Name, Allele1 - Top and Allele2 - Top columns are found by name
# (the first of a repeated name counts) and the script stops when one is missing. Rows
# are told apart by the Sample ID column; a file without that column is one sample,
# named from the file name as `name_from_file` does. Only samples whose name is an
# individual ID (column 2) of a PED row count, because `run` reads only the samples
# the pedigree uses. Rows with fewer fields than the columns needed are skipped.
use strict;
use warnings;
use IO::Uncompress::Bunzip2;
use IO::Uncompress::Gunzip;

my ($annot, $call_dir, $wsl, $ped) = @ARGV;
die "usage: exact_annot.pl ANNOT CALLDIR WSL PED\n" unless defined $ped;
my @PAR = ([60_001, 2_699_520], [154_931_044, 155_260_560]);
my @REQUIRED = ('SNP Name', 'Allele1 - Top', 'Allele2 - Top');
my %COMPLEMENT = (A => 'T', T => 'A', C => 'G', G => 'C');

sub name_from_file {
    my ($file) = @_;
    my $stem = $file;
    $stem =~ s{.*/}{};
    $stem =~ s/\.(gz|bz2)$//i;
    $stem =~ s/\.[^.]*$// if $stem =~ /\.(txt|tsv|gz|bz2)$/i;
    (my $name = $stem) =~ s/[._-]*final_?report[._-]*/_/gi;
    $name =~ s/^[._-]+|[._-]+$//g;
    return $name ne '' ? $name : $stem;
}

sub open_text {
    my ($path) = @_;
    open(my $raw, '<:raw', $path) or die "$path: $!";
    read($raw, my $magic, 3);
    close($raw);
    $magic = '' unless defined $magic;
    my $fh;
    if ($magic =~ /^\x1f\x8b/) {
        $fh = IO::Uncompress::Gunzip->new($path, MultiStream => 1) or die "$path: gunzip failed\n";
    } elsif ($magic =~ /^BZh/) {
        $fh = IO::Uncompress::Bunzip2->new($path, MultiStream => 1) or die "$path: bunzip2 failed\n";
    } else {
        open($fh, '<', $path) or die "$path: $!";
    }
    return $fh;
}

# The lines of a text file, split on \r\n, \r or \n as Python's universal newlines do.
sub read_lines {
    my ($path) = @_;
    my $fh = open_text($path);
    my $text = do { local $/; <$fh> };
    close($fh);
    $text = '' unless defined $text;
    my @lines = split /\r\n|\r|\n/, $text, -1;
    pop @lines if @lines && $lines[-1] eq '';
    return @lines;
}

# The two Top-strand alleles of each annotation SNP, as match.top_strand_alleles
# gives them, ordered: [lo, hi], or undef when the SNP_type cannot be parsed. The last
# row of a repeated rs name counts, as `dedupe_last` keeps it.
sub top_alleles {
    my ($type) = @_;
    my ($first) = $type =~ m{([ACGT])/[ACGT]};
    my ($second) = $type =~ m{[ACGT]/([ACGT])};
    return undef unless defined $first && defined $second;
    if ($first gt $second) {
        $first = $COMPLEMENT{$first};
        $second = $COMPLEMENT{$second};
    }
    return $first lt $second ? [$first, $second] : [$second, $first];
}

open(my $list, '<', $wsl) or die "$wsl: $!";
my @files = grep { $_ ne '0' && $_ ne '' } map { s/\r?\n$//r } <$list>;
close($list);
die "$wsl names no FinalReport\n" unless @files;

open(my $pin, '<', $ped) or die "$ped: $!";
my %in_pedigree;
while (my $line = <$pin>) {
    $line =~ s/\r?\n$//;
    my @f = split ' ', $line;
    $in_pedigree{$f[1]} = 1 if @f > 1;
}
close($pin);

my %alleles;
open(my $ain, '<', $annot) or die "$annot: $!";
while (my $line = <$ain>) {
    next if $. == 1;
    my @f = split /\t/, $line, -1;
    $alleles{$f[1]} = top_alleles($f[6]);
}
close($ain);

my (%called, %indel);
foreach my $file (@files) {
    my @lines = read_lines("$call_dir$file");
    my $found = 0;
    while (@lines) {
        my $line = shift @lines;
        if ($line =~ /^\[Dat/) { $found = 1; last; }
    }
    die "$call_dir$file: no [Data] section\n" unless $found;
    my $header;
    while (@lines) {
        my $line = shift @lines;
        next if $line =~ /^\s*$/;
        $header = $line;
        last;
    }
    die "$call_dir$file: no column header after [Data]\n" unless defined $header;
    my %col;
    my @names = split /\t/, $header, -1;
    $col{$names[$_]} //= $_ foreach 0 .. $#names;
    foreach my $name (@REQUIRED) {
        die "$call_dir$file: no $name column\n" unless exists $col{$name};
    }
    my $sample_col = $col{'Sample ID'};
    my $default = name_from_file($file);
    my $needed = $col{'SNP Name'};
    foreach my $name (@REQUIRED, defined $sample_col ? 'Sample ID' : ()) {
        $needed = $col{$name} if $col{$name} > $needed;
    }
    foreach my $line (@lines) {
        my @f = split /\t/, $line, -1;
        next if @f <= $needed;
        my $sample = defined $sample_col ? $f[$sample_col] : $default;
        next unless $in_pedigree{$sample};
        my $snp = $f[$col{'SNP Name'}];
        next unless $snp =~ /^rs\d+$/;
        my $pair = $f[$col{'Allele1 - Top'}] . $f[$col{'Allele2 - Top'}];
        if ($pair =~ /[ID]/) { $indel{$snp} = 1; next; }
        my $ordered = $alleles{$snp};
        next unless defined $ordered;
        my ($lo, $hi) = @$ordered;
        $called{$snp} = 1 if $pair eq "$lo$lo" || $pair eq "$lo$hi" || $pair eq "$hi$hi";
    }
}

sub in_par {
    my ($chrom, $pos) = @_;
    return 0 unless $chrom eq 'X';
    foreach my $r (@PAR) { return 1 if $pos >= $r->[0] && $pos <= $r->[1]; }
    return 0;
}

open(my $in, '<', $annot) or die "$annot: $!";
while (my $line = <$in>) {
    if ($. > 1) {
        my @f = split /\t/, $line, -1;
        next unless $called{$f[1]};
        next if $indel{$f[1]};
        next if in_par($f[2], $f[5]);
    }
    print $line;
}
