#!/usr/bin/perl
# Print an Illumina legacy annotation without the markers that pylinkdatagen drops
# and r997 keeps, so that both programs bin the same markers.
#
#   perl exact_annot.pl ANNOT CALLDIR WSL > annot610.txt
#
# A marker is dropped when
#   - every FinalReport named in the whichSamplesList WSL calls it "--" (divergence 44), or
#   - it is on X inside a build 37 pseudoautosomal region (divergence 17).
# Other rows, and the header, are printed as they are.
use strict;
use warnings;

my ($annot, $call_dir, $wsl) = @ARGV;
my @PAR = ([60_001, 2_699_520], [154_931_044, 155_260_560]);

open(my $list, '<', $wsl) or die "$wsl: $!";
my @files = grep { $_ ne '0' } map { s/\r?\n$//r } <$list>;
close($list);

my %missing_in;
foreach my $file (@files) {
    open(my $in, '<', "$call_dir$file") or die "$call_dir$file: $!";
    my $in_data = 0;
    my $header_read = 0;
    while (my $line = <$in>) {
        $line =~ s/\r?\n$//;
        if (!$in_data) { $in_data = ($line eq '[Data]'); next; }
        if (!$header_read) { $header_read = 1; next; }
        my ($sample, $snp, $a1, $a2) = split /\t/, $line;
        $missing_in{$snp}++ if $a1 eq '-' && $a2 eq '-';
    }
    close($in);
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
        my @f = split /\t/, $line;
        next if ($missing_in{$f[1]} // 0) == @files;
        next if in_par($f[2], $f[5]);
    }
    print $line;
}
