#!/usr/bin/perl
# Print an Illumina legacy annotation without the markers that pylinkdatagen drops
# and r997 keeps, so that both programs bin the same markers.
#
#   perl exact_annot.pl ANNOT CALLDIR WSL > annot610.txt
#
# A marker is dropped when
#   - no FinalReport named in the whichSamplesList WSL gives it a call, that is, it has
#     no row in any file or only "--" rows (divergence 44: a marker needs a call in at
#     least one sample), or
#   - it is on X inside a build 37 pseudoautosomal region (divergence 17).
# Other rows, and the header, are printed as they are. The columns of a FinalReport
# are found by name in the line after [Data], as the port does.
use strict;
use warnings;

my ($annot, $call_dir, $wsl) = @ARGV;
my @PAR = ([60_001, 2_699_520], [154_931_044, 155_260_560]);
my @WANTED = ('Sample ID', 'SNP Name', 'Allele1 - Top', 'Allele2 - Top');

open(my $list, '<', $wsl) or die "$wsl: $!";
my @files = grep { $_ ne '0' && $_ ne '' } map { s/\r?\n$//r } <$list>;
close($list);
die "$wsl names no FinalReport\n" unless @files;

my %called;
foreach my $file (@files) {
    open(my $in, '<', "$call_dir$file") or die "$call_dir$file: $!";
    my $in_data = 0;
    my %col;
    while (my $line = <$in>) {
        $line =~ s/\r?\n$//;
        if (!$in_data) { $in_data = ($line eq '[Data]'); next; }
        if (!%col) {
            my @names = split /\t/, $line;
            foreach my $i (0 .. $#names) { $col{$names[$i]} = $i; }
            foreach my $name (@WANTED) {
                die "$call_dir$file: no $name column\n" unless exists $col{$name};
            }
            next;
        }
        my @f = split /\t/, $line;
        $called{$f[$col{'SNP Name'}]} = 1
            unless $f[$col{'Allele1 - Top'}] eq '-' && $f[$col{'Allele2 - Top'}] eq '-';
    }
    close($in);
    die "$call_dir$file: no [Data] section or header line\n" unless %col;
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
        next unless $called{$f[1]};
        next if in_par($f[2], $f[5]);
    }
    print $line;
}
