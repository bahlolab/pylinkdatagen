#!/usr/bin/perl
# Print an Illumina legacy annotation without the markers that pylinkdatagen drops
# and r997 keeps, so that both programs bin the same markers.
#
#   perl exact_annot.pl ANNOT CALLDIR WSL PED > annot610.txt
#
# A marker is dropped when
#   - no pedigree sample has a call at it in the FinalReports named in the
#     whichSamplesList WSL (divergence 44: a marker needs a call in at least one
#     sample). A call is a row of an rs-named SNP whose two alleles are not "--" and
#     are not an insertion or deletion (I or D), as in the port's reader. A marker with
#     no row at all has no call either. Samples are told apart by the Sample ID column
#     and only those whose ID is the individual ID (column 2) of a PED row count, as
#     `linkdatagen run` reads only the samples the pedigree uses. Or
#   - it is on X inside a build 37 pseudoautosomal region (divergence 17).
# Other rows, and the header, are printed as they are. The FinalReport columns are
# found by name in the line after [Data]; `run` stops when one is missing, so this
# script does too (r997's fixed fallback columns are not used).
use strict;
use warnings;

my ($annot, $call_dir, $wsl, $ped) = @ARGV;
die "usage: exact_annot.pl ANNOT CALLDIR WSL PED\n" unless defined $ped;
my @PAR = ([60_001, 2_699_520], [154_931_044, 155_260_560]);
my @WANTED = ('Sample ID', 'SNP Name', 'Allele1 - Top', 'Allele2 - Top');

open(my $list, '<', $wsl) or die "$wsl: $!";
my @files = grep { $_ ne '0' && $_ ne '' } map { s/\r?\n$//r } <$list>;
close($list);
die "$wsl names no FinalReport\n" unless @files;

open(my $pin, '<', $ped) or die "$ped: $!";
my %in_pedigree;
while (my $line = <$pin>) {
    $line =~ s/\r?\n$//;
    my @f = split /\s+/, $line;
    $in_pedigree{$f[1]} = 1 if @f > 1;
}
close($pin);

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
        next unless $in_pedigree{$f[$col{'Sample ID'}]};
        next unless $f[$col{'SNP Name'}] =~ /^rs\d+$/;
        my $pair = $f[$col{'Allele1 - Top'}] . $f[$col{'Allele2 - Top'}];
        next if $pair eq '--' || $pair =~ /[ID]/;
        $called{$f[$col{'SNP Name'}]} = 1;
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
