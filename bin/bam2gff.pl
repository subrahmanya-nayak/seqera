#!/bin/env perl
#===============================================================================
#
#         FILE:  bam2gff.pl
#
#        USAGE:  ./bam2gff.pl 
#
#  DESCRIPTION:  A helper script that reads a BAM file and converts it into
#  a gff file. This is strictly meant to make it possible to save tags from
#  the BAM file when use intersectBed.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  06/12/12 10:19:35 EDT
#     REVISION:  ---
#     REVISION HISTORY:
#   0.06 John Calley 10/16/18
#     -- Added bash pipefail to improve robustness
#   0.05 John Calley 7/14/14
#      --Added -S to allow passing in samtools path.
#   0.04 John Calley 9/4/13
#      --When we are doing an 'all' analysis we can send in un-aligned reads.
#      these are not sorted so as to give well defined GFF results and so
#      cause windowBed to barf. Added a test to skip reads with a chr of '*'
#      to deal with this.
#   0.03 John Calley 9/2/13
#      --Added test for close failure on output.
#   0.02 John Calley 8/22/13
#      --Added test for close failure to catch failures in the input pipeline.
#===============================================================================

use strict;
use warnings FATAL => 'all';

use Getopt::Std;

our ($opt_s, $opt_o, $opt_r, $opt_S);


my $usage = <<"END_USAGE";
Usage:
$0 [-o ofn] -s tg_lst [-S sam_path] -r rgn bam_fn
[-o fn]           --Output file. Defaults to stdout.
[-s taglst]       --Comma delimited list of BAM tags that you wish to preserve
                    as GFF attributes. The tag name will be mapped directly into
                    the attribute name. That is NM:i:# in BAM will become NM=#;
                    in GFF.
[-S path]         --Optionally specify full path to samtools.
[-r rgn]          --Optionally the conversion can be just of a particular
                    region of the bam file.

bam_fn  bam file to be read and converted to gff.

MapQ will be in the GFF score field.
Flags will be in a GFF attribute called 'flags'.
ID attribute holds the read name.
CIGAR attribute has the cigar string.

This is a helper script for bam2simple_counts.pl.
END_USAGE

if (!getopts('o:s:r:S:') or $#ARGV != 0) {
    die $usage;
}
my $bam_fn = shift;

my %xflags;
foreach my $flg (split(/,\s*/, $opt_s)) {
    $xflags{$flg} = 1;
}
my $ofh;
if ($opt_o) {
    open $ofh, '>', $opt_o
        or die "Unable to open file $opt_o for writing ($!). Stopped";
} else {
    $ofh = *STDOUT;
}
print {$ofh} "#Chr\tSrc\tType\tStart\tEnd\tScore\tStrand\tPhase\tAttributes\n";

my $sam_bin = $opt_S||'samtools';
my $sam_cmd = "$sam_bin view $bam_fn";
if ($opt_r) {
    $sam_cmd = "$sam_bin view $bam_fn $opt_r";
}
open my $fh, "/bin/bash -c \"set -o pipefail && $sam_cmd\"|"
   or die "Unable to open $sam_cmd for reading ($!). Stopped";
while (my $line = <$fh>) {
    chomp $line;
    my ($rname, $flags, $chr, $start, $mapq, $cigar, $rnext, $pnext, $tlen,
        $seq, $qual, @optional) = split(/\t/, $line);
    next if ($chr eq '*');
    my $end = $start;
    if ($cigar eq '*') {
        $end +=  length($seq);
        #nothing to go on so just do our best...
    } else {
        while ($cigar =~ m/(\d+)([MIDNSHP=X])/g) {
            my ($len, $op) = ($1, $2);
            next if ($op eq 'S' or $op eq 'H' or $op eq 'I');
            if (   $op eq 'M' or $op eq '=' or $op eq 'X' 
                or $op eq 'D' 
                or $op eq 'P' 
                or $op eq 'N') {
                $end += $len;
            }
        }
    }

    my @attr = ("flags=$flags", "ID=$rname","CIGAR=$cigar");
    if (%xflags) {
        foreach my $opt (@optional) {
            $opt =~ m/^(..):.:(.*)$/;
            if ($xflags{$1}) {
                push @attr, "$1=$2";
            }
        }
    }
    my $strand = '+';
    if ($flags & 0x10) {
        $strand = '-';
    }
    print {$ofh} join("\t", $chr, 'bam', 'read', $start, $end, $mapq, $strand, '.',
                            join(';', @attr)), "\n";
}
close $fh or
   die "Command $sam_cmd failed ($!) ($?)";
close $ofh or
   die "Unable to close output file ($!). Stopped";
