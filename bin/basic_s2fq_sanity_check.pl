#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  basic_s2fq_sanity_check.pl
#
#        USAGE:  ./basic_s2fq_sanity_check.pl 
#
#  DESCRIPTION:  Unfortunately we can not depend on the FQ sanity checking
#  done by IT. We've had repeated instances where the R1 and R2 fq files were
#  duplicates of each other and this was not discovered until final QC
#  analysis was done, meaning that everything has to be re-run. The point of
#  this script is not to re-do all of the FQ checking done by the IT scripts,
#  just do some very basic, fast checking on the first few reads of each fq
#  file and pair of fq files and make sure that nothing egregiously wrong has
#  happened. It's probably not a bad thing anyway to do a separate fast check
#  every time we use the FQ files. Even when they were correct at some point
#  in time, things could have changed at a later point.
#
#  This issue that triggered this is R1 being identical to R2 but I think it
#  makes sense to check a bunch of other basic stuff at the same time. Not for
#  the entire FQ files, but just for the first few reads.
#
#     Input is sample2fq.txt
#       Is the sample2fq.txt file well formed.
#           Has two or three columns. First column is a well formed assay id
#           (no spaces). Second and optional third column point to gzipped FQ
#           files that are themselves well formed.
#       If paired FQ files, do the pairs match?
#           Check the first N reads. Do the read names match? Are the
#           sequences and quality strings not identical?
#       Are the individual FQ files well formed?
#           First line ^@, second line valid sequence characters, third line
#           '^+', fourth line valid quality characters (64 or 33 based)
#           We allow one of the sequences (in the first N) to be empty.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  04/10/20 10:02:47 EDT
#     REVISION:  ---
#     REVISION HISTORY:
#     0.04 John Calley 10/24/2023
#       --Don't check faux_fq.gz fastq files. They're intended as
#       place-holders and not real data
#     0.03 John Calley 6/29/2022
#       --Added -n to allow picking a different number of reads to check
#       --Added chacking for duplicate read names in this very tiny set.
#     0.02 John Calley 10/28/2021
#       --Added -F to have this expect single sequence line fasta files
#===============================================================================

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use List::MoreUtils qw(uniq);

#Note, this totally relies on num_seqs being very small!
my $def_num_seqs = 10;
my $num_error_examples = 5;

our ($opt_v, $opt_p, $opt_F, $opt_n);
my $usage = <<"END_USAGE";
$0 [-v] [-p nm] [-F] [-n #] smpl2fq_fn
[-v]    --Print 'No errors' to stdout if all is well.
[-p nm] --Optionally put a project name in front of all results.
[-F]    --The input files are fastA, not fastQ. 
          Note: Only a single line of sequence is allowed.
[-n #]  --By default we only check the first $def_num_seqs sequences
          in each fastq file. Use this to change this number.

smpl2fq_fn

Check the sample2fq.txt file input for being well-formed and having accessible, well-formed
FQ files. If all is well, exit silently. If all is not well, print details on all the errors
to stderr and exit with a non-zero status.
END_USAGE

if (!getopts('vp:Fn:') or $#ARGV != 0) {
    die "$usage\n";
}

my $num_seqs = $opt_n//$def_num_seqs;

$opt_F ||= '';
my $fn = shift;
my $prj_str = $opt_p||'';
$prj_str .= "\t" if ($prj_str);
if (!-s $fn) {
    die "${prj_str}input file is missing.\n";
}
open my $fh, '<', $fn
    or die "${prj_str}Unable to open file $fn for reading ($!).\n";
my %errors;
my $num_fqs;
my $line_cnt = 0;
while (my $line = <$fh>) {
    $line =~ s/\R$//;
    $line_cnt++;
    my ($asy, @fqs) = split(/\t/, $line);
    my $cur_num_fqs = scalar @fqs;
    if (defined $num_fqs and $num_fqs != $cur_num_fqs) {
        $errors{DifferentFQNumbers}{"Line:$line_cnt"} = 1;
    }
    $num_fqs = $cur_num_fqs;
    if ($num_fqs < 1) {
        $errors{TooFewFQs}{"Line:$line_cnt"} = 1;
    } elsif ($num_fqs > 2) {
        $errors{TooManyFQs}{"Line:$line_cnt"} = 1;
    }
    if ($asy =~ m/\s+/) {
        $errors{SpaceContainingAssayID}{$asy} = 1;
    }
    check_fqs($num_seqs, \%errors, $opt_F, $asy, @fqs);
}
close $fh;
if (%errors) {
    foreach my $err_class (sort keys %errors) {
        my @all_examples = sort keys %{$errors{$err_class}};
        my $cnt = scalar @all_examples;
        if ($cnt > $num_error_examples) {
            @all_examples = @all_examples[0..$num_error_examples-1];
        }
        my $ex_str = join(', ', @all_examples);
        warn "${prj_str}$err_class\t$cnt\tExamples:$ex_str\n";
    }
    die "Errors found in $fn\n";
} elsif ($opt_v) {
    print "${prj_str}No errors.\n";
}

exit;

sub check_fqs  {
    my ($num_seqs, $err_href, $is_fasta, $asy, @fqs) = @_;

    my $max_empty_seq = 1;
    
    my @fq_info;
    my $error = 0;
    FILE:
    foreach my $i (0..$#fqs) {
        my $fn = $fqs[$i];
        my $zero_length_seq = 0;
        my %names;
        if ($fn !~ m/\.gz$/) {
            $err_href->{NotGzipped}{$fn} = 1;
            $error = 1;
            next FILE;
        } elsif (!-s $fn) {
            $err_href->{MissingFQ}{$fn} = 1;
            $error = 1;
            next FILE;
        } else {
            next if ($fn =~ m/faux_fq\.gz/);   #we don't check fake fq files
            my $res = open my $fh, "zcat $fn|";
            if (!$res) {
                $err_href->{UnableToOpenFQFile}{$fn} = 1;
                $error = 1;
                next FILE;
            }
            my $ln_cnt = 0;
            my $max_ln = $num_seqs * 4;
            my $seq_len;
            my $seq_cnt = -1;
            if ($is_fasta) {
                #FastA
                while (my $line = <$fh>) {
                    $line =~ s/\R$//;
                    my $which = ($ln_cnt++ % 2);
                    last if ($ln_cnt > $max_ln);
                    if ($which == 0) {
                        $seq_cnt++;
                        if ($line =~ m/^>(\S+)/) {
                            my $nm = $1;
                            $nm =~ s/\/[12]$//;
                            $fq_info[$seq_cnt][$i]{name} = $nm;
                            if ($names{$nm}) {
                                $err_href->{DuplicateReadNames}{$fn} = 1;
                            }
                            $names{$nm}++;
                        } else {
                            $err_href->{MalformedReadName}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        }
                    } elsif ($which == 1) {
                        $seq_len = length($line);
                        if ($line !~ m/^[ATCGUN]*$/) {
                            $err_href->{BadSequenceCharacters}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        } elsif (!$seq_len) {
                            $zero_length_seq++;
                            if ($zero_length_seq > $max_empty_seq) {
                                $err_href->{TooManyEmptySequences}{$fn} = 1;
                                $error = 1;
                                next FILE;
                            }
                        }
                        $fq_info[$seq_cnt][$i]{sequence} = $line;
                    } 
                }
            } else {
                #FastQ
                while (my $line = <$fh>) {
                    $line =~ s/\R$//;
                    my $which = ($ln_cnt++ % 4);
                    last if ($ln_cnt > $max_ln);
                    if ($which == 0) {
                        $seq_cnt++;
                        if ($line =~ m/^@(\S+)/) {
                            my $nm = $1;
                            $nm =~ s/\/[12]$//;
                            $fq_info[$seq_cnt][$i]{name} = $nm;
                            if ($names{$nm}) {
                                $err_href->{DuplicateReadNames}{$fn} = 1;
                            }
                            $names{$nm}++;
                        } else {
                            $err_href->{MalformedReadName}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        }
                    } elsif ($which == 1) {
                        $seq_len = length($line);
                        if ($line !~ m/^[ATCGUN]*$/) {
                            $err_href->{BadSequenceCharacters}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        } elsif (!$seq_len) {
                            $zero_length_seq++;
                            if ($zero_length_seq > $max_empty_seq) {
                                $err_href->{TooManyEmptySequences}{$fn} = 1;
                                $error = 1;
                                next FILE;
                            }
                        }
                        $fq_info[$seq_cnt][$i]{sequence} = $line;
                    } elsif ($which == 2) {
                        if ($line !~ m/^\+/) {
                            $err_href->{BadPlusLine}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        }
                    } elsif ($which == 3) {
                        if (length($line) != $seq_len) {
                            $err_href->{QualityLengthNotEqualSequenceLength}{$fn} = 1;
                            $error = 1;
                            next FILE;
                        } elsif ($seq_len) {
                            my @quals = sort {$a <=> $b} uniq map {ord($_)} split(//, $line);
                            if ($quals[0] < 33 or $quals[$#quals] > 126) {
                                $err_href->{IllegalQualCharacter}{$fn} = 1;
                                $error = 1;
                                next FILE;
                            }
                            $fq_info[$seq_cnt][$i]{quality} = $line;
                        }
                    }
                }
            }
        }
    }

    #Done looking at individual FQ files. If no errors found and we have
    #paired fq, make sure that the names match and that the sequence and
    #qualities don't perfectly match.
    if (!$error and scalar @fqs == 2) {
        my $exact_match_cnt = 0;
        foreach my $seq_cnt (0..$#fq_info) {
            my $r = $fq_info[$seq_cnt];
            if ($r->[0]{name} ne $r->[1]{name}) {
                $err_href->{MissmatchedFQReadNames}{$asy} = 1;
            } elsif (    $r->[0]{sequence} 
                  and $r->[0]{sequence} !~ m/^N+$/
                  and $r->[0]{sequence} eq $r->[1]{sequence}
                  and ($is_fasta or $r->[0]{quality} eq $r->[1]{quality})) {
                $exact_match_cnt++;
            }
         }
         if ($exact_match_cnt >= .5 * $num_seqs) {
             $err_href->{ExactSeqAndQualMatch}{$asy} = 1;
         }
     }
 }
