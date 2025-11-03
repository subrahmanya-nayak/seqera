#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  report_simple_rpm.pl
#
#        USAGE:  ./report_simple_rpm.pl
#
#  DESCRIPTION:  We've been asked for a simple(simplistic) RPM gene level
#  count and this produces it.
#       We produce Unique and Total RPM counts for each gene (so that we can
#       evaluate the impact of multiple identifications). We merge the
#       non-rRNA mitochondrial and nuclear counts though these are computed
#       separately so that we don't need to worry about divergent
#       mitochondrial content affecting things inappropriately.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  08/17/15 12:56:18 EDT
#     REVISION:  ---
#     REVISION HISTORY:
# 0.18 John Calley 10/30/23
#   --Fixed a couple of now fatal warnings that show up when using faux_fq for
#   one or more samples.
# 0.17 John Calley 9/14/23
#   --Change to allow Ensembl style mitochondrial chr name (MT)
# 0.16 John Calley 7/16/20
#    --Added -N argument to support amplicon projects.
# 0.15 John Calley 4/15/20
#    --Skip lines in the -g genes file beginning with '#'.
# 0.14 John Calley 8/7/19
#    --Added -i option to replace individual sample entries with a string
#      when they do not meet the minimum expression criteria.
# 0.13 John Calley 3/9/19
#    --Added -d to repress ambiguous counts to discontinued genes.
# 0.12 John Calley 12/22/18
#    --Added ability to read gzipped raw counts files. We're not doing this
#    yet and other scripts need to be changed first but I'd like to do this at
#    some point in the future.
# 0.11 John Calley 10/4/18
#    --We now allow the genes file (-g) to have more than one column (to
#    contain gene symbols or other info). We only pay attention to the first
#    column.
# 0.10 John Calley 8/31/18
#    --Created the output directory if it does not already exist.
# 0.09 John Calley 8/29/18
#    --Simone noted some undefined errors in single cell data that stemmed
#    from absolutely no values on a line. Fixed this.
# 0.08 John Calley 8/26/18
#    --A bunch of changes that do not affect traditional use of the script but
#    do allow for a bunch more reporting options to support targetted
#    expression analyses (amplicon/capture).
#    --We were using cnts and counts to mean RPM. Changed these to RPM and
#    then set up parallel storage of actual raw counts so that we can mix and
#    match as desired.
#    --Added -u and -t to allow only reporting Unique or Total cnts/RPM
#    --Added -n to allow minimum filtering based on reads rather than just min
#    RPM.
#    --Added -g to allow subsetting the gene set on which we are reporting
#    --Added -c to switch the output to raw read counts rather than RPM.
# 0.07 John Calley 12/12/17
#    --Switched assay2info to assay2sample for -a argument. Currently either
#    will work as we read every line. Previously we were assuming a title line
#    and skipping it. This should be a bit more future proof.
# 0.06 John Calley 9/27/16
#    --Removed a debugging statement.
# 0.05 John Calley 9/26/16
#     --I wasn't correctly computing the median when there was only a single
#     sample. Fixed this.
#     --Total counts were not being computed correctly. They were just a
#     variation on Unique counts. Fixed this.
# 0.04 John Calley 6/6/16
#     --It looks like I was failing to sum the counts for all assays for
#     sample level counts. This means that I was using the counts for one of
#     the assays rather than for all of them. I was summing the totals, so the
#     overall level was dramatically lower than it should have been.
# 0.03 John Calley 2/1/16
#     --I was opening the input files with a grep '^Gene' to try to speed
#     things up a bit. This was fine until I met a file that had no Gene
#     records. In this circumstance grep returns 1 and that gets treated as
#     an error and the close produced a fatal error. For now, at least, I'm
#     just doing a normal open and skipping non-Gene lines.
#     --Also, when there were no counts at all I had a division by 0. Fixed
#     this.
# 0.02 John Calley 8/19/15
#     --Added an extra sprintf for the total. Since it was the total of a lot
#     of '%.3f' numbers it could still get ridiculous.
#     --Fixed a bunch of warnings if any samples had 0 total reads (happens
#     sometimes for mitochondrial counts).
# 0.01 John Calley 8/17/15
#     --Hacked out of report_combined_counts.pl v 0.21. 
#     At least initially, I think it would be too complicated to add it in to
#     that script. Perhaps eventualy that will make sense.
#===============================================================================

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use List::Util qw(max sum);
use Config::Std;
use CDB_File;
use Fatal qw(close);
use Carp;
use File::Temp qw(tempfile);
use File::Path qw(make_path);
use Memoize;

memoize('eg2class');
memoize('discontinued');

my $DEBUG = 0;
my $local_dn = '.'; #Should be in config

my $def_min = .1;
my $def_min_reads = 0;

our ($opt_o, $opt_m, $opt_C, $opt_a, $opt_n, $opt_g, $opt_c, 
    $opt_u, $opt_t, $opt_d, $opt_i, $opt_N);

my $usage = <<"END_USAGE";
$0 -o fn -C cfg [-m #] [-a fn] dn
-o fn      --File name for final results file.
-C cfg     --Required config file with locations of gene data indices.
[-m #]     --Ignore entities that have maximum RPM in any sample
             less than or equal to this. The default is $def_min.
             This is in RPM, not absolute read numbers.
[-n #]     --Ignore entities that have maximum read count in any sample
             less than or equal to this. The default is $def_min_reads.
[-i str]   --Apply the -m and -n cutoffs to values reported for individual samples
             and replace any values that do not meet these cutoffs with <str>.
             That is, usually -n and -m will suppress a row if none of the samples
             exceed the cut-offs but will include values for individual samples that
             do not exceed the cut-offs. With -i we will have the same behavior in 
             suppressing a row, but will also replace the values for individual 
             samples with <str>.
[-g fn]    --If present, discard counts for any genes not in this file and 
             re-scale based on the set of genes remaining. One ID per line.
             A gene in this list is guaranteed to be in the output, even if all
             values are 0.
[-d]       --Convert any ambiguous counts due to the presence of a discontinued gene id
             to unambiguous counts. Retain unambiguous counts for discontinued genes.
[-c]       --Report counts instead of RPM.
[-u]       --Report only Unique counts or RPM. By default we report both 
             total and unique.
[-t]       --Report only Total counts or RPM. By default we report both 
             total and unique.
[-a fn]    --If present, read the indicated assay2sample.txt file and summarize
             counts at the sample level instead of the assay level.
[-N]       --Add the counts for 'Novel_Exon_Genes'. This can be appropriate for 
             amplicon data sets where alignments that extend into introns can 
             happen with higher frequency.

dn   Input directory.

Generate non-ribosomal gene level RPM counts for every assay or sample. We
separately compute RPM for mitochondrial and nuclear genes. We separately
compute counts for uniquely identifiable and total reads (both uniquely
identifiable and non-uniquely identifiable).  Total read counts are also
provided.
END_USAGE

if (!getopts('o:m:C:a:ctug:n:di:N') and $#ARGV != 0) {
    die $usage;
}
if (!$opt_o or !$opt_C) {
    die "$usage\n -o, and -C are all required.\n";
}
$opt_m //= $def_min;
$opt_n //= $def_min_reads;

my $count_classes = 'Both';
if ($opt_u) {
    if ($opt_t) {
        die "$usage\n-t and -u are mutually exclusive.\n";
    }
    $count_classes = 'Unique';
} elsif ($opt_t) {
    $count_classes = 'Total';
}

read_config($opt_C, my %config);
my $g2t_cdb_fn = $config{Genes}{gene2type};
if (!$g2t_cdb_fn or !-s $g2t_cdb_fn) {
    die "-C config file must define [Genes]gene2type as a cdb index "
      . "mapping gene id to gene types.\n";
}
my $g2n_cdb_fn = $config{Genes}{gene2names};
if (!$g2n_cdb_fn or !-s $g2n_cdb_fn) {
    die "-C config file must define [Genes]gene2names as a cdb index "
      . "mapping gene id to gene symbol and aliases.\n";
}
my $g2l_cdb_fn = $config{Genes}{gene2loc};
if (!$g2l_cdb_fn or !-s $g2l_cdb_fn) {
    die "-C config file must define [Genes]gene2loc as a cdb index "
      . "mapping gene id to genomic location.\n";
}

my $dn = shift;    #directory containing a counts file for each sample. Sample
#                  name is the file name (with a _counts.txt removed (if any)

my %keep_genes;
if ($opt_g) {
    open my $fh, '<', $opt_g
        or die "Unable to open file $opt_g for reading ($!). Stopped";
    while (my $line = <$fh>) {
        next if ($line =~ m/^#/);
        $line =~ s/\R$//;
        #ignore any additional columns
        my ($eg) = split(/\t/, $line);
        $keep_genes{$eg} = 1;
    }
    close $fh;
}


tie my %g2type, 'CDB_File', $g2t_cdb_fn
  or die "unable to tie to $g2t_cdb_fn ($!). Stopped";
my $g2loc_cdb_obj = tie my %g2loc, 'CDB_File', $g2l_cdb_fn
  or die "unable to tie to $g2l_cdb_fn ($!). Stopped";

my @in_fns = glob("$dn/*_counts.txt*");
if (!@in_fns) {
    die "$usage\nNo files of the form *_counts.txt in the input directory. "
      . "Should be raw_counts/raw. Stopped";
}


#Read assay2sample to map assay to sample (if present)
my %asy2smpl;
if ($opt_a) {
    open my $fh, '<', $opt_a
        or die "Unable to open file $opt_a for reading ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my ($asy, $smpl) = split(/\t/, $line);
        next if ($asy eq 'AssayID');
        $asy2smpl{$asy} = $smpl;
    }
    close $fh;
}

my $odn = '.';
if ($opt_o =~ m/\//) {
    ($odn = $opt_o) =~ s/\/[^\/]*$//;
    make_path($odn) if (!-d $odn);
}
my ($tfh, $merged_fn) = tempfile(DIR => $odn, UNLINK => 1);
close $tfh;
#Go through all the files. Grep out just the Gene counts, keep track of
#unambigous and total counts and add mito/nuclear and assay id.
#Sort so that all data for a gene is consecutive.
my %totals;
open my $ofh, "|sort -T $local_dn -k3,3 >$merged_fn"
    or die "Unable to open file $merged_fn after sort pipe ($!). Stopped";
foreach my $fn (@in_fns) {
    (my $assay = $fn) =~ s/.*\/|_counts.txt.*//g;
    my $cat_cmd = 'cat';
    if ($fn =~ m/\.gz$/) {
        $cat_cmd = 'zcat';
    }
    open my $fh, "$cat_cmd $fn|"
        or die "Unable to open file $fn for reading ($!). Stopped";

    LINE:
    while (my $line = <$fh>) {
        my ($type, $gene_id, $unique_cnts, $ambig_cnts) = split(/\t/, $line);
        if ($opt_N) {
            next LINE if ($type ne 'Gene' and $type ne 'Novel_Exon_Gene');
        } else {
            next LINE if ($type ne 'Gene');
        }
        #If we're discarding discontinued genes we need to convert any
        #ambiguous counts due soley to their presence to unambiguous.
        ##any that are still composite we discard, we'll get those counts
        #through ambiguous counts to the individual genes.
        if ($gene_id =~ m/[,;]/) {
            if ($opt_d) {
                my @genes;
                foreach my $id (split(/[;,]/, $gene_id)) {
                    if (!discontinued($id)) {
                        push @genes, $id;
                    }
                }
                if (scalar @genes == 1) {
                    $gene_id = $genes[0];
                    $unique_cnts += $ambig_cnts;
                    $ambig_cnts = 0;
                } else {
                    next LINE;
                }
            } else {
                next LINE;
            }
        }
        next LINE if (%keep_genes and !$keep_genes{$gene_id});
        my $source = eg2class($gene_id);
        next LINE if (!$source); #must be rRNA
        my $total_cnts = $unique_cnts + $ambig_cnts;
        if (%asy2smpl and my $smpl = $asy2smpl{$assay}) {
            $totals{$smpl}{$source}{unique} += $unique_cnts;
            $totals{$smpl}{$source}{total} += $total_cnts;
        } else {
            $totals{$assay}{$source}{unique} += $unique_cnts;
            $totals{$assay}{$source}{total} += $total_cnts;
        }
        print {$ofh} "$assay\t$source\t$gene_id\t$unique_cnts\t$total_cnts\n";
    }
    close $fh;
}

my @all_assays = sort keys %totals;
my $assay_cnt = scalar @all_assays;
my @all_samples;
if (%asy2smpl) {
    my %uni;
    @uni{values %asy2smpl} = ();
    @all_samples = sort keys %uni;
}
my $smpl_cnt = scalar @all_samples;



tie my %g2names, 'CDB_File', $g2n_cdb_fn
  or die "unable to tie to $g2n_cdb_fn ($!). Stopped";
my @titles = ('EntrezGene', 'GeneSymbol', 'Source', 'Unique/Total',
              'Min', 'NumZeros', 'Med', 'Max', 'Total');
my @all_smpl_asy;
if (%asy2smpl) {
    push @titles, @all_samples;
    @all_smpl_asy = @all_samples;
} else {
    push @titles, @all_assays;
    @all_smpl_asy = @all_assays;
}
open $ofh, '>', $opt_o
  or die "Unable to open file $opt_o for writing ($!). Stopped";
print {$ofh} join("\t", @titles), "\n";

#Read the combined file and do our counts.
open my $fh, '<', $merged_fn
    or die "Unable to open file $merged_fn for reading ($!). Stopped";

my $cur_id;
my $cur_source;
my %rpm;
my %counts;
LINE:
while (my $line = <$fh>) {
    chomp $line;
    my ($assay, $source, $gene_id, $unamb, $total) = split(/\t/, $line);


    if ($cur_id and  $cur_id ne $gene_id and %rpm) {
        process_one_id ($ofh, $count_classes, $opt_c, $opt_m, $opt_n, $opt_i, 
                        $cur_id, $cur_source, \%rpm, \%counts, \@all_smpl_asy, \%g2names);
        %rpm = ();
        %counts = ();
    } 
    if (%asy2smpl and my $smpl = $asy2smpl{$assay}) {
        my $smpl = $asy2smpl{$assay};
        if ( $totals{$smpl}{$source}{unique}) {
            $rpm{$smpl}{unique} += ($unamb / $totals{$smpl}{$source}{unique}) * 1_000_000;
        } else {
            $rpm{$smpl}{unique}  = 0;
        }
        $counts{$smpl}{unique}  += $unamb;
        if ( $totals{$smpl}{$source}{total}) {
            $rpm{$smpl}{total}  += ($total / $totals{$smpl}{$source}{total}) * 1_000_000;
        } else {
            $rpm{$smpl}{total}  = 0;
        }
        $counts{$smpl}{total}  += $total;
    } else {
        if ($totals{$assay}{$source}{unique}) {
            $rpm{$assay}{unique} = ($unamb / $totals{$assay}{$source}{unique}) * 1_000_000;
        } else {
            $rpm{$assay}{unique} = 0;
        }
        $counts{$assay}{unique} = $unamb;
        if ($totals{$assay}{$source}{total}) {
            $rpm{$assay}{total}  = ($total / $totals{$assay}{$source}{total}) * 1_000_000;
        } else {
            $rpm{$assay}{total}  = 0;
        }
        $counts{$assay}{total} = $total;
    }


    $cur_id = $gene_id;
    $cur_source = $source;
}
if (%rpm) {
    process_one_id ($ofh, $count_classes, $opt_c, $opt_m, $opt_n, $opt_i,
                    $cur_id, $cur_source,  \%rpm, \%counts, \@all_smpl_asy, \%g2names);
}

#Print the Total Reads
foreach my $src ('mito', 'nuclear') {
    if ($count_classes eq 'Both' or $count_classes eq 'Unique') {
        my @all_uniq_totals = map {$totals{$_}{$src}{unique}||0} @all_smpl_asy;
        my ($u_min, $u_num_z, $u_med, $u_max) = get_stats(\@all_uniq_totals);
        my $u_total = sum(@all_uniq_totals)||0;
        print {$ofh} join("\t", 'TotalReads', 'TotalReads', $src, 'Unique',
                                $u_min, $u_num_z, $u_med, $u_max, $u_total,
                                @all_uniq_totals), "\n";
    }
    if ($count_classes eq 'Both' or $count_classes eq 'Total') {
        my @all_tot_totals = map {$totals{$_}{$src}{total}||0} @all_smpl_asy;
        my ($t_min, $t_num_z, $t_med, $t_max) = get_stats(\@all_tot_totals);
        my $t_total = sum(@all_tot_totals)||0;
        print {$ofh} join("\t", 'TotalReads', 'TotalReads', $src, 'Total',
                                $t_min, $t_num_z, $t_med, $t_max, $t_total,
                                @all_tot_totals), "\n";
    }
}

exit;


#Look up a single EG id and report if we should suppress it (as rRNA) and
#whether it is mitochondrial or not.
#Return 0 to suppress, otherwise 'mito' or 'nuclear'.
sub eg2class {
    my ($eg) = @_;

    my $type = $g2type{$eg} || 'unknown';
    return 0 if ($type eq 'rRNA');
    my $loc = $g2loc{$eg} || $g2loc{"GeneID:$eg"} || 'unknown';
    if ($loc =~ m/^chrM/ or $loc =~ m/^MT/) {
        return 'mito';
    } else {
        return 'nuclear';
    }
}

sub discontinued {
    my $eg = shift;
    if ($g2type{$eg} eq 'discontinued') {
        return 1;
    } else {
        return 0;
    }
}




sub process_one_id {
    my ($ofh, $count_classes, $report_counts, $min_rpm, $min_reads, $indiv_limit, $gene_id, $src, 
        $rpm_href, $cnts_href, $all_id_aref, $g2nm_href) = @_;

    my @all_uniq_rpm = map {sprintf('%.3f', $rpm_href->{$_}{unique}||0)} @$all_id_aref;
    my ($u_min_rpm, $u_num_z_rpm, $u_med_rpm, $u_max_rpm) = get_stats(\@all_uniq_rpm);
    my $u_total_rpm = sum(@all_uniq_rpm);

    my @all_tot_rpm = map {sprintf('%.3f', $rpm_href->{$_}{total}||0)} @$all_id_aref;
    my ($t_min_rpm, $t_num_z_rpm, $t_med_rpm, $t_max_rpm) = get_stats(\@all_tot_rpm);
    my $t_total_rpm = sum(@all_tot_rpm);
    #Don't print if our max total counts are under the minimum RPM
    return if ($t_max_rpm < $min_rpm);

    my @all_tot_cnts;
    my ($t_min_cnts, $t_num_z_cnts, $t_med_cnts, $t_max_cnts);
    my $t_total_cnts;
    if ($min_reads or $report_counts) {
        @all_tot_cnts = map {$cnts_href->{$_}{total}||0} @$all_id_aref;
        ($t_min_cnts, $t_num_z_cnts, $t_med_cnts, $t_max_cnts) = get_stats(\@all_tot_cnts);
        $t_total_cnts = sum(@all_tot_cnts);
        return if ($t_max_cnts < $min_reads);
    }
    my @all_uniq_cnts;
    my ($u_min_cnts, $u_num_z_cnts, $u_med_cnts, $u_max_cnts);
    my $u_total_cnts;
    if ($report_counts) {
        @all_uniq_cnts = map {$cnts_href->{$_}{unique}||0} @$all_id_aref;
        ($u_min_cnts, $u_num_z_cnts, $u_med_cnts, $u_max_cnts) = get_stats(\@all_uniq_cnts);
        $u_total_cnts = sum(@all_uniq_cnts);
    }

    my $symbol = $g2nm_href->{$gene_id};
    if ($symbol) {
        $symbol =~ s/\t.*//;
    } else {
        $symbol = 'LOC' . $gene_id;
    }

    #Filter individual values that are below threshold and
    #replace them with a provided constant
    if ($indiv_limit and ($min_rpm or $min_reads)) {
        foreach my $i (0..$#all_tot_rpm) {
            my $suppress = 0;
            if ($all_tot_rpm[$i] < $min_rpm 
                or ($report_counts and $all_tot_cnts[$i] < $min_reads)) {
                    $all_tot_rpm[$i] = $indiv_limit;
                    $all_uniq_rpm[$i] = $indiv_limit;
                    if ($report_counts) {
                        $all_tot_cnts[$i] = $indiv_limit;
                        $all_uniq_cnts[$i] = $indiv_limit;
                    }
            }
        }
    }

    if ($count_classes eq 'Both' or $count_classes eq 'Unique') {
        if ($report_counts) {
            print {$ofh} join("\t", $gene_id, $symbol, $src, 'Unique',
                                    $u_min_cnts, $u_num_z_cnts, $u_med_cnts, $u_max_cnts,
                                    $u_total_cnts, @all_uniq_cnts), "\n";
        } else {
            print {$ofh} join("\t", $gene_id, $symbol, $src, 'Unique',
                                    $u_min_rpm, $u_num_z_rpm, $u_med_rpm, $u_max_rpm,
                                    sprintf('%.3f',$u_total_rpm), @all_uniq_rpm), "\n";
        }
    }
    if ($count_classes eq 'Both' or $count_classes eq 'Total') {
        if ($report_counts) {
            print {$ofh} join("\t", $gene_id, $symbol, $src, 'Total',
                                    $t_min_cnts, $t_num_z_cnts, $t_med_cnts, $t_max_cnts,
                                    $t_total_cnts, @all_tot_cnts), "\n";
        } else {
            print {$ofh} join("\t", $gene_id, $symbol, $src, 'Total',
                                    $t_min_rpm, $t_num_z_rpm, $t_med_rpm, $t_max_rpm,
                                    sprintf('%.3f',$t_total_rpm), @all_tot_rpm), "\n";
        }
    }
}

sub get_stats {
    my ($aref) = @_;

    if (!@$aref) {
        return (0,0,0,0);
    }
    my @sorted = sort {$a<=>$b} @$aref;
    my $min = $sorted[0];
    my $num_z = scalar (grep {$_==0} @sorted);
    my $max = $sorted[$#sorted];
    my $mid_idx = $#sorted/2;
    my $med;
    if ($mid_idx = int($mid_idx)) {
        $med = $sorted[$mid_idx];
    } else {
        $mid_idx = int($mid_idx);
        if ($mid_idx == 0) {
            $med = $sorted[0];
        } else {
            $med = ($sorted[$mid_idx] + $sorted[$mid_idx+1])/2;
        }
    }
    return ($min, $num_z, $med, $max);
}
