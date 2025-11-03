#!/bin/env perl
#===============================================================================
#
#         FILE:  report_combined_oddity_counts.pl
#
#        USAGE:  ./report_combined_oddity_counts.pl
#
#  DESCRIPTION:  We want a standard report to send to stats. This is an
#  attempt at it.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  01/5/15
#     REVISION:  ---
#     REVISION HISTORY:
# 0.03 John Calley 9/13/23
#     --Change to allow Ensembl style mitochondrial chr (MT as well as chrM)
# 0.02 John Calley 9/8/20
#     --Fixed a bad bug that was leading to significant data loss.
# 0.01 John Calley 1/5/15
#     --Hacked out of report_combined_counts.pl v 0.19.

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use List::Util qw(max min);
use List::MoreUtils qw(uniq);
use Config::Std;
use CDB_File;
use Fatal qw(close);
use Carp;
use BSD::Resource;
use File::Temp qw(tempfile);
use Data::Dumper;

my $DEBUG = 0;

my $max_local = 50_000;    #once we get this far away we assume that we'll get
     #no other data that overlaps and can safely flush things
my $def_min_cnt = 2;

our ($opt_o, $opt_m, $opt_C, $opt_O, $opt_k, $opt_M);

my $usage = <<"END_USAGE";
$0 -o fn [-O fn] -t type -C cfg [-k str] [-x] dn
-o fn      --File name for final results file.
             We actually generate two versions of this. One with the indicated
             file name that is set up for relatively straightforward use in
             normal contexts, and a 'rollup-ready' version that uses the above
             name with a 'rollup_' prefix.
[-O fn]    --File name for summary stats. 
[-k str]   --Remove data derived from one or more problematic sources.
             Sometimes we have very high rRNA levels in some samples, so we
             need to remove counts that may be affected by this. Similarly,
             sometimes we have very high mitochondrial in some but not other
             samples and want to be able to separate the mitoderived data from
             nuclear.
               Default is to report all data.
               -rRNA             --remove any counts that may be rRNA derived
               -mito             --remove any counts that may be mitochondrial
                                   in origin.
               -nuclear          --remove counts that may be nuclear derived
                                  (so that we can concentrate on the mitochondrial
                                  data)
               Ex:
                  -k '-mito,-rRNA'      --Remove both mitochondrial and rRNA
                  -k '-nuclear,-rRNA'   --Focus only on non-rRNA,
                                          mitochondrial data.
-C cfg     --Required config file with locations of gene data indices.
[-m #]     --Ignore entities that have a maximum number of reads in any sample
             less than or equal to this. The default is $def_min_cnt.

dn   Input directory.

Note: Current results are almost, but not quite, sorted appropriately for
tabix indexing.
END_USAGE

if (!getopts('o:O:m:C:k:M:') and $#ARGV != 0) {
    die $usage;
}
if (!$opt_o or !$opt_C) {
    die "$usage\n -o, and -C are required.\n";
}

$opt_m //= $def_min_cnt;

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
my $g2d_cdb_fn = $config{Genes}{gene2title};
if (!$g2d_cdb_fn or !-s $g2d_cdb_fn) {
    die "-C config file must define [Genes]gene2title as a cdb index "
      . "mapping gene id to gene description.\n";
}
my $g2l_cdb_fn = $config{Genes}{gene2loc};
if (!$g2l_cdb_fn or !-s $g2l_cdb_fn) {
    die "-C config file must define [Genes]gene2loc as a cdb index "
      . "mapping gene id to genomic location.\n";
}
my $gff_fn = $config{Genes}{gene_gff};
if (!$gff_fn or !-s $gff_fn) {
    die "-C config file must define [Genes]gene_gff as a tabix indexed "
      . "gff file.\n";
}
my $std_gff_fn = $config{Genes}{std_gene_gff};
if (!$std_gff_fn or !-s $std_gff_fn) {
    die "-C config file must define [Genes]std_gene_gff as a standard "
      . "(unsorted) gff file.\n";
}

my $dn = shift;    #directory containing a counts file for each sample. Sample

#                  name is the file name (with .txt.gz removed (if any)
my @counts;

my %smpl2index;
my $smpl_cnt = 0;

my %id2index;
my $id_cnt = 0;

tie my %g2type, 'CDB_File', $g2t_cdb_fn
  or die "unable to tie to $g2t_cdb_fn ($!). Stopped";
my $g2loc_cdb_obj = tie my %g2loc, 'CDB_File', $g2l_cdb_fn
  or die "unable to tie to $g2l_cdb_fn ($!). Stopped";

my $discard_rrna = 0;
my $discard_nuc  = 0;
my $discard_mito = 0;
if ($opt_k) {
    if ($opt_k =~ m/-rrna/i) {
        $discard_rrna = 1;
    }
    if ($opt_k =~ m/-mito/i) {
        $discard_mito = 1;
    }
    if ($opt_k =~ m/-nuclear/i) {
        $discard_nuc = 1;
    }
    if ($discard_nuc and $discard_mito) {
        die "$usage\nDiscarding both mitochondrial and nuclear data "
          . "makes no sense.\n";
    }
}

my @smpl_idx2sample;

my @in_fns = glob("$dn/*.txt.gz");

#Go through all the files.  Add the sample ID, and re-sort. Note that these
#are already sorted by position. To take advantage of this, and just do a
#merge rather than re-sorting from scratch, I could create a named pipe for each
#input file that adds the sample name and then run sort merge on all the
#pipes. Opting for simplicty right now, I'm just re-sorting everything.
#Another possibility would be to send it to BASH and use bash's ability to
#redirect from processes?

my $odn = '.';
if ($opt_o =~ m/\//) {
    ($odn = $opt_o) =~ s/\/[^\/]*$//;
}
my ($tfh, $merged_fn) = tempfile(DIR => $odn, UNLINK => !$DEBUG);
close $tfh;
if (!$opt_M) {
    open my $ofh, "|sort -T $odn -k1,1 -k2,2n -k3,3n >$merged_fn"
      or die "Unable to open file $merged_fn after sort pipe ($!). Stopped";

    foreach my $fn (@in_fns) {
        (my $sample = $fn) =~ s/.*\/|.txt.gz//g;

        my $smpl_idx = $smpl2index{$sample} // $smpl_cnt++;
        $smpl2index{$sample} = $smpl_idx;
        $smpl_idx2sample[$smpl_idx] = $sample;

        open my $fh, "zcat $fn| sed 's/\$/\t$sample/'|"
          or die
          "Unable to open file $fn for reading with grep ($!). Stopped";
        my $title_str = <$fh>;
        while (my $line = <$fh>) {
            if ($line =~ m/^chrM\t/ or $line =~ m/^MT\t/) {
                if (!$discard_mito) {
                    print {$ofh} $line;
                }
            } elsif (!$discard_nuc) {
                print {$ofh} $line;
            }
        }
    }
} else {
    $merged_fn = $opt_M;
    foreach my $fn (@in_fns) {
        (my $sample = $fn) =~ s/.*\/|.txt.gz//g;

        my $smpl_idx = $smpl2index{$sample} // $smpl_cnt++;
        $smpl2index{$sample} = $smpl_idx;
        $smpl_idx2sample[$smpl_idx] = $sample;
    }
}

#Open files and print titles.

tie my %g2names, 'CDB_File', $g2n_cdb_fn
  or die "unable to tie to $g2n_cdb_fn ($!). Stopped";
my @titles = (
    'Chr', 'Start', 'Stop',
    'EventType',       'EventSubtype',
    'EntrezGene',      'GeneSymbol',
    'OtherEntrezGene', 'OtherGeneSymbol'
);
open my $ofh, '>', $opt_o
  or die "Unable to open file $opt_o for writing ($!). Stopped";
print {$ofh} join("\t", @titles, @smpl_idx2sample), "\n";

my @roll_titles = (
    'UniqueID', 'EntrezGene', 'GeneSymbol', 'Oddity',
);
(my $roll_ofn = $opt_o) =~ s/([^\/]+)$/rollup_$1/;
open my $roll_ofh, '>', $roll_ofn
  or die "Unable to open file $roll_ofn for writing ($!). Stopped";
print {$roll_ofh} join("\t", @roll_titles,  @smpl_idx2sample), "\n";

#Read the combined file, merge any overlapping regions with the same event
#type and gene sets and print the results.
open my $fh, '<', $merged_fn
  or die "Unable to open file $merged_fn for reading ($!). Stopped";

my %local_info;
my %sum_counts_totals;
my %sum_counts;
my $kept_id_cnt = 0;
LINE:
while (my $line = <$fh>) {
    chomp $line;
    my (
        $chr,            $start,
        $stop,     $type,           $subtypes,
        $gene_ids, $other_gene_ids, $count, $sample
    ) = split(/\t/, $line);

    #$DEBUG = ($type eq 'multimap' and $chr eq 'chr14' and $start =~ m/^5032/);
    warn "$chr\t$start\t$stop\t$type\t$subtypes\t$sample\n" if ($DEBUG);
    #NOTE: We rely on separate gene ids being ';' delimited and INTERGENIC
    #boundary ids being ',' delimited.
    next LINE
      if (
        $opt_k
        and suppress_eg_set(
            $chr, $gene_ids, $discard_rrna, $discard_mito, $discard_nuc
        )
      );
    my $smpl_idx = $smpl2index{$sample};

    #check to see if this line overlaps with any of our local info, if so add
    #it appropriately. Flush any data that is no longer local (further away
    #than $max_local.
    my $r = $local_info{$type};
    my $cur;
    if ($r) {
        $cur = $r->{cur};
    }
    my @to_flush;
    if (  !$cur
        or $stop < $cur->{start}
        or $start > $cur->{stop}
        or $cur->{chr} ne $chr)
    {
        #We don't overlap with our 'current' range. Do the more time
        #consuming check to see if we overlap with any of our other
        #current regions and reset the 'current' values.
        #at the same time, identify any data that we should flush and remove
        #it from %local_info.
        #Note that we may end up with disconnected regions which overlap with
        #the current record. We pick one of these and update it for now. When
        #we flush we will combine overlapping regions to catch this situation.
        if ($r) {
            if ($cur) {

                #Push cur onto the original rec_list so we check to see if
                #we should flush it
                push @{ $r->{rec_list} }, $cur;
                warn "No overlap with existing cur\n" if ($DEBUG);
                undef $cur; #get rid of it since it should be our latest match

            } else {
                warn "No current cur\n" if ($DEBUG);
            }

            my @new_rec_list = ();
            my $found        = 0;
            foreach my $rec (@{ $r->{rec_list} }) {
                if (   $found
                    or $stop < $rec->{start}
                    or $start > $rec->{stop}
                    or $rec->{chr} ne $chr)
                {
               #Already found or no overlap with this one. Should we flush it?
                    if (   $rec->{chr} ne $chr
                        or $start - $rec->{stop} > $max_local)
                    {
                        warn "Pushing $rec->{start}, $rec->{stop} onto flush list\n" if ($DEBUG);
                        push @to_flush, $rec;
                    }
                    else {
                        #Not time to flush yet, keep it around
                        push @new_rec_list, $rec;
                        warn "No overlap with $rec->{start}, $rec->{stop} but keeping it\n" if ($DEBUG);
                    }
                }
                else {
                   #This record overlaps with our current. Make it the current
                   #record and update cur.
                    $cur   = $rec;
                    $found = 1;
                    warn "Overlap with $rec->{start}, $rec->{stop} Setting as current\n" if ($DEBUG);
                }
            }
            $r->{rec_list} = \@new_rec_list;

        }
    }

    if ($cur) {

        #We overlap with the 'current' region. Extend the current region
        #if appropriate and update counts, sub-types, gene ids and
        #other_gene ids.
        warn "Overlap of $start, $stop with current $cur->{start}, $cur->{stop}. Updating current\n" if ($DEBUG);

        $cur->{start} = min($cur->{start}, $start);
        $cur->{stop} = max($cur->{stop}, $stop);
        $cur->{subtypes}{$subtypes}          = 1;
        warn "Setting subtypes of $subtypes\n" if ($DEBUG);
        $cur->{genes}{$gene_ids}             = 1;
        $cur->{other_genes}{$other_gene_ids} = 1;
        $cur->{counts}[$smpl_idx] += $count;
    }
    else {
        warn "Creating new current $start, $stop.\n" if ($DEBUG);
        #Create a new current record
        $cur = {
            start => $start,
            stop  => $stop,
            chr   => $chr,
        };
        $cur->{subtypes}{$subtypes}          = 1;
        $cur->{genes}{$gene_ids}             = 1;
        $cur->{other_genes}{$other_gene_ids} = 1;
        $cur->{counts}[$smpl_idx] += $count;
        $local_info{$type}{cur} = $cur;
    }
    if (@to_flush) {
        flush_results($ofh, $roll_ofh, $type, \@to_flush, \$kept_id_cnt);
    }

}
foreach my $type (keys %local_info) {
    my $r   = $local_info{$type};
    my $cur = $r->{cur};
    push @{ $r->{rec_list} }, $cur;
    flush_results($ofh, $roll_ofh, $type, $r->{rec_list}, \$kept_id_cnt);
}

#print summaries
if ($opt_O) {
    print_summary($opt_O, \%sum_counts);
}
exit;

sub flush_results {
    my ($ofh, $roll_ofh, $type, $rec_lref, $kept_id_cnt_ref) = @_;

    #Pick off the first record, merge it with any overlapping records and
    #print the results. Repeat until done.
    my @records = @$rec_lref;
    while (@records) {
        my @new_recs;
        my $cur = shift @records;
        #$DEBUG = ($type eq 'multimap' and $cur->{chr} eq 'chr14' and $cur->{start} >=50329255);
        warn "Flush cur=$cur->{chr}:$cur->{start}-$cur->{stop}\n" if ($DEBUG);

        foreach my $rec (@records) {
            if (   $rec->{stop} < $cur->{start}
                or $rec->{start} > $cur->{stop}
                or $cur->{chr} ne $rec->{chr})
            {
                #Doesn't overlap with cur, put it back on the list
                warn "Flush $rec->{chr}:$rec->{start}-$rec->{stop} doesn't overlap, pushing\n" if ($DEBUG);
                push @new_recs, $rec;
            }
            else {
                warn "Flush $rec->{chr}:$rec->{start}-$rec->{stop} overlaps, combining\n" if ($DEBUG);
                #It overlaps, combine data
                $cur->{start} = min($cur->{start}, $rec->{start});
                $cur->{stop} = max($cur->{stop}, $rec->{stop});
                foreach my $subtype (keys %{ $rec->{subtypes} }) {
                    $cur->{subtypes}{$subtype} = 1;
                }
                foreach my $gene_ids (keys %{ $rec->{genes} }) {
                    $cur->{genes}{$gene_ids} = 1;
                }
                foreach my $other_gene_ids (keys %{ $rec->{other_genes} }) {
                    $cur->{other_genes}{$other_gene_ids} = 1;
                }
                foreach my $smpl_idx (0 .. $#{ $rec->{counts} }) {
                    $cur->{counts}[$smpl_idx] +=
                      $rec->{counts}[$smpl_idx] || 0;
                }
            }
        }
        @records = @new_recs;
        #We've combined all records that overlap with $cur, print it
        print_one_line($ofh, $roll_ofh, $type, $cur, $kept_id_cnt_ref);
    }
}

sub print_one_line {
    my ($ofh, $roll_ofh, $type, $rec, $kept_id_cnt_ref) = @_;

    my $uid = "O:$$kept_id_cnt_ref";
    $$kept_id_cnt_ref++;

    #The subtypes, genes and other_genes hashes may have duplication due to
    #different sets of ';' delimited strings, clean this up
    my %subtypes;
    foreach my $subtype_str (keys %{ $rec->{subtypes} }) {
        foreach my $subtype (split(/;/, $subtype_str)) {
            $subtypes{$subtype} = 1;
        }
    }
    my $subtype_str = join(';', sort keys %subtypes);
    my %genes;
    foreach my $gene_str (keys %{ $rec->{genes} }) {
        foreach my $gene (split(/;/, $gene_str)) {
            $genes{$gene} = 1;
        }
    }
    my $gene_ids = join(';', sort keys %genes);
    my %other_genes;
    foreach my $other_gene_str (keys %{ $rec->{other_genes} }) {
        foreach my $other_gene (split(/;/, $other_gene_str)) {
            $other_genes{$other_gene} = 1;
        }
    }
    my $other_gene_ids = join(';', sort keys %other_genes);

    my $cnts_aref = $rec->{counts};
    if ($opt_O) {
        foreach my $smpl_num (0 .. $#{$cnts_aref}) {
            my $cnt = $cnts_aref->[$smpl_num]||0;
            if ($cnt) {
                $sum_counts{$type}{$subtype_str}{read_count}[$smpl_num] +=
                  $cnt;
                $sum_counts{$type}{$subtype_str}{cluster_count}[$smpl_num]++;
            }
        }
    }
    my @names;
    foreach my $eg (sort keys %genes) {
        next if ($eg eq 'NA');
        if ($eg =~ m/NON-GENIC CONTIG/) {
            push @names, "INTERGENIC(CHR_START,CHR_END)";
        }elsif ($eg =~ m/INTERGENIC\((.*)\)/) {
            push @names, intergenic_name($1);
        } else {
            my $nm_res = $g2names{$eg} || "\t";
            my ($nm, $al) = split(/\t/, $nm_res);
            push @names, ($nm || "LOC$eg");
        }
    }
    my @other_names;
    foreach my $eg (sort keys %other_genes) {
        next if ($eg eq 'NA');
        if ($eg =~ m/NON-GENIC CONTIG/) {
            push @other_names, "INTERGENIC(CHR_START,CHR_END)";
        } elsif ($eg =~ m/INTERGENIC\((.*)\)/) {
            push @other_names, intergenic_name($1);
        } else {
            my $nm_res = $g2names{$eg} || "\t";
            my ($nm, $al) = split(/\t/, $nm_res);
            push @other_names, ($nm || "LOC$eg");
        }
    }
    my @out    = (
        $rec->{chr}, $rec->{start}, $rec->{stop}, $type, $subtype_str,
        $gene_ids, join('///', @names) || 'NA',
        $other_gene_ids, join('///', @other_names) || 'NA'
    );
    my @roll_out    = (
        $uid, $gene_ids, join('///', @names),
        "$rec->{chr}:$rec->{start}-$rec->{stop}($type:$subtype_str)",
    );
    my @counts;
    my $max_cnt = 0;
    foreach my $idx (0..$smpl_cnt) {
        my $cnt = $cnts_aref->[$idx]||0;
        if ($cnt > $max_cnt) {
            $max_cnt = $cnt;
        }
        push @counts, $cnt;
    }
    if ($max_cnt >= $opt_m) {
        print {$ofh} join("\t", @out, @counts), "\n";
        print {$roll_ofh} join("\t", @roll_out, @counts), "\n";
    }
}

sub intergenic_name {
    my ($eg_pair_str) = @_;

    my @eg_pair = split(/,/, $eg_pair_str);

    my @nms;
    foreach my $eg (@eg_pair) {
        if ($eg =~ m/CHR_/) {
            push @nms, $eg;
        } else {
            my $nm_res = $g2names{$eg} || "\t";
            my ($nm, $al) = split(/\t/, $nm_res);
            $nm ||= "LOC$eg";
            push @nms, $nm;
        }
    }
    return "INTERGENIC($nms[0],$nms[1])";
}

#print the summary count totals report
sub print_summary {
    my ($ofn, $sum_cnts_href) = @_;

    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!). Stopped";
    my @titles = ('EventType', 'EventSubtype', 'CountType', 'Assay');
    print {$ofh} join("\t", @titles, 'Count'), "\n";
    foreach my $type (keys %$sum_cnts_href) {
        foreach my $sub_type (keys %{ $sum_cnts_href->{$type} }) {
            foreach
              my $count_type (keys %{ $sum_cnts_href->{$type}{$sub_type} })
            {
                my $r =
                  $sum_cnts_href->{$type}{$sub_type}{$count_type};
                foreach my $smpl_num (0 .. $#smpl_idx2sample) {
                    my $raw_sample_name = $smpl_idx2sample[$smpl_num];
                    my @out             = (
                        $type, $sub_type, $count_type,
                        $raw_sample_name, ($r->[$smpl_num] || 0)
                    );
                    print {$ofh} join("\t", @out), "\n";
                }
            }
        }
    }
    close $ofh;
}

sub suppress_eg_set {
    my ($chr, $eg_str, $d_r, $d_m, $d_n) = @_;

    if ($chr eq 'chrM') {
        return 1 if ($d_m);
    } else {
        return 1 if ($d_n);
    }
    my @eg_set = split(/;\s*/, $eg_str);
    if ($d_r) {
        foreach my $eg (@eg_set) {
            next if ($eg eq 'NA' or $eg =~ m/INTERGENIC/);
            my $type = $g2type{$eg} || 'unknown';
            return 1 if ($d_r and $type eq 'rRNA');
        }
    }
    return 0;
}

