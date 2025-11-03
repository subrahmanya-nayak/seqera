#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  report_combined_counts.pl
#
#        USAGE:  ./report_combined_counts.pl
#
#  DESCRIPTION:  We want a standard report to send to stats. This is an
#  attempt at it.
#      One file each for Exons, Junctions, Genes, and Genes + NovelExonGenes
#      Include only unambiguous counts
#      One column per sample.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  08/29/12 12:56:18 EDT
#     REVISION:  ---
#     REVISION HISTORY:
# 0.30 John Calley 9/13/2023
#    --Changes to accept Ensembl style chromosome names (1,2..X,Y,MT)
# 0.29 James Scherschel 8/11/2023
#    --Added print statement immediately before a common failure point
#      (due to corrupted counts files)
# 0.28 James Scherschel 4/5/2023
#    --Allow alias to be a null string (occurred for non-human species including,
#      I believe, cyno, mouse, and rat)
# 0.27 John Calley 8/6/19
#    --One exceptionally deep project (samples > 600MR) we were running out of
#    disk space on hpc nodes and not always properly catching the error.
#    Protected two pipes by running under bash with pipefail to address this.
#    --Also added compression of sort temp files
# 0.26 John Calley 8/5/19
#    --We were keeping track of smpl totals but never using them for anything
#    so I removed this.
#    --Added -N argument to produce summary reports to based on the set of
#    genes that are expressed w/out regard to their expression level. This 
#    seems useful in some cases but is definitely an experiment.
# 0.25 John Calley 11/19/18
#    -Added reading 'interesting_regions' when available (currently only Human
#    B37) to add information about Immune classes (HLA,TCR, Ig) and anything
#    else we want to add at some later time.
# 0.24 John Calley 5/17/16
#     -Introduced an error below where complex exon names got identical start
#     and stop coordinates in many cases. I believe I fixed this. Yuhao
#     identified the issue.
# 0.23 John Calley 10/15/15
#     --We were only going through the set of potentially overlapping exons
#     once in make_complex_exon_name. This mean that, depending on the order
#     of the components, we could miss overlaps. The result was that counts for
#     complex exons could get split under different names. Empirically this
#     was happening quite rarely, and for some reason was much more common in
#     miRNA loci. It showed up in a comparison of results of the same
#     analysis being done at LCC and in China by Naveed.
#     --Also added 'sort' before keys in several locations to try to minimize
#     accidental output differences that make comparisons difficult.
# 0.22 John Calley 8/20/15
#     --The Rat RN6 gene models have the following entry:
#      ID=id628106;Parent=rna62333;gbkey=tRNA;gene=Trnf;product=tRNA-Phe;loc=5p3p;exon_type=UTR
#      which does not contain a gene id. This caused us to die in
#      get_all_gene_info. Changed this to a warning. This will probably cause
#      other problems downstream.
# 0.21 John Calley 5/19/15
#     --Running into out of memory problems with the rollup summaries now so
#     have to switch them over to the new method as well. What a pain...
#     Note that the filtering is now only done 'post' exon name
#     simplification. Previously it was done both pre and post. This means
#     that we now have a few more exons that survive the rollup filtering.
# 0.20 John Calley 3/30/15
#     --Switched -T argument to the big sort to be in /node/scratch instead of
#     in the output directory. Hopefully this will cut down on the large IO
#     load we're seeing.
# 0.19 John Calley 10/13/14
#     --Fixed a crash when there was absolutely no data to print.
# 0.18 John Calley 9/26/14
#     --Fixed a terrible bug that was resulting in a huge loss of data.
# 0.17 John Calley 9/9/14
#     --Need a radically different approach. We are still running out of
#     mamory and very slow on some data sets. The new approach is the
#     following:
#           1) Build a merged single file containing only the counts of
#           interest and with the sample name in the file. Then generate the
#           combined counts from this file.
#           2) Immediately this gives us the ability to require the -m min_cnts before we
#           store any counts, which will make our data much smaller. It also
#           gives us the ability (at some point) to be smarter and only keep
#           track of much smaller subsets of the data since everything
#           relevant to a single item is colocated.
#    --Also changed output so we get 0's all the way to the end of line.
#    Previously lines got trucated when all the remaining counts were 0.
# 0.16 John Calley 9/8/14
#     --Fixed a division by 0 problem when there is very little data.
# 0.15 John Calley 8/28/14
#     --Made some changes to make this a drop in replacement for the old
#     rollup script. Still can't handle subtracting junctions. I may want to
#     do this when I reimplement counting.
#     --Removed printing of empty junction names for junctions spanning two
#     genes. Need to handle these better in the initial counts!
# 0.14 John Calley 8/21/14
#     --The code to remove exon counts that are derived from junction reads is
#     not quite working. I've put it under an option (-j) for the moment so that we
#     can use the code without necessarily using this. It would be a lot
#     easier to do this as part of a rewrite of the full counting code...
# 0.13 John Calley 6/19/14
#     --Pretty radical changes:
#          --Switch %counts to an array of arrays rather than a hash of hashes.
#            This ought to be much more memory efficient.
#          --Optionally produce 'rollup-ready' output this means:
#             1) Distribute reads that are gene level ambiguous to all the
#             genes so that the rollup can try to figure out where they make
#             the most sense. As part of this, combine all ambiguous exons
#             within a gene into a single super-exon.
#             2) Remove exon counts that are reflected in junction counts
#             so that we get no double counting when we use both junctions
#             and exons. Do this in such a way that when we add novel
#             junctions we do not screw this up...
#          --Cap the Type and Location totals at 1%, recording everything else
#          as 'Other_Category'. The tiny categories were swamping out some downstream
#          analyses and have no real value. Also added a Total Counts for each
#          of these. We'll use this for the read counts that get stored in the
#          design file.
#          --Remove the -x Xenograft processing since we no longer do this in
#           the way envisaged here.
#          --Changed delimiter between Location x Type names to be ' x '. The
#          old '-' was ambiguous.
#          changed non chr chromosomal location to 'other_contig' from the
#          unclear 'other'.
# 0.12 John Calley 2/5/14
#     --Switched config 'General' category to 'Genes'
# 0.11 John Calley 1/28/14
#     --Added prot_only.
# 0.10 John Calley and Phil Ebert 1/14/14
#    --Changed -m default to 0 for junctions.
# 0.09 John Calley 8/26/13
#  --Had NovelExonGene instead of Novel_Exon_Gene. This was preventing titles
#  in the genes_plus report from printing properly.
# 0.08 John Calley 8/19/13
#  --Added use Fatal close
# 0.07 John Calley 6/28/13
#   --Had wierd dropped gene ids in some of the raw exon counts. Can't figure out
#   what happened. No errors and the exon boundaries were correct. Only
#   happened in a few samples for a very few exons). I think it must have been
#   some kind of transient file system glitch. Very bothersome. Anyway, added
#   more detailed warning message
#   NOTE added 8/22/13. The above issue was due to a bug in bam2simplecounts
#   that has been fixed. Left the patch here in place as it shouldn't cause a
#   problem and I don't want to screw something up by removing it.
# 0.06 John Calley 5/2/13
#   --Fixed a trivial typo (Tupe for Type) that was causing the joint Location x
#     Type counts to not show up.
# 0.05 John Calley 4/5/13
#   --Added summary stats to this script (instead of being in a separate
#     script.
#   --Added -k to remove rRNA and/or mitochondrial derived data
#   --Added gene symbol and description annotation
#   --Added unique id column
#   --Added use of config file (-C) to manage all the accessory data needed
#     for this.
# 0.04 John Calley 3/11/13
#   --Added -m argument to prune really low read count data.
# 0.03 John Calley 3/8/13
#   --Added arguments and usage
#   --Only do one type at a time
#   --Added ability to process xenograft results.
#   --Added switching gene_id delimiter to ';' instead of ',' to avoid
#     confusing Excel.
# 0.02 John Calley 3/7/13
#   --Quick and dirty fix to reduce memory usage. Read the input files four
#   times. Once for each of the four counts types.
#===============================================================================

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

my $DEBUG = 0;
my $local_dn = '.'; #Should be in config

my $min_pct = .01;    #minimum 1%
my $min_norm_cnt = 50;

our ($opt_o, $opt_t, $opt_m, $opt_C, $opt_O, $opt_N, $opt_k, $opt_j);

my $usage = <<"END_USAGE";
$0 -o fn [-O fn] -t type -C cfg [-k str] [-x] dn
-o fn      --File name for final results file.
[-O fn]    --File name for summary stats. Not allowed for rollup (would have
             lots of multi-counting).
[-N fn]    --File name for normalized summary stats. These count once per gene
             over $min_norm_cnt reads. This measures the distributions of
             expressed genes whereas the -O report measures the distribution
             of reads.  Not allowed for rollup (would have lots of
             multi-counting).
-t type    --One of Gene, Novel_Exon_Gene, Exon, Junction, Rollup
             Note that Novel_Exon_Gene sums both Gene and Novel_Exon_Gene
             counts.
             Rollup does special things to produce an appropriate input for
             Rick's rollup. In particular:
               -We allocate counts that are ambiguous with respect to gene
                against the appropriate objects for all genes. This is double
                counting but allows us to assess through the rollup where the
                counts best explain things.
               -We remove junction counts from exon counts so that junctions
                are not counted 3 times (once for the junction and once for
                the exon on each end). (((((NOT WORKING--use -j))))
               -Counts for sets of junctions (comma delimited) are separated
                into the individual component junctions.
               -Since this produces two output files (exons and junctions) we
                need to interpret -m and -o a bit differently. -o is
                interpretted as a prefix to which '_exons.txt' or
                '_junctions.txt' is added as appropriate.
                -m is used for both junctions and exons and defaults to 2.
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
               prot_only         --Return only counts that may be derived from
                                   protein coding genes (but may overlap with 
                                   non-coding).
               Ex:
                  -k '-mito,-rRNA'      --Remove both mitochondrial and rRNA
                  -k '-nuclear,-rRNA'   --Focus only on non-rRNA,
                                          mitochondrial data.
-C cfg     --Required config file with locations of gene data indices.
[-m #]     --Ignore entities that have a maximum number of reads in any sample
             less than or equal to this. The default is 0 for junctions, 2 for
             everything else except Nove_Exon_Gene, which defaults to 50.
[-j]       --Experimental removal of exon counts that occur in the junction
             counts. This is NOT working at the moment.

dn   Input directory.

For gene and novel_exon_gene we add gene symbol, aliases, and description. For
exon and junction we only add the gene symbol. This is for consistency with
historical reports.
END_USAGE

if (!getopts('o:O:N:t:m:C:k:j') and $#ARGV != 0) {
    die $usage;
}
if (!$opt_o or !$opt_t or !$opt_C) {
    die "$usage\n -o, -t, and -C are all required.\n";
}

my $report_type;
if ($opt_t =~ m/^exon$/i) {
    $report_type = 'Exon';
    $opt_m ||= 2;
}
elsif ($opt_t =~ m/^junction$/i) {
    $report_type = 'Junction';
    $opt_m ||= 0;
}
elsif ($opt_t =~ m/^gene$/i) {
    $report_type = 'Gene';
    $opt_m ||= 2;
}
elsif ($opt_t =~ m/^novel_exon_gene$/i) {
    $report_type = 'Novel_Exon_Gene';
    $opt_m ||= 2;
}
elsif ($opt_t =~ m/^rollup$/i) {
    $report_type = 'Rollup';
    $opt_m ||= 2;
    if ($opt_O or $opt_N) {
        die "$usage\nNo -O/N summary for rollup is allowed.\n";
    }
}
else {
    die
"$usage\nExpected -t to be Exon, Junction, Gene, Novel_Exon_Gene, or Rollup. Got $opt_t\n";
}

read_config($opt_C, my %config);
my $g2t_cdb_fn = $config{Genes}{gene2type};
if (!$g2t_cdb_fn or !-s $g2t_cdb_fn) {
    die "-C config file must define [Genes]gene2type as a cdb index "
      . "mapping gene id to gene types.\n";
}
my $int_rgn_fn = $config{Genes}{interesting_regions};
my %eg2rgn_class;
if (!$int_rgn_fn or !-s $int_rgn_fn) {
    ###This is not required as currently we only define it for Human B37.
    #die "-C config file must define [Genes]interesting_regions\n";
} else {
    open my $fh, '<', $int_rgn_fn
        or die "Unable to open file $int_rgn_fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my ($org, $bld, $sup_class, $class, $nm, $loc, $eg_id)
           = split(/\t/, $line);
        if ($eg_id) {
            $eg2rgn_class{$eg_id} = $class;
        }
    }
    close $fh;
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

#                  name is the file name (with a _counts.txt removed (if any)

my %smpl2index;
my $smpl_cnt = 0;

#Also for rollup, we're going to need to process all the exons and junctions
#associated with a particular gene together, so we need an index from gene id
#to exon and junction indexes.
my %gene2indices;

tie my %g2type, 'CDB_File', $g2t_cdb_fn
  or die "unable to tie to $g2t_cdb_fn ($!). Stopped";
my $g2loc_cdb_obj = tie my %g2loc, 'CDB_File', $g2l_cdb_fn
  or die "unable to tie to $g2l_cdb_fn ($!). Stopped";

my $discard_rrna   = 0;
my $discard_nuc    = 0;
my $discard_mito   = 0;
my $keep_prot_only = 0;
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
    if ($opt_k =~ m/prot_only/i) {
        $keep_prot_only = 1;
    }
    if ($discard_nuc and $discard_mito) {
        die "$usage\nDiscarding both mitochondrial and nuclear data "
          . "makes no sense.\n";
    }
}

my @smpl_idx2sample;

#Note that the genes_plus counts include both the Gene and the NovelExonGene
#counts
print_usage ('Begin') if ($DEBUG);
my @in_fns = glob("$dn/*_counts.txt");


#Go through all the files. Grep out just the data types we care about. Add the
#sample ID, and sort by object id and merge.
my $keep_type_re;
#Note: The '\' before '|' is required for default grep regex
if ($report_type eq 'Rollup') {
    $keep_type_re = '^Junction\|^Exon';
} elsif ($report_type eq 'Novel_Exon_Gene') {
    $keep_type_re = '^Novel_Exon_Gene\|^Gene';
} elsif ($report_type eq 'Junction') {
    $keep_type_re = '^Junction';
} elsif ($report_type eq 'Gene') {
    $keep_type_re = '^Gene';
} elsif ($report_type eq 'Exon') {
    $keep_type_re = '^Exon';
} else {
    die "Unexpected type requested $report_type.\n";
}

my $odn = '.';
if ($opt_o =~ m/\//) {
    ($odn = $opt_o) =~ s/\/[^\/]*$//;
}
my ($tfh, $merged_fn) = tempfile(DIR => $odn, UNLINK => 1);
close $tfh;
#if (0) to allow temporary post sorting input hack
if (1) {
    my $sort_field = '-k3,3';
    #Normally we sort by ID.
    if ($report_type eq 'Rollup') {
        #For rollup, we sort by (individual, split) gene id
        $sort_field = '-k 6,6';
    }

    open my $ofh, "|/bin/bash -c \"set -o pipefail;sort --compress-program=gzip -T $local_dn $sort_field >$merged_fn\""
        or die "Unable to open file $merged_fn after sort pipe ($!). Stopped";

    foreach my $fn (@in_fns) {
        (my $sample = $fn) =~ s/.*\/|_counts.txt//g;

        my $smpl_idx = $smpl2index{$sample} // $smpl_cnt++;
        $smpl2index{$sample} = $smpl_idx;
        $smpl_idx2sample[$smpl_idx] = $sample;

        my $cmd = "/bin/bash -c \"set -o pipefail;grep \'$keep_type_re\' $fn| sed \'s/^/$sample\\t/\'\"";
        #warn "CMD = $cmd\n";
        open my $fh, "$cmd|"
            or die "Unable to open file $fn for reading with grep ($!). Stopped";
        #For Rollup we need to split and copy records that have multiple gene
        #ids
        if ($report_type eq 'Rollup') {
            while (my $line = <$fh>) {
                chomp $line;
                my ($sample, $line_type, $id, $unamb, $amb, $gene_ids) = split(/\t/, $line);
                foreach my $eg (split(/[,;]/, $gene_ids)) {
                    print {$ofh} join("\t", $sample, $line_type, $id, $unamb, $amb, $eg), "\n";
                }
            }
        } else {
            while (my $line = <$fh>) {
                print {$ofh} $line;
            }
        }
    }
} else {
    ################### Hack to read in post sorted tmp file
    foreach my $fn (@in_fns) {
        (my $sample = $fn) =~ s/.*\/|_counts.txt//g;

        my $smpl_idx = $smpl2index{$sample} // $smpl_cnt++;
        $smpl2index{$sample} = $smpl_idx;
        $smpl_idx2sample[$smpl_idx] = $sample;
    }
    $merged_fn = 'tmp_in';
}

#Open files and print titles.  It's easier to do all the title stuff together.
tie my %g2names, 'CDB_File', $g2n_cdb_fn
  or die "unable to tie to $g2n_cdb_fn ($!). Stopped";
my %g2title;
my @titles;
if ($report_type eq 'Junction') {
    @titles = ('UniqueID', 'EntrezGene', 'GeneSymbol', 'Junction');
}
elsif ($report_type eq 'Exon') {
    @titles = ('UniqueID', 'EntrezGene', 'GeneSymbol', 'Exon');
}
elsif ($report_type eq 'Gene') {
    @titles =
      ('UniqueID', 'EntrezGene', 'GeneSymbol', 'Aliases', 'Description');
    tie %g2title, 'CDB_File', $g2d_cdb_fn
      or die "unable to tie to $g2d_cdb_fn ($!). Stopped";
}
elsif ($report_type eq 'Novel_Exon_Gene') {
    @titles =
      ('UniqueID', 'EntrezGene', 'GeneSymbol', 'Aliases', 'Description');
    tie %g2title, 'CDB_File', $g2d_cdb_fn
      or die "unable to tie to $g2d_cdb_fn ($!). Stopped";
}

my ($ofh, $ofh_e, $ofh_j);
if ($report_type eq 'Rollup') {
    @titles =  ('UniqueID', 'EntrezGene', 'GeneSymbol');
    my $ofn_e = "${opt_o}_exons.txt";
    open $ofh_e, '>', $ofn_e
       or die "Unable to open file $ofn_e for writing ($!). Stopped";
    print {$ofh_e} join("\t", @titles, 'Exon', @smpl_idx2sample), "\n";

    my $ofn_j = "${opt_o}_junctions.txt";
    open $ofh_j, '>', $ofn_j
       or die "Unable to open file $ofn_j for writing ($!). Stopped";
    print {$ofh_j} join("\t", @titles, 'Junction', @smpl_idx2sample), "\n";
} else {
    open $ofh, '>', $opt_o
      or die "Unable to open file $opt_o for writing ($!). Stopped";
    push @titles, @smpl_idx2sample;
    print {$ofh} join("\t", @titles), "\n";
}

#Read the combined file and do our counts.
#Formerly we combined this for Rollup and non-rollup but now we can do the
#non-rollup very efficiently because we only need local context. The rollup
#requires all information related to a single gene to be available before we
#can process anything. Clearly we could be smarter about rollup context, but
#for now I'm going to keep having it just read the whole thing before
#processing anything.
open my $fh, '<', $merged_fn
    or die "Unable to open file $merged_fn for reading ($!). Stopped";

my $cur_id;
my $cur_type;
my $cur_gene_ids;
my @local_counts = (0) x $smpl_cnt;   #Counts for just a single ID
my %local_ex_counts;
my %local_jnc_counts;
#sum_counts is based on the number of reads. This means that highly expressed
#genes dominate the counts.
my %sum_counts;
#norm_sum_counts just count the number o genes expressed over $min_norm_cnt,
#so they are representative of the range of genes expressed rather than of the
#number of reads.
my %norm_sum_counts;

my $kept_id_cnt = 0;

my %gene_info;
if ($report_type eq 'Rollup') {
    get_all_gene_info($std_gff_fn, \%gene_info);
}
LINE:
while (my $line = <$fh>) {
    chomp $line;
    my ($sample, $line_type, $id, $unamb, $amb, $gene_ids) = split(/\t/, $line);


    if (!$gene_ids) { print "Last line before error: \n".$line."\n"; }
    $gene_ids =~ s/,/;/g;
    if ($line_type =~ m/Gene/) {
        $id =~ s/,/;/g;
    }

    next LINE if (!$unamb);

    next LINE if ( $opt_k
                    and suppress_eg_set(
                        $gene_ids,    $discard_rrna, $discard_mito,
                        $discard_nuc, $keep_prot_only
                    )
                  );
    my $smpl_idx = $smpl2index{$sample};
    if (    $report_type ne 'Rollup' ) {
        if ($cur_id and  $cur_id ne $id 
            and @local_counts) {
            process_one_id ($report_type, $cur_id, $cur_type, $cur_gene_ids, \@local_counts);
            @local_counts = (0) x $smpl_cnt;
        } 
        $local_counts[$smpl_idx] += $unamb;
    } else { #Rollup
        if ( $cur_gene_ids and $cur_gene_ids ne $gene_ids
             and (%local_ex_counts or %local_jnc_counts) ) {
            flush_rollup_gene($ofh_e, $ofh_j, $cur_gene_ids, \%local_ex_counts, \%local_jnc_counts,
                \$kept_id_cnt, \%gene_info);
            %local_ex_counts = ();
            %local_jnc_counts = ();
        } 
        if ($line_type eq  'Exon') {
            $local_ex_counts{$id}[$smpl_idx] += $unamb;
        } else {
            $local_jnc_counts{$id}[$smpl_idx] += $unamb;
        }
    }


    $cur_id = $id;
    $cur_type = $line_type;
    $cur_gene_ids = $gene_ids;
}
if ($report_type ne 'Rollup' and @local_counts) {
    process_one_id ($report_type, $cur_id, $cur_type, $cur_gene_ids, \@local_counts);
} elsif (    $report_type eq 'Rollup'
         and (%local_ex_counts or %local_jnc_counts)) {
    flush_rollup_gene($ofh_e, $ofh_j, $cur_gene_ids, \%local_ex_counts, \%local_jnc_counts,
        \$kept_id_cnt, \%gene_info);
}


if ($opt_O) {
    print_summary($opt_O, \%sum_counts);
}
if ($opt_N) {
    print_summary($opt_N, \%norm_sum_counts);
}
exit;

#Note: $ofh and $kept_id_cnt $opt_O, and %sum_counts  are passed globally
sub print_one_line {
    my ($report_type, $id, $gene_ids, $cnts_aref) = @_;

    my $uid_prefix = 'G';
    if ($report_type eq 'Exon') {
        $uid_prefix = 'E';
    }
    elsif ($report_type eq 'Junction') {
        $uid_prefix = 'J';
    }
    my $uid = "$uid_prefix:$kept_id_cnt";
    $kept_id_cnt++;

    my @out;
    if ($opt_O or $opt_N) {
        my ($chr, $gene_type) = classify_eg_set($gene_ids);
        if (!$chr or !$gene_type) {
            warn
"Missing chr $chr or type $gene_type for gene $gene_ids for ID $id. Something is wrong";
            $chr       ||= 'unknown';
            $gene_type ||= 'unknown';
        }
        foreach my $smpl_num (0 .. $#{$cnts_aref}) {
            my $cnt = $cnts_aref->[$smpl_num];
            if ($opt_O) {
                $sum_counts{'Location'}{$chr}[$smpl_num] += $cnt;
                $sum_counts{'Gene Type'}{$gene_type}[$smpl_num] += $cnt;
                $sum_counts{'Location x Type'}{"$chr x $gene_type"}[$smpl_num] += $cnt;
            }
            if ($opt_N and $cnt >= $min_norm_cnt) {
                $norm_sum_counts{'Location'}{$chr}[$smpl_num]++;
                $norm_sum_counts{'Gene Type'}{$gene_type}[$smpl_num]++;
                $norm_sum_counts{'Location x Type'}{"$chr x $gene_type"}[$smpl_num]++;
            }
        }
    }
    my @names;
    my @aliases;
    my @titles;
    foreach my $eg (split(/;/, $gene_ids)) {
        my $nm_res = $g2names{$eg} || "\t";
        my ($nm, $al) = split(/\t/, $nm_res);
        push @names, ($nm || "LOC$eg");
        push @aliases, $al//'';
        push @titles, ($g2title{$eg} || 'No description');
    }
    if ($report_type eq 'Exon' or $report_type eq 'Junction') {
        @out = ($uid, $gene_ids, join('///', @names), $id);
    }
    else {
        @out = (
            $uid, $id,
            join('///', @names),
            join('///', @aliases),
            join('///', @titles)
        );
    }
    push @out, @{$cnts_aref};
    print {$ofh} join("\t", @out), "\n";
}

#print the summary count totals report
sub print_summary {
    my ($ofn, $sum_cnts_href) = @_;

    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!). Stopped";
    my @titles = ('Class Type', 'Class', 'Sample');
    print {$ofh} join("\t", @titles, 'Count'), "\n";
    foreach my $class ('Location', 'Gene Type', 'Location x Type') {
        foreach my $sub_class (sort keys %{ $sum_cnts_href->{$class} }) {

            #we suppress lines with all 0 values
            my $print = 0;
            foreach my $smpl_num (0 .. $#smpl_idx2sample) {
                if ($sum_cnts_href->{$class}{$sub_class}[$smpl_num]) {
                    $print = 1;
                    last;
                }
            }
            if ($print) {
                foreach my $smpl_num (0 .. $#smpl_idx2sample) {
                    my @out = ($class, $sub_class);
                    my $raw_sample_name = $smpl_idx2sample[$smpl_num];
                    push @out, $raw_sample_name,
                      ($sum_cnts_href->{$class}{$sub_class}[$smpl_num] || 0);
                    print {$ofh} join("\t", @out), "\n";
                }
            }
        }
    }
    close $ofh;
}

sub suppress_eg_set {
    my ($eg_str, $d_r, $d_m, $d_n, $k_p) = @_;

    my @eg_set = split(/;\s*/, $eg_str);
    my $any_prot = 0;
    if ($d_r or $k_p) {
        foreach my $eg (@eg_set) {
            my $type = $g2type{$eg} || 'unknown';
            return 1 if ($d_r and $type eq 'rRNA');
            $any_prot = 1 if ($type eq 'protein-coding');
        }
    }
    if ($d_m or $d_n) {
        my $any_mito = 0;
        my $any_nuc  = 0;
        foreach my $eg (@eg_set) {
            my $loc = $g2loc{$eg} || $g2loc{"GeneID:$eg"} || 'unknown';
            if ($loc =~ m/^chrM/ or $loc =~ m/^MT/) {
                $any_mito = 1;
                return 1 if ($d_m);
            }
            else {
                $any_nuc = 1;
                return 1 if ($d_n);
            }
        }
    }
    if (!$any_prot and $k_p) {
        return 1;
    }

    return 0;
}

sub classify_eg_set {
    my ($eg_str) = @_;

    my %locs;
    my %types;

    foreach my $eg (split(/;\s*/, $eg_str)) {
        my $type = $g2type{$eg};
        my $rgn_type = $eg2rgn_class{$eg};
        if ($type and $rgn_type) {
            $types{$type} = 1;
            $types{$rgn_type} = 1;
        } elsif ($rgn_type) {
            $types{$rgn_type} = 1;
        } elsif ($type) {
            $types{$type} = 1;
        }
        my $loc = $g2loc{$eg} || $g2loc{"GeneID:$eg"} || 'unknown';
        #warn "$eg is from $loc\n";
        my $chr;
        if ($loc =~ m/^chr([MXY])/) { 
            $chr = "chr$1";
        }
        elsif ($loc =~ m/^chr[0-9]+/ or $loc =~ m/^[0-9]+/) {
            $chr = 'autosomal';
        }
        elsif ($loc =~ m/^([XY])/) {
            $chr = 'chr' . $1;
        }
        elsif ($loc =~ m/^MT/) {
            $chr = 'chrM';
        }
        else {
            $chr = 'other_contig';
        }
        $locs{$chr} = 1;
        #warn "Setting loc to $chr\n";
    }
    my $loc;
    if (scalar keys %locs > 1) {
        if ($locs{'chrX'} and $locs{'chrY'}  and scalar keys %locs == 2) {
            $loc = 'chrXY-PAR';
        }
        else {
            $loc = join(';', sort keys %locs);
        }
    }
    else {
        $loc = (keys %locs)[0];
    }

    my $type;
    if (!%types) {
        $type = 'unknown';
    } else {
        $type = join(';', sort keys %types);
    }

    return ($loc, $type);
}

#For rollup, we want to do some extra things:
#Examine the set of all exons and junctions from a gene together. Some may be
#associated with multiple genes.
#   1) Remove those which are not associated with the current gene. Rename any
#   affected complex exons/junctions according to our naming scheme. We may already have
#   a complex exon/junction with this name which was not genically ambiguous, if so,
#   assign the counts appropriately.
#   2) While there is any chance of recoding an ambiguous junction:
#      Take first junction starting exon. Find all exon names that contain
#      this exon. Pick the smallest one that contains the largest number of
#      starting exons in our set of ambiguous junctions. Remove these
#      junctions from the set and recode them as starting with this complex
#      exon. Repeat for the ending exon.
#
#      If there are multiple junctions still remaining after this procedure
#      they are due to reads which spanned more than one exon, apply the
#      counts to all of them.
#   3) Subtract junction counts from the exons on both ends of every junction.
#   this is to remove the triplicate counting we get otherwise when we combine
#   exon and junction counts.
sub flush_rollup_gene {
    my ($ofh_e, $ofh_j, $gene_id, $ex_cnts_href, $jnc_cnts_href,
        $kept_id_cnt_ref, $gene_exons_href)
      = @_;

      #my $DEBUG = 1;#($gene_id eq '1785');

    warn "Processing gene $gene_id\n" if ($DEBUG);

    my %single_gene_exons;

    #Go through our exons. Simplify names and disambiguate with respect to
    #gene and put them in  %single_gene_exons.
    foreach my $ex_id (sort keys %$ex_cnts_href) {
        my $r = $ex_cnts_href->{$ex_id};
        my $new_exon_name = disambiguate_multi_gene_exon($ex_id, $gene_id, $gene_exons_href);
        warn "Initial exon is $ex_id. For gene $gene_id new name is $new_exon_name\n" if ($DEBUG);

        #disambiguate can also simplify exon names.
        next if (!$new_exon_name);    #nothing refers to this gene
        foreach my $smpl_num (0 .. $#$r) {
            $single_gene_exons{$new_exon_name}[$smpl_num] +=
              ($r->[$smpl_num] || 0);
        }
    }

    #When we're trying to figure out which exon counts we need to subtract a
    #set of junction counts from, we need to know which complex exons contain
    #which simple exons. Create a hash that gives us this information.
    my %simple2full_ex;
    foreach my $exon_name (sort keys %single_gene_exons) {
        my @all_simple = get_simple_exons($exon_name);
        foreach my $simple (@all_simple) {
            $simple2full_ex{$simple}{$exon_name} = 1;
        }
    }

    #Repeat this process for the junctions. For the junctions we have multiple
    #sources of ambiguity. We have exons on both ends that may be complex and
    #contain pieces from more than one gene, and we have multiple comma
    #delimited junctions, some of which may be from different genes. We go
    #through each individual junction in a set and disambiguate exons on both
    #ends, discarding junctions with no content from the current gene.

    ###Gene spanning Junctions:
    #   We do see a few junctions that span genes. Unfortunately, in general,
    #   these are recorded by the current (Jun-2014) counting as only under
    #   one of the genes. Ideally they should be reported under both. Since
    #   they are not, however, we need to 'disambiguate' single gene junctions
    #   and throw them away if either end is empty to prevent these junctions
    #   from causing us trouble because one end references an exon which is
    #   not in our gene.
    my %single_gene_junctions;
    foreach my $jnc_id (sort keys %$jnc_cnts_href) {
        my $r                 = $jnc_cnts_href->{$jnc_id};
        my @new_junc_set;

     #        warn "Initial junction set is $jnc_id\n" if ($DEBUG);
        foreach my $indiv_junction_name (split(/,/, $jnc_id)) {
            my ($first_exon, $second_exon);
            if ($indiv_junction_name =~ m/^(.*)-\^-(.*)$/) {
                $first_exon  = $1;
                $second_exon = $2;
            }
            else {
                die "Individual junction name $indiv_junction_name from "
                  . "$jnc_id from gene $gene_id is malformed."
                  . "Stopped";
            }
            my $new_name1 =
              disambiguate_multi_gene_exon($first_exon, $gene_id,
                $gene_exons_href);
            my $new_name2 =
              disambiguate_multi_gene_exon($second_exon, $gene_id,
                $gene_exons_href);

            #disambiguate can also simplify a name
            if ($new_name1 and $new_name2) {

#                warn "replacing $indiv_junction_name with $new_name1-^-$new_name2\n" if ($DEBUG);
                push @new_junc_set, "$new_name1-^-$new_name2";
            }
            else {
#                warn "$indiv_junction_name has disappeared for gene $gene_id\n" if ($DEBUG);
            }
        }
        my $new_junction_name = join(',', @new_junc_set);

        #We may already have a junction by this name so add counts rather than
        #replacing.
        foreach my $smpl_num (0 .. $#$r) {
            $single_gene_junctions{$new_junction_name}[$smpl_num] +=
              ($r->[$smpl_num] || 0);
        }
    }

    #We can have multiple ',' delimited junctions for several reasons:
    #1)   A-^-B,A'-^-B   --when A and A' overlap and have the same end point
    #2)   A-^-B,A'-^-B'  --when A and A' (and B and B') are from the same
    #                      splice on a different contig (but the same gene)
    #3)   A-^-B,B-^-C    --when we have a read with two consecutive splices.
    #For situation #1 we want to subtract the junction counts from two exons:
    #  [A;A'] and B
    #For situation #2 we want to subtract the junction counts from two exons:
    #  [A;A'] and [B;B']
    #For situation #4 we want to subtract the junction counts from three
    #exons:
    #  A, B, and C   (only once from B)
    #The three situations can be mixed.
    #Take all the starting exons that never occur as an ending exon together
    #and produce a single simplified
    #name. Same for the ending exons. Subtract any uniquely named exon once.

    my $num_samples = scalar @smpl_idx2sample;

    #Now we have new names for both exons and junctions that contain only
    #information for the current gene. Now we need to identify which exons
    #contain the counts for each junction so we can subtract the junction
    #counts from the exon counts.
    if ($opt_j) {
        foreach my $junction_name (sort keys %single_gene_junctions) {

        #Note that we may encounter the same exon more than once as the end of
        #one junction and the beginning of the next. We only want to subtract
        #the junction count from the exon count once.
            my %seen_exon;

         #First try the common case where we have a single simple
         #exon on both sides of a single junction. This accounts for 80-90% of
         #all junction reads for 50bp reads. It accounts for 60-70% of all
         #junction reads for 100bp reads.
            if ($junction_name !~ m/[,;]/) {
                my ($ex1, $ex2) = split(/-\^-/, $junction_name);
                foreach my $ex ($ex1, $ex2) {
                    next if ($seen_exon{$ex});
                    $seen_exon{$ex} = 1;
                    if (!defined $single_gene_exons{$ex}) {
                        warn "Unable to find exon $ex (derived from "
                          . "junction $junction_name). Gene is $gene_id.\n"
                          . "Available exons are ",
                          join(', ', sort keys %single_gene_exons), "\n";
                    }
                    next;
                    foreach my $smpl_num (0 .. $num_samples - 1) {
                        my $junc_cnt =
                          $single_gene_junctions{$junction_name}[$smpl_num]
                          || 0;
                        my $exon_cnt =
                          $single_gene_exons{$ex}[$smpl_num] || 0;
                        if ($exon_cnt >= $junc_cnt) {
                            $exon_cnt -= $junc_cnt;
                            $single_gene_exons{$ex}[$smpl_num] = $exon_cnt;
                        }
                        else {
                            $exon_cnt -= $junc_cnt;
                            if ($exon_cnt < -10) {
                                warn
"$exon_cnt count difference between exon $ex "
                                  . "and junction $junction_name. This can be legitimate "
                                  . "because junction and exon counting are done slightly "
                                  . "differently\n";
                            }
                            $single_gene_exons{$ex}[$smpl_num] = 0;
                        }

                    }
                }
            }
            else {
              #We've got a complex exon
              #For 50bp reads about 10% have multiple ',' delimited junctions
              #and about 5% have one or more complex exons (containing ';').
              #For 100bp reads about 36% have multiple ',' delimited junctions
              #and about 20% have one or more complex exons.

        #We take all the exons on the 'from' side and all on the 'to_side' and
        #make a pool of all the simple exons they reference. Then we find the
        #exon name that contains the largest number of these and substitute
        #this as the junction name

              #Note we need to make sure we pick a 'to' set that is compatible
              #with the 'from' set, so we pick 'from' first and then 'to'.
                my %simple_from;
                #my $DEBUG = 1;
                if ($DEBUG) {
                    warn
"Beginning processing of complex junction $junction_name\n";
                }
                my %from2to;
                foreach my $single_junction (split(/,/, $junction_name)) {
                    my ($ex1, $ex2) = split(/-\^-/, $single_junction);
                    foreach my $simple_ex (get_simple_exons($ex1)) {
                        $simple_from{$simple_ex} = $ex1;
                    }
                    $from2to{$ex1} = $ex2;
                }

                my @new_junctions;
                while (%simple_from) {

                  #what complex exon name accounts for the maximum simple exon
                  #content?
                    my %ex2from_cnt;
                    foreach my $ex (keys %simple_from) {
                        foreach my $full_exon (keys %{ $simple2full_ex{$ex} })
                        {
                            $ex2from_cnt{$full_exon}++;
                        }
                    }
                    my $best_from_full_exon = (
                        sort { $ex2from_cnt{$b} <=> $ex2from_cnt{$a} }
                          keys %ex2from_cnt
                    )[0];
                    warn "Best from is $best_from_full_exon\n" if ($DEBUG);

                 #Find the original 'from' exons that led us to this full_exon
                    my %original_from;

                    #And the 'to' exons from these
                    my %original_to;
                    my %simple_to;
                    foreach my $ex (sort keys %simple_from) {
                        foreach my $full_exon (sort keys %{ $simple2full_ex{$ex} })
                        {
                            if ($full_exon eq $best_from_full_exon) {
                                my $original = $simple_from{$ex};
                                $original_from{$original} = 1;
                                my $to = $from2to{$original};
                                $original_to{$to} = 1;
                                foreach my $simple_ex (get_simple_exons($to))
                                {
                                    $simple_to{$simple_ex} = $ex;
                                }
                                delete $simple_from{$ex};
                                last;
                            }
                        }
                    }

                    while (%simple_to) {

                 #Now we need to find the best full_exon name for the 'to' set
                        my %ex2to_cnt;
                        foreach my $ex (sort keys %simple_to) {
                            foreach
                              my $full_exon (sort keys %{ $simple2full_ex{$ex} })
                            {
                                $ex2to_cnt{$full_exon}++;
                            }
                        }
                        my $best_to_full_exon = (
                            sort { $ex2to_cnt{$b} <=> $ex2to_cnt{$a} }
                              keys %ex2to_cnt
                        )[0];
                        warn "Best to is $best_to_full_exon\n" if ($DEBUG);
                        foreach my $ex (sort keys %simple_to) {
                            foreach
                              my $full_exon (sort keys %{ $simple2full_ex{$ex} })
                            {
                                if ($full_exon eq $best_to_full_exon) {
                                    delete $simple_to{$ex};
                                    last;
                                }
                            }
                        }
                        if ($DEBUG) {
                            warn
"Creating new junction $best_from_full_exon-^-$best_to_full_exon\n";
                            warn "Remaining 'from' exons: ",
                              (scalar keys %simple_from), "\n",
                              "Remaining 'to' exons: ",
                              (scalar keys %simple_to), "\n";
                        }
                        push @new_junctions,
                          "$best_from_full_exon-^-$best_to_full_exon";
                    }
                }

                ####TO DO
                #   Transfer junction counts to new junction names

                foreach my $junction_name (@new_junctions) {
                    my ($ex1, $ex2) = split(/-\^-/, $junction_name);

                    foreach my $ex ($ex1, $ex2) {
                        next if ($seen_exon{$ex});
                        $seen_exon{$ex} = 1;
                        if (!defined $single_gene_exons{$ex}) {
                            warn "Unable to find exon $ex (derived from "
                              . "junction $junction_name). Gene is $gene_id.\n"
                              . "Available exons are ",
                              join(', ', sort keys %single_gene_exons), "\n";
                        }
                        next;
                        foreach my $smpl_num (0 .. $num_samples - 1) {
                            my $junc_cnt =
                              $single_gene_junctions{$junction_name}
                              [$smpl_num]
                              || 0;
                            my $exon_cnt =
                              $single_gene_exons{$ex}[$smpl_num] || 0;
                            if ($exon_cnt >= $junc_cnt) {
                                $exon_cnt -= $junc_cnt;
                                $single_gene_exons{$ex}[$smpl_num] =
                                  $exon_cnt;
                            }
                            else {
                                $exon_cnt -= $junc_cnt;
                                if ($exon_cnt < -10) {
                                    warn
"$exon_cnt count difference between exon $ex "
                                      . "and junction $junction_name. This can be legitimate "
                                      . "because junction and exon counting are done slightly "
                                      . "differently\n";
                                }
                                $single_gene_exons{$ex}[$smpl_num] = 0;
                            }

                        }
                    }
                }
            }
        }
    }

    #Print out all the counts for this gene.
    my $uid_prefix = 'E';
    while (my ($ex, $r) = each %single_gene_exons) {
        my @all_cnts = map { $_ || 0 } @$r;
        push @all_cnts, (0) x ($num_samples - $#all_cnts - 1);
        if (!$opt_m or max(@all_cnts) >= $opt_m) {
            my $uid = "$uid_prefix:$$kept_id_cnt_ref";
            $$kept_id_cnt_ref++;
            my @out;
            my $nm_res = $g2names{$gene_id} || "\t";
            my ($nm, $al) = split(/\t/, $nm_res);
            $nm ||= "LOC$gene_id";
            @out = ($uid, $gene_id, $nm, $ex);
            push @out, @all_cnts;
            print {$ofh_e} join("\t", @out), "\n";
        }
    }

    $uid_prefix = 'J';
    while (my ($jnc, $r) = each %single_gene_junctions) {
        my @all_cnts = map { $_ || 0 } @$r;
        push @all_cnts, (0) x ($num_samples - $#all_cnts - 1);
        if (!$opt_m or max(@all_cnts) > $opt_m) {
            my $uid = "$uid_prefix:$$kept_id_cnt_ref";
            $$kept_id_cnt_ref++;
            my @out;
            my $nm_res = $g2names{$gene_id} || "\t";
            my ($nm, $al) = split(/\t/, $nm_res);
            $nm ||= "LOC$gene_id";
            @out = ($uid, $gene_id, $nm, $jnc);
            push @out, @all_cnts;
            if ($jnc) {
                #We can have an empty junction name if it spans genes. Need to
                #handle this better in the initial counts. Can't rescue it
                #here.
                print {$ofh_j} join("\t", @out), "\n";
            }
        }
    }
}

#Need to do this separately for ends of junctions!
#disambiguate also can simplify exon names with duplicated content
#Sometimes we get a complex overlapping exon with two identical exons. This is
#a bug in counting but we fix it here as well.
sub disambiguate_multi_gene_exon {
    my ($exon_name, $desired_gene, $gene_exons_href) = @_;

    #$DEBUG = 1;
    #$DEBUG = ($desired_gene == 100616211);
    if ($DEBUG) {
        warn "Input to disambiguate: $exon_name($desired_gene)\n";
    }
    my @all_simple = get_simple_exons($exon_name);
    my %keep_exons;
    foreach my $exon (@all_simple) {
        if ($exon =~ m/([^:\]\[\^\-]+):(\d+)-(\d+)/) {

            #We've got a simple exon
            my ($chr, $start, $stop) = ($1, $2, $3);
            my $is_this_gene = is_gene_exon($chr, $start, $stop,
                $desired_gene, $gene_exons_href);
            if ($is_this_gene) {
                $keep_exons{$exon} = 1;
            }
        }
        else {
            die "Should have simple exon but have $exon instead. "
               . "Original input was $exon_name Stopped";
        }
    }

    my @loc_set       = sort keys %keep_exons;
    my $new_exon_name = '';
    if (@loc_set) {
        $new_exon_name = make_complex_exon_name(\@loc_set);
    }
    if ($DEBUG) {
        warn "Results disambiguate: $new_exon_name\n";
    }
    $DEBUG = 0;
    return $new_exon_name;
}

#Return TRUE if the indicated location matches an exon for this gene
sub is_gene_exon {
    my ($chr, $start, $stop, $desired_gene, $gene_exons_href) = @_;

    #Go through all the gene locations ane return true if we match one of the
    #known exons.
    my $ex_key = "$chr:$start-$stop";
    return ($gene_exons_href->{$desired_gene}{$ex_key} || 0);
}

#Given a set of exon names make a somewhat friendlier name for all of them
#than simply concatenating the names (if possible)
sub make_complex_exon_name {
    my ($ex_lst_lref) = @_;

    warn "Here\n" if ($DEBUG);
    #If all exons are on the same chromosome and all overlap then make our
    #friendlier name. Otherwise we just concatenate in sorted order.
    my @ex_recs;
    foreach my $ex_something (@$ex_lst_lref) {
        warn "ex_som=$ex_something\n" if ($DEBUG);
        if ($ex_something =~ m/^([^:]+):(\d+)-(\d+)/) {
            my $ex = {
                chr   => $1,
                left  => $2,
                right => $3,
                name  => $ex_something,
            };
            push @ex_recs, $ex;
        }
        elsif ($ex_something =~ m/^([^:]+):\d+\[([^\]]+)\]$/) {

            #complex exon, break into its component parts
            my ($chr, $range_str) = ($1, $2);
            foreach my $range (split(/;/, $range_str)) {
                my ($start, $stop) = split(/-/, $range);
                my $ex = {
                    chr   => $chr,
                    left  => $start,
                    right => $stop,
                    name  => "$chr:$range",
                };
                push @ex_recs, $ex;
            }
        }
        else {
            confess "Unable to parse simple exon name $ex_something. Stopped";
        }
    }
    my @names;
    my @matches = @ex_recs;
    while (@matches) {
        my $seed      = shift @matches;
        my $min_left  = $seed->{left};
        my $max_right = $seed->{right};
        my $chr       = $seed->{chr};
        my @new_set   = ($seed);
        my $changed   = 1;
        while ($changed) {
            $changed = 0;
            my @new_matches;
            foreach my $cand (@matches) {
                if (   $cand->{left} > $max_right
                    or $cand->{right} < $min_left
                    or $cand->{chr} ne $chr)
                {
                    push @new_matches, $cand;
                    next;
                }
                $min_left = min($min_left, $cand->{left});
                $max_right = max($max_right, $cand->{right});
                push @new_set, $cand;
                $changed = 1;
            }
            @matches = @new_matches;
        }

        if ($#new_set == 0) {
            my $start = $new_set[0]{rgn_start} // $new_set[0]{left} // '';
            my $stop = $new_set[0]{rgn_stop} // $new_set[0]{right} // '';
            my $chr       = $new_set[0]{chr};
            push @names, "$chr:$start-$stop";
        }
        else {
            my @sorted = sort { ($a->{rgn_start} // $a->{left})
                                          <=> 
                                ($b->{rgn_start} // $b->{left})
            } @new_set;
            my $lowest = $sorted[0]->{rgn_start} // $sorted[0]{left};
            my @all_coords;
            foreach my $m (@sorted) {
                push @all_coords, ($m->{rgn_start} // $m->{left} // '')
                                 . '-' 
                                 . ($m->{rgn_stop} // $m->{right} // '');
            }
            my $coord_str = join(';', @all_coords);
            push @names, "$chr:$lowest\[$coord_str]";
        }
    }
    my $name = join(';', sort @names);

    return $name;
}

#Read all gene exons into a hash so we can quickly check if an exon belongs
#with a gene or not.
sub get_all_gene_info {
    my ($gff_fn, $info_href) = @_;

    open my $fh, "zcat $gff_fn|"
      or die "Unable to open file $gff_fn with zcat ($!). Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        next if ($line =~ m/^#/);
        my (
            $chr,   $src,    $type,  $f_start, $f_end,
            $score, $strand, $phase, $attr
        ) = split(/\t/, $line);
        next if ($type ne 'exon');

        if ($attr =~ m/GeneID:([^,;]+)/) {
            my $f_eg = $1;
            $info_href->{$f_eg}{"$chr:$f_start-$f_end"} = 1;
        }
        else {
            warn "No gene id in gene record $line. Stopped";
        }
    }
}

#Given a complex exon name, return all the contained simple exon names
sub get_simple_exons {
    my ($exon_name) = @_;

    my %simple;
    if ($exon_name =~ m/^([^:]+):\d+\[([^\]]*)\]$/) {
        #all overlapping
        my ($chr, $range_str) = ($1, $2);
        foreach my $range (split(/;/, $range_str)) {
            $simple{"$chr:$range"} = 1;
        }
    }
    elsif ($exon_name !~ m/;/) {

        #single exon
        $simple{$exon_name} = 1;
    }
    elsif ($exon_name !~ m/\[/) {

        #no overlapping
        foreach my $sub (split(/;/, $exon_name)) {
            $simple{$sub} = 1;
        }
    }
    else {
        #combination
        my $exp            = $exon_name;
        my @overlap_pieces = ($exp =~ m/(\[[^\]]+\])/g);
        foreach my $piece (@overlap_pieces) {
            (my $new_piece = $piece) =~ s/;/\|/g;
            $exp =~ s/\Q$piece/$new_piece/g;
        }
        foreach my $loc (split(/;/, $exp)) {
            $loc =~ s/\|/;/g;
            if ($loc =~ m/^([^:]):\d+\[([^\]]*)\]$/) {
                my ($chr, $range_str) = ($1, $2);
                foreach my $range (split(/[|]/, $range_str)) {
                    $simple{"$chr:$range"} = 1;
                }
            }
            else {
                $simple{$loc} = 1;
            }
        }
    }

    return sort keys %simple;
}

sub print_usage {
    my $name = shift;

    my $mem = (getrusage())[2];

    warn "$name MemUsage $mem\n";
}

sub process_one_id {
    my ($report_type, $id, $line_type, $gene_ids, $cnts_aref) = @_;

    @$cnts_aref = map {$_||0} @$cnts_aref;
    #We know we've got all data for one ID. Do we want to ignore it because it's
    #under our counts threshold?
    my $max_cnt = max(@$cnts_aref);
    return if (defined $opt_m and $max_cnt <= $opt_m);
    print_one_line ($report_type, $id, $gene_ids, $cnts_aref);
}

