#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  run_3p_bias_testing.pl
#
#        USAGE:  ./run_3p_bias_testing.pl
#
#  DESCRIPTION: Check for potential 3p bias in RNASeq data set
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  12/19/2012 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
#    0.34 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.33 John Calley 9/14/23
#      --Now checking for success of a move that was missing this
#    0.32 John Calley 6/4/23
#      --Fixed a warn usage
#    0.31 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.30 John Calley 11/17/20
#      --Changed an illegal 'return' in the density computation into what was
#      clearly intended (exit). This happens when the input depth for a sample
#      is too low to produce any slopes at all. Clearly the intention was to
#      be robust to that, but the above issue made that impossible.
#    0.29 John Calley 9/4/19
#      --Fixed a missed '.'
#    0.28 John Calley 9/4/19
#      --New version of DAGMan does not allow '.' in job names.
#      --Removed the 'test' jobs from the DAG since we haven't found the
#      results to be useful.
#    0.27 John Calley 8/19/18
#      --We were having failures with very shallow single cell data sets.
#      Attempted to ameliorate this.
#    0.26 John Calley 4/21/18
#      --We were assuming that assay2sample had a header line which is
#      sometimes but not always true. Fixed this.
#    0.25 John Calley 4/16/18
#      --We were using gene_gff when we should have been using std_gene_gff.
#      the get_gff task requires that transcript records be followed by all of
#      their exons before the next transcript. THis is not true of gene_gff.
#      The result of this was that multi-transcript genes were being screwed
#      up. Could this have been responsible for the 'hump' we almost always
#      see in 3p bias data?
#    0.24 John Calley 4/12/18
#      --We weren't getting the abs path to the -g gff file so we weren't
#      finding it when needed.
#    0.23 John Calley 1/5/18
#      --Fixed a problem that meant that we were only actually counting from
#      the first BAM (assay) and not from all BAMs (assays). We were
#      destroying the array of physical locations to check when we checked
#      them on the first BAM. Making a copy before destroying now.
#      --Fixed a problem that was producing a warning message (but not
#      actually hurting anything). @counts array wasn't being initialized to
#      0.
#    0.22 John Calley and Corey James 6/28/17
#      --Fixed an issue caused below. We still need to discard title lines, we
#      just need to be more careful about identifying them.
#    0.21 John Calley and Corey James 6/16/17
#      --We were discarding lines beginning with ^sample in reassort_counts
#      and reassort_slopes. This was killing things when we had sample ids
#      that started with this string. This appears to have been to remove a
#      header line that no long exists. Commented this out in two places.
#      --Also removed some dead code for a -t option for reassort_counts that
#      no longer exists.
#    0.20 John Calley 6/13/16
#      --Continued getting rid of log_dn which was causing problems under SGE.
#    0.19 John Calley 6/9/16
#      --Fixed some typos in the changes made below.
#    0.18 John Calley 6/8/16
#      --Several changes to better support SGE bridge:
#          Make sure every JOB has a DIR
#          Make sure every JOB defines a variable called job_name
#      --Remove no longer needed log files in submits
#      --Add reminder to run sub_edit if appropriate.
#    0.17 John Calley 6/6/16
#      --Added -x option to get_gff and retrieval of this from the config file
#      ([General]choose_chr_only) so as to enable using poorly characterized
#      genomes like marmot and squirrel.
#    0.16 John Calley 9/17/15
#      --Turned off the transcript based density computation since I no longer
#      think it is very useful.
#      --Added -a for sample level computation. and sample_sum task
#    0.15 John Calley 8/25/15
#      --Got rid of -R (for batch level analysis) since it was never
#      implemented and I no longer plan to implement it.
#      --Added -s to optionally suppress counts in first and final bins.
#      --Tons of changes to add slope and density computation for samples and
#      transcripts.
#    0.14 John Calley 8/17/15
#      --Switched the location of gene models in the config file. We're now
#      pulling them from the standard [Genes][gene_gff] rather than
#      non-standard location specific to this script.
#    0.13 John Calley 6/29/15
#      --Switched to using standard dagman variable JOB in submit files
#      instead of passing in by hand. Required for SGE bridge.
#    0.12 John Calley 4/9/15
#     --Switched raw samtools call to $sam_bin to avoid environment
#     dependencies.
#    0.11 John Calley 1/19/15
#     --Moved transport.pm to ../lib
#    0.10 John Calley 12/28/14
#     --Switched from local copy of general_copy routines to transport.pm
#    0.09 John Calley 8/19/13
#     --Changed GeneID:\d+ to GeneID[:=][^;]+ to make us accept a bit broader
#     range of gff sources.
#    0.08 John Calley 4/25/13
#     --Added fatal error in reserve copy to warn pepole not to use it.
#    0.07 John Calley 4/15/13
#      --It turns out that 'clean_if_empty' causes problems when this script
#      is executed as part of a larger dag (via SPLICE). The problem is that
#      even though this DAG has finished correctly, dagman checks to see that
#      all of its log dirs are not on NFS if we need to re-execute ANY part of
#      the rest of the super-dag. Since we've finished this dag and done our
#      cleanup, these tests fail. I'd call this a dagman bug, but to
#      accomodate it, we add -K -1 to mean don't do any cleanup at all. This
#      will be the responsibility of the super-dag.
#    0.06 John Calley 4/5/13
#      --Added support for clean_if_empty mechanism to delete empty stdout/err
#      files upon completion.
#    0.05 John Calley 3/18/13
#      --Added -q to support inclusion of this in RNASeq pipeline automation.
#      --Added ability to select gff file (-g arg) in the config file, also to
#        support automation.
#    0.04 John Calley 3/4/13
#      --Only pick transcripts from 'primary' chromosomes (named 'chr#' or
#      pure '#' or chrX) NOTE: excluding chrY as well as various NW and NT
#      contigs. Otherwise we get multiple instances of the same transcript
#      with different lengths.
#    0.03 John Calley 2/6/13
#      --Trying to get this actually implemented. Also added some features:
#         -Only pick transcripts of type 'mRNA'.
#         -Sample from middle of interval, not beginning
#         -Changed expression bin cryptic numeric value to simple 0..n-1
#          Also, attempted to fix problem that we were getting one fewer bin
#          than requested.
#         -Changed mpileup max depth parameter from 1M to 50K. Otherwise
#         things are extremely slow for very deep positions. I think the only
#         way to get around this is to implement using samtools view instead
#         of mpileup. This is, of course, more difficult since it requires
#         interpretting the CIGAR string.
#    0.02 John Calley 1/10/13
#      --Fixed a typo
#    0.01 John Calley 12/19/12
#      --Hacked out of run_contam_testing.pl (v 0.07).
use strict;
use warnings FATAL => 'all';
use File::Copy;
use File::Temp qw(tempfile tempdir);
use File::Path qw(mkpath rmtree);
use File::Spec;
use Getopt::Std;
use Cwd qw(abs_path cwd);
use List::Util qw(min max sum);
use Config::Std;
use Tie::IxHash;
use CDB_File;
use FindBin;
use lib "$FindBin::Bin/../lib";
use transport qw(general_copy);

my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my $num_s3_tries = 3;

our (
    $opt_o, $opt_T, $opt_l, $opt_p, $opt_K, $opt_r, $opt_e, $opt_n,
    $opt_d, $opt_u, $opt_m, $opt_C, $opt_P, $opt_c, $opt_b, $opt_f,
    $opt_N, $opt_w, $opt_i, $opt_t, $opt_x, $opt_s, $opt_g, $opt_q, 
    $opt_I, $opt_a,
);

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o dn -c cfg -C cfg -N dn [-a fn] [-w dn] [-l dn] -b fn -g gff [-I fn] [-s] [-P #] [-K #]
     -o dn    Directory which will contain the final reports.
              Reports are:
                   Raw read counts across transcript bins.
                        If done at the assay level (no-a) will be named assay_3p_bias_data.txt
                        If done at the sample level will be named sample_3p_bias_data.txt
                   Sample/assay based slope density
                        If done at the assay level will be named assay_slope_density.txt
                        At sample level will be named sample_slope_density.txt
                   Transcript uniformity report
                        At assay level will be named assay_transcript_report.txt
                        At sample level will be named sample_transcript_report.txt
                   Final 3p bias report (slope at max density)
                        At assay level will be named assay_3p_bias_report.txt
                        At sample level will be named sample_3p_bias_report.txt
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc.
     -C cfg   Required 3p_setup config file.
              3p_cfg contains settings that specify how to do the 3p bias
              testing.
     -b fn    File mapping sample names to bam files. Required (unless -I)
     -g gff   GFF file describing the transcripts to be evaluated. Required
              (unless -I) May be specified in the config file. Command line
              argument takes precedence over the config file.
    [-a fn]   assay2info file. If provided, all analysis will be done at the
              sample level.    
    [-n #]    Number of equally spaced positions to count in each transcript.
              Defaults to [General]num_positions in -C config.
    [-s]      Suppress the counts in the first and final bins. Empirically we
              find that these seem to have suppressed counts, likely do to some sort of
              edge effects. Not sure if this is a good idea or not.
              Not that currently if the config file has suppress_ends set to 1
              you can't turn it off from the command line (because there's no
              way to specify don't suppress from here).
              Defaults to [General]suppress_ends in -C config file.
     [-I fn]  Combined counts file already exists. Use this directly for 
              subsequent steps (slopes, density, etc).
              If this file name starts with 'sample_' it will be assumed to
              have sample level data and all results will be sample level.
              Otherwise, data will be assumed to be assay level and report
              level will depend on the presence of -a.
     -N dn    Path to location where dagman/condor files will be placed. End
              path is a name that will be used to identify the dag jobs. This
              will also be a directory at the indicated location which
              contains all the submit scripts and accessory files. Temporary
              files created as the job runs will also live here.
              Currently this must be file system addressable. It cannot be S3
              based.
     [-q]     Suppress printing the condor_submit_dag message.
     [-w dn]  Working directory where temporary results will be placed. If
              not specified the directory referenced by -N will be used.
              In the cloud this should be an S3 bucket. Locally this will
              usually just be the same as the -N directory (where the dag is
              stored).
     [-l dn]  If specified, this will be the directory where the condor logs
              are stored. It is required by condor that this be local to
              the submit host (no NFS or S3). It defaults to [Global]log_dn in
              the config file.

     [-P #]   Priority for the job, bigger is better.
     [-K #]   Set -K 1 for basic cleanup. Delete all intermediate result files 
              when the job completes.
	      Set -K2 for complete cleanup, delete all intermediate results (as above)
	      but also delete all the stderr stdout and sub-task logs files. Note that
	      we cannot delete the overall dagman log file since (I presume) this would 
	      confuse dagman. We (almost) always delete empty stderr and stdout files.
          Set -K -1 for do no cleanup at all (including no cleanup of empty
          files and directories. This is necessary when executed as a spliced
          in DAG.

END_USAGE

my $get_gff_usage = <<"END_USAGE";
$0 -T get_gff  -c cfg -C cfg -o pref [-x] -n # -m # gff_fn
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc.
     -C cfg   Required 3p_setup config file.
     -o nm    Prefix for the split GFF files (will have numeric
              extensions).
     -n #     Transcript sampling rate. To sample 1/10th of the transcripts
              defined in the input GFF file, use 10. For one in 20, use 20, etc.
     -m #     Number of sets to split the transcript GFF into. This times the
              number of samples will be the number of jobs executing in parallel.
     [-x]     By default we only pick transcripts on primary chromosomes (names starting with 'chr')
              We can't do this for poorly finished genomes with lots of contigs and no chr's.

     Go through the indicated GFF file pulling out mRNA transcript 
     records and their associated exon records. The transcript records
     must precede the exon records and all must be in start position order.
     Transcript records must be identitified by GeneID and transcript_id.

     Sample the set of all transcripts as specified by -n. Split into -m equal
     sized subset GFF files.

     Both in and out may be S3 addressed or may be local file system
     addresses. 
END_USAGE

my $def_xscript_len_bins = '100,200,500,1000,2000,5000,1000000';

my $count_usage = <<"END_USAGE";
$0 -T count -o fn -c cfg -C cfg -n # -N nm [-b lst] [-s] gff_fn bam_fn[s]
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.
   -n #     Number of positions to evaluate across every transcript. I.E., 10
            will evaluate coverage at 10 equally spaced positions across the
            transcript.
   -N nm    Sample name to be included in output file.
  [-b lst]  List of max transcript lengths describing 'bins' to report on.
            Default is $def_xscript_len_bins.

   Evaluate read coverage across every transcript in gff_fn in the indicated
   bam file and report on the results. If multiple bam files are provided, the
   counts will be summed from all of them.

   Output and GFF files may be S3 addressed.
   It probably does not make sense to S3 address the Bam file since we just
   want a small part of it accessible through the index. Copying the whole
   thing around is likely a bad idea. Currently it is illegal to make it S3
   addressed.
END_USAGE

my $sort_counts_usage = <<"END_USAGE";
$0 -T sort_counts -o fn -c cfg -C cfg fn
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Sort the incoming count file by transcript ID and put the result in the output
file.
END_USAGE
my $reassort_counts_usage = <<"END_USAGE";
$0 -T reassort_counts -o dn -n # -c cfg -C cfg  dn
   -o dn    Directory which will hold the results.
   -n #     Number of files to split the slopes into.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Read all the sort_count.# files in the input directory. Sort them based on
transcript id, and then split them into the indicated number of result files
so that the data for a transcript is never split between two files. Results
are placed in output directory as files named transcript_counts.#.
END_USAGE

my $slopes_usage = <<"END_USAGE";
$0 -T slopes -o fn -c cfg -C cfg [-s] [-m #] fn
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.
   [-s]     Suppress the counts in the first and final bins. Empirically we
            find that these seem to have suppressed counts, likely do to 
            some sort of edge effects. Not sure if this is a good idea or not.
  [-m #]    Min max counts. Don't evaluate slope for a transcript with a
            max count less than this. Defaults to -C [General]min_counts.

Do a linear regression on the log of the counts for all transcripts and
samples in the input file and report the slope, stderr, and p-value.
END_USAGE

#my $test_xscript_usage = <<"END_USAGE";
#$0 -T test_xscript -o fn -c cfg -C cfg [-s] fn
#   -c cfg   Required HPC environment config file. Customized for Amazon
#            cloud or brainiac, etc.
#   -C cfg   Required 3p_setup config file.
#   [-s]     Suppress the counts in the first and final bins. Empirically we
#            find that these seem to have suppressed counts, likely do to 
#            some sort of edge effects. Not sure if this is a good idea or not.
#  [-m #]    Min max counts. Don't evaluate slope for a transcript with a
#            max count less than this. Defaults to -C [General]min_counts.
#
#Test each transcript in the indicated counts file for how uniform the
#distribution of counts is. Currently we are doing this with a very naive Chi2
#test on the sums of counts at each position over all samples.
#END_USAGE

my $reassort_slopes_usage = <<"END_USAGE";
$0 -T reassort_slopes -o dn [-t] -c cfg -C cfg  -n # dn
   -o dn    Directory which will hold the results.
  [-t]      Do the reassortment based on transcripts (all data for a
            transcript goes together. The default is to sort all data for a sample
            together.
   -n #     Number of files to split the slopes into.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Read all the slope.# files in the input directory. Sort them based on sample
id or transcript id (if -t is specified), and then split them into the
indicated number of result files so that the data for a sample (no -t) or a
transcript (with -t) is never split between two files. Results are placed in
output directory as files named slope.#.
END_USAGE

my $combine_usage = <<"END_USAGE";
$0  -T combine -o fn -c cfg -C cfg -n # -m # in_fn
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_bias config file.
   -n #     Number of expression bins to create. I.E., create 10 bins of
            expression values such that each bin holds approximately the 
            same number of sample/transcript pairs.
   -m #     Minimum count to record. 
            We define the 'expression level' of a transcript as the maximum
            number of reads covering it at any of the assayed positions.
            Transcripts less than this number will be ignored. Default value
            is 10.

in_fn is a file containing pathnames of all counts files.

We will infer the assay name from the directory containing each file
Ex. 'results/(*)/*.txt'
Assay name is the '(*)'. 
END_USAGE

my $density_usage = <<"END_USAGE";
$0 -T density -o fn [-t] -c cfg -C cfg  fn
   -o fn    Output file
  [-t]      Compute transcript based density instead of sample based.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Compute the slope density for each transcript or sample in the input file.
END_USAGE

my $sample_sum_usage = <<"END_USAGE";
$0  -T sample_sum -o fn -c cfg -C cfg -a fn in_fn
   -o dn    Output file for sample level transcript counts.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_bias config file.
   

in_fn is an assay level combined_counts file (result of combine task). Assay
to sample level mapping information in -a argument will be used to consolidate
this into sample level counts.
END_USAGE

my $split_count_usage = <<"END_USAGE";
$0  -T split_count -o fn -c cfg -C cfg -n # in_fn
   -o dn    Directory to store the results in. The files will be called.
            split.1, split.2, ...split.n
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_bias config file.
   -n #     Number of split files to create.

in_fn is a combined_counts file (result of combine task). File will be split
into -n pieces such that all the data for a particular transcript and sample
is always in a single file.
END_USAGE

my $final_density_usage = <<"END_USAGE";
$0 -T final_density -o fn -c cfg -C cfg  dn
   -o fn    Output file
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Combine a set of density files in the indicated directory into a single result
file.
END_USAGE

#my $final_test_usage = <<"END_USAGE";
#$0 -T final_test -o fn -c cfg -C cfg  dn
#   -o fn    Output file
#   -c cfg   Required HPC environment config file. Customized for Amazon
#            cloud or brainiac, etc.
#   -C cfg   Required 3p_setup config file.
#
#Combine a set of transcript test files in the indicated directory into a single result
#file.
#END_USAGE

my $sample_report_usage = <<"END_USAGE";
$0 -T sample_report -o fn -c cfg -C cfg  fn
   -o fn    Output file
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required 3p_setup config file.

Read the sample density file and report the slope with the maximum density for
every sample.
END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman task to accomplish the entire workflow.
    get_gff          --Get a set of transcript descriptions from a gff file
                       and divide it into pieces for parallel evaluation.
    count            --Count reads at selected positions in a BAM file for a
                       set of transcripts.
    sort_counts      --Sort a count file by transcript id
    reassort_counts  --Given a set of transcript sorted count files, create a
                       set of files that have complete datasets for one or more
                       transcripts.
    slopes           --Given a set of counts, generate linear fits to the log
                       of the counts and report the slope, standard error, and
                       pvalue for each fit.
    combine          --Combine all the individual counts into a final report.
    sample_sum       --Consolidate assay level counts data into a sample level
                       counts file.
    split_count      --Split a combined counts file into pieces
    reassort_slopes  --Combine slopes either so that all data for a sample is
                       sorted together or so that all data for a transcript is
                       sorted together and split into pieces that can have
                       slope densities evaluated across all transcripts for a
                       sample, or all samples for a transcript.
    density          --Given a file of slopes, compute the slope density by
                       sample or transcript.
    final_density    --Combine a set of density files into a single final
                       report
    sample_report    --Read the sample density and report the slope with the
                       maximum density as a measure of overall 3p-bias.

For detail on an individual subtask: 
 $0 -T <task>

END_USAGE

if (!getopts('c:o:T:l:K:n:m:f:b:C:P:N:w:g:qtI:sa:x')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}
$opt_K //= -1;

my $num_read_fn = scalar @ARGV;

my %config;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
}

my $local_dn  = $config{Global}{local_dn};
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR};
$opt_l ||= $config{Global}{log_dn};
my $sam_bin     = $config{Global}{sam_bin};
my $sandbox_bin = $config{Global}{sandbox_bin} || '';
my $s3cmd_bin   = $config{Global}{s3cmd_bin};
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg};

my %c_config;
if ($opt_C) {
    $opt_C = abs_path($opt_C);
    read_config($opt_C, %c_config);
}

$opt_g ||= $c_config{Genes}{std_gene_gff}||$c_config{General}{gff_path};
$opt_g = abs_path($opt_g);
if (!$opt_s) {
    $opt_s = $c_config{General}{suppress_ends};
}

if ($opt_T eq 'prep') {
    if (   !defined $opt_o
        or !defined $opt_N
        or (!defined $opt_I 
            and ( !defined $opt_b or !defined $opt_g)))
    {
        die "$prep_usage\n\nFor -T prep, -o, -N, -g, and -b (or -I) are required.\n";
    }
    if ($opt_I) {
        $opt_I = abs_path($opt_I);
    }
    if ($opt_a) {
        $opt_a = abs_path($opt_a);
    }
}
elsif ($opt_T eq 'get_gff') {

    #$0 -T get_gff  -c cfg -o pref -n # -m # gff_fn
    if (   !$opt_o
        or !defined $opt_n
        or !defined $opt_m
        or $#ARGV != 0)
    {
        die "$get_gff_usage\n\nFor -T get_gff, -o, -n, -m are required.\n";
    }
}
elsif ($opt_T eq 'count') {

    #$0 -T count -o fn -c cfg -C cfg -n # -N nm [-b lst] gff_fn bam_fn
    if (!$opt_o or !$opt_n or !$opt_N) {
        die
          "$count_usage\n\nFor -T count, -o, -n, and -N are all required.\n";
    }
    elsif ($#ARGV < 1) {
        die
"$count_usage\n\nFor -T count, both gff_fn and bam_fn are required.\n";
    }
    $opt_b ||= $def_xscript_len_bins;
}
elsif ($opt_T eq 'sort_counts') {

    #$0 -T sort_counts -o fn -c cfg -C cfg fn
    if (!$opt_o or $#ARGV != 0) {
        die
          "$sort_counts_usage\n\nFor -T sort_counts, -o and a single input file are required.\n";
    }
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -c cfg -C cfg -n # in_fn

    if (!$opt_o or !$opt_n or !$opt_m or $#ARGV != 0) {
        die
"$combine_usage\n\nFor -T combine, -o, -n, -m, and one filename are required.\n";
    }
}
elsif ($opt_T eq 'sample_sum') {
    #$0  -T sample_sum -o fn -c cfg -C cfg -a fn in_fn
    if (!$opt_o or!$opt_a or $#ARGV != 0) {
        die "$sample_sum_usage\n\n For -T sample_sum -o, -a and an input "
          . "file are required.\n";
    }
}
elsif ($opt_T eq 'split_count') {
    #-T split_count -o dn -c cfg -C cfg -n # fn
    if (!$opt_o or !$opt_n or $#ARGV != 0) {
        die "$split_count_usage\n\n For -T split_count -o, -n and an input "
          . "file are required.\n";
    }
}
elsif ($opt_T eq 'slopes') {
    #$0 -T slopes -o fn -c cfg -C cfg  [-m #] fn
    if (!$opt_o or $#ARGV != 0) {
        die "$slopes_usage\n\n For -T slopes -o and an input "
          . "file are required.\n";
    }
}
#elsif ($opt_T eq 'test_xscript') {
#    #$0 -T test_xscript -o fn -c cfg -C cfg [-s] fn
#    if (!$opt_o or $#ARGV != 0) {
#        die "$test_xscript_usage\n\n For -T test_xscript -o and an input "
#          . "file are required.\n";
#    }
#}
elsif ($opt_T eq 'reassort_counts') {
    #$0 -T reassort_counts -o dn -n # -c cfg -C cfg  dn
    if (!$opt_o or !$opt_n  or $#ARGV != 0) {
        die "$reassort_counts_usage\n\n For -T reassort_counts -o, -n, and an input "
          . "directory are required.\n";
    }
}
elsif ($opt_T eq 'reassort_slopes') {
    #$0 -T reassort_slopes -o dn [-t] -c cfg -C cfg  -n # dn
    if (!$opt_o or !$opt_n  or $#ARGV != 0) {
        die "$reassort_slopes_usage\n\n For -T reassort_slopes -o, -n, and an input "
          . "directory are required.\n";
    }
}
elsif ($opt_T eq 'density') {
    #$0 -T density -o fn [-t] -c cfg -C cfg  fn
    if (!$opt_o or $#ARGV != 0) {
        die "$density_usage\n\n For -T density -o, and an input "
          . "file are required.\n";
    }
}
elsif ($opt_T eq 'final_density') {
    #$0 -T final_density -o fn -c cfg -C cfg  dn
    if (!$opt_o or $#ARGV != 0) {
        die "$final_density_usage\n\n For -T final_density -o, and an input "
          . "file are required.\n";
    }
}
#elsif ($opt_T eq 'final_test') {
#    #$0 -T final_test -o fn -c cfg -C cfg  dn
#    if (!$opt_o or $#ARGV != 0) {
#        die "$final_test_usage\n\n For -T final_test -o, and an input "
#          . "file are required.\n";
#    }
#}
elsif ($opt_T eq 'sample_report') {
    #$0 -T sample_report -o fn -c cfg -C cfg  fn
    if (!$opt_o or $#ARGV != 0) {
        die "$sample_report_usage\n\n For -T sample_report -o, and an input "
          . "file are required.\n";
    }
}
else {
    die
      "$usage\n\nExpected -T to be one of: prep, get_gff, count, or combine. "
      . "Got $opt_T\n";
}

my $cur_priority = $opt_P || 0;

if (!$opt_c) {
    die "$usage\n\n-c is always required.\n";
}
if (!$opt_C) {
    die "$usage\n\n-C is always required.\n";
}



if ($opt_T eq 'prep') {

#$0 -T prep  -o dn -c cfg -C cfg -N dn -R # [-w dn] [-l dn] -g gff -b fn [-P #] [-K #]

    my $bam_fn = $opt_b;

    my $local_bam_fn;
    if ($bam_fn and $bam_fn =~ m/^S3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
        close $tmp_fh;
        general_copy($bam_fn, $tmp_fn);
        $local_bam_fn = $tmp_fn;
    }
    elsif ($bam_fn) {
        $local_bam_fn = abs_path($bam_fn);
    }

    #Set when we read sample2bam (if provided). When we are given -I, however,
    #this isn't so simple.
    my $num_samples;

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }
    elsif ($opt_o !~ m{^/}) {

        #Can't use abs_path if file does not exist.
        $opt_o = cwd() . "/$opt_o";
    }

    if ($opt_l) {
        mkpath($opt_l);
        if ($opt_l !~ m{^/}) {
            $opt_l = cwd() . "/$opt_l";
        }
    }

#We keep track of two kinds of intermediate files that we may want to cleanup on
#successfull completion. Intermediate data files that
#we will clean at level 1, and error and log files that we will clean at level 2.
#Note that we can't just delete all of data_work_dn at level 1 and all of work_dn
#at level 2 because these may be the same directory.
#NOTE: clean is assumed to be a subset of pristine.
    my %to_clean;

    #data_work_dn is where partial computation results are put.
    # This is set by -w or by -N and may be S3 based.
    #work_dn is the location where the dag, submit files, and where stdout and
    #stderr files are placed (if any). Work_dn may NOT be S3 based at this
    #time.
    my ($log_dn, $data_work_dn, $work_dn, $job_nm);
    if ($opt_N =~ m{(.*?)/?([^/]+)$}) {
        $work_dn = $1 || cwd();
        $job_nm = $2;
        if (!$job_nm) {
            die "-N must end in a job_name (after an optional path).\n";
        }
        $work_dn .= "/$job_nm";
        mkpath($work_dn);
        $work_dn = abs_path($work_dn);
    }
    else {
        die "Unable to parse output path and job_name out of $opt_N.\n";
    }
    if (!$opt_w) {
        $data_work_dn = $work_dn;
    }
    else {
        $data_work_dn = "$opt_w/$job_nm";
    }
    my $s3_data_work_dn = 0;
    if ($data_work_dn =~ m/^S3:/i) {
        $s3_data_work_dn = 1;
    }
    else {
        mkpath($data_work_dn);
    }

    if ($opt_l) {

        #Note that -l is set by config if not specified on command line.
        $log_dn = "$opt_l/$job_nm";
    }
    else {
        $log_dn = $work_dn;
    }
    mkpath($log_dn);

#For pristine we can just delete both of these directories (which may be identical)
    $to_clean{pristine}{$work_dn}      = 1;
    $to_clean{pristine}{$data_work_dn} = 1;

    my $xscript_sample_rate = $c_config{General}{transcript_sampling_rate};
    if (!$xscript_sample_rate) {
        die
"No transcript_sampling_rate declared in the 3p_bias_cfg file. Stopped";
    }
    my $choose_chr_only = $c_config{General}{choose_chr_only}||0;

    my $num_xscript_sets = $c_config{General}{num_transcript_sets};
    if (!$num_xscript_sets) {
        die
          "No num_transcript_sets declared in the 3p_bias_cfg file. Stopped";
    }

    my $num_positions = $opt_n || $c_config{General}{num_positions} || 0;
    if (!$num_positions) {
        die "No -n and num_positions not declared in the -C config file. Stopped";
    }

    my $min_counts = $c_config{General}{min_counts} || 0;
    if (!$min_counts) {
        die "No min_counts declared in the 3p_bias_cfg file. Stopped";
    }

    my $expression_bins = $c_config{General}{expression_bins} || 0;
    if (!$expression_bins) {
        die "No expression_bins declared in the 3p_bias_cfg file. Stopped";
    }
    my $xscript_length_bins = $c_config{General}{xscript_length_bins} || 0;
    if (!$xscript_length_bins) {
        die
          "No xscript_length_bins declared in the 3p_bias_cfg file. Stopped";
    }

    my %a2s;
    my %s2a;
    if ($opt_a) {
        my $fn = $opt_a;
        open my $fh, '<', $fn
            or die "Unable to open file $fn for reading ($!). Stopped";
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($asy, $smpl) = split(/\t/, $line);
            push @{$s2a{$smpl}}, $asy;
            $a2s{$asy} = $smpl;
        }
        close $fh;
    }

    #   Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!). Stopped";

    my @gff_subset_nms;
    if (!$opt_I) {
        #Set up get_gff job

        my $data_get_gff_dn = "$data_work_dn/get_gff";
        $to_clean{clean}{$data_get_gff_dn} = 1;
        mkpath($data_get_gff_dn) unless $s3_data_work_dn;
        my $io_get_gff_dn = "$work_dn/get_gff.dir";
        $to_clean{clean_if_empty}{$io_get_gff_dn} = 1;
        mkpath($io_get_gff_dn);
        my $log_get_gff_dn = "$work_dn/get_gff.dir";
        mkpath($log_get_gff_dn);
        my $get_gff_sub_fn = "$work_dn/get_gff.submit";
        my $get_gff_out    = "$data_get_gff_dn/xscript_gff.";

        foreach my $gff_num (0 .. $num_xscript_sets - 1) {
            push @gff_subset_nms, "${get_gff_out}$gff_num";
        }
        print {$dfh} "JOB get_gff $get_gff_sub_fn DIR $io_get_gff_dn\n";
        print {$dfh} "VARS get_gff job_name=\"get_gff\"\n";
        my $options = '';
        if (!$choose_chr_only) {
            $options .= '-x ';
        }
        print {$dfh} "VARS get_gff out_pref=\"$get_gff_out\" "
          . "job_name=\"get_gff\" sample_rate=\"$xscript_sample_rate\" options=\"$options\" "
          . "num_sets=\"$num_xscript_sets\" in_gff=\"$opt_g\"\n";

        open my $gsfh, '>', $get_gff_sub_fn
          or die "Unable to open file $get_gff_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_get_gff_dn/error.\$(job_name)
output    =  $io_get_gff_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{get_gff_submit}
arguments = -T get_gff -o \$(out_pref) -c $opt_c -C $opt_C -m \$(num_sets) \$(options) -n \$(sample_rate) \$(in_gff)
queue
END_SUBMIT
       close $gsfh;
    }

    my $rep_list_fn = "$work_dn/count_reports.txt";
    my @all_count_fn;
    my %count_fn2count_job;
    my %smpl2bam_job;
    if (!$opt_I) {
        #Now create a count job for every bam file (or sample) and gff_subset
        my $data_count_dn = "$data_work_dn/count";
        $to_clean{clean}{$data_count_dn} = 1;
        mkpath($data_count_dn) unless $s3_data_work_dn;
        my $io_count_dn = "$work_dn/count.dir";
        $to_clean{clean_if_empty}{$io_count_dn} = 1;
        mkpath($io_count_dn);
        my $log_count_dn = "$work_dn/count.dir";
        mkpath($log_count_dn);
        my $count_sub_fn = "$work_dn/count.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of count report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.

        ####PLAN (Aug 27,2015)
        #   Turn the count_reports.txt file into a file that contains sets of
        #   count tasks to do (sample, gff, bam, and counts file.
        #   Generate a jobs that take sets of inputs from this file so that we
        #   can avoid having 100s of thousands of separate jobs, which can
        #   happen pretty easily currently
        my %smpl2bams;
        open my $fh, '<', $local_bam_fn
          or die "Unable to open file $local_bam_fn ($bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($asy, $fn) = split(/\t/, $line);
            if (!$asy or !$fn) {
                die "Expected tab delimited assay name and bam pathname in "
                  . "$bam_fn. Stopped";
            }
            if ($opt_a) {
                my $smpl = $a2s{$asy};
                if (!$smpl) {
                    die "No smpl defined for asy $asy\n";
                }
                push @{$smpl2bams{$smpl}}, $fn;
            } else {
                push @{$smpl2bams{$asy}}, $fn;
            }
        }

        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";
        foreach my $smpl (keys %smpl2bams) {
            $num_samples++;
            foreach my $gff_path (@gff_subset_nms) {
                (my $gff_nm = $gff_path) =~ s/.*\///;
                my $job_nm = "count_${smpl}_${gff_nm}";
                $job_nm =~ s/\./_/g;
                $smpl2bam_job{$smpl}{$gff_nm} = $job_nm;
                my $count_out = "$data_count_dn/$smpl/$gff_nm";
                print {$rfh} "$count_out\n";
                push @all_count_fn, $count_out;
                $count_fn2count_job{$count_out} = $job_nm;

                my $bam_fn_str = join(' ', @{$smpl2bams{$smpl}});
                print {$dfh} "JOB $job_nm $count_sub_fn DIR $io_count_dn\n";
                print {$dfh} "VARS $job_nm  gff_fn=\"$gff_path\" bam_fn=\"$bam_fn_str\" "
                  . "job_name=\"$job_nm\" out_fn=\"$count_out\" "
                  . "num_pos=\"$num_positions\" sample=\"$smpl\"\n";
                print {$dfh} "Parent get_gff Child $job_nm\n";
            }

        }
        close $fh;
        close $rfh;

        open my $csfh, '>', $count_sub_fn
          or die "Unable to open file $count_sub_fn for writing ($!). Stopped";

        my $opt_str = '';
        print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_count_dn/error.\$(job_name)
output    =  $io_count_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{count_submit}
arguments = -T count -o \$(out_fn) -c $opt_c -C $opt_C -n \$(num_pos)  -N \$(sample) -b $xscript_length_bins \$(gff_fn) \$(bam_fn)
queue
END_SUBMIT
        close $csfh;
    }

    my $combined_counts_fn;
    if (!$opt_I) {
        if ($opt_a) {
            $combined_counts_fn = "$opt_o/sample_3p_bias_data.txt";
        } else {
            $combined_counts_fn = "$opt_o/assay_3p_bias_data.txt";
        }
        #Set up the combine job
        my $io_combine_dn         = "$work_dn/combine.dir";
        $to_clean{clean_if_empty}{$io_combine_dn} = 1;
        mkpath($io_combine_dn);
        my $log_combine_dn = "$work_dn/combine.dir";
        mkpath($log_combine_dn);
        my $combine_sub_fn = "$work_dn/combine.submit";
        open my $bsfh, '>', $combine_sub_fn
          or die "Unable to open file $combine_sub_fn for writing ($!). Stopped";

        print {$bsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_combine_dn/error
output    =  $io_combine_dn/out
executable = $abs_bin 
priority = $cur_priority

$config{condor}{combine_submit}
arguments = -T combine -o \$(out_fn) -c $opt_c -C $opt_C -n $expression_bins -m $min_counts $rep_list_fn
queue
END_SUBMIT
        close $bsfh;

        print {$dfh} "JOB combine $combine_sub_fn DIR $io_combine_dn\n";
        print {$dfh} "VARS combine job_name=\"combine\" out_fn=\"$combined_counts_fn\"\n";
        foreach my $smpl (keys %smpl2bam_job) {
            foreach my $gff_nm (keys %{ $smpl2bam_job{$smpl} }) {
                my $count_job = $smpl2bam_job{$smpl}{$gff_nm};
                print {$dfh} "Parent $count_job Child combine\n";
            }
        }
    }

    #If we have an input counts file we will first split it up into pieces
    #that we can compute slopes for independently. 
    #I am targetting about 40MB per piece when we specify an existing datafile
    #with -I
    #We also need to set $num_samples from this as we don't have a sample2bam
    #file and we use this for sizing late steps.
    #Our input file may be assay based or samplebased and we may be requesting
    #either assay based results (no -a) or sample based results (-a). If we
    #have sample data we cannot produce assay results. If our input is assay
    #based, however, we can produce either but we may have to work on it. If
    #the input file name starts with 'sample_' we assume that the input is
    #sample based. Otherwise we assume it is assay based.

    #If we are requesting sample level and we have an existing assay level
    #input file we need to consolidate the data at the sample level. This is
    #done with the sample_sum task.
    
    my $make_sample_sum = 0;
    if ($opt_I) {
        if ($opt_I =~ m/^sample_/ and !$opt_a) {
            die "Input file $opt_I is sample based and assay based results are "
               ."requested. We can't do this. Either use -a to request sample based "
               ."results or use an assay based input file (or redo analysis from "
               ."scratch.\n";
        }

        if ($opt_I !~ m/^sample_/ and $opt_a) {
            $make_sample_sum = 1;
        }
    }

    if ($make_sample_sum) {
        #Set up the sample_sum job
        my $io_sample_sum_dn         = "$work_dn/sample_sum.dir";
        $to_clean{clean_if_empty}{$io_sample_sum_dn} = 1;
        mkpath($io_sample_sum_dn);
        my $log_sample_sum_dn = "$work_dn/sample_sum.dir";
        mkpath($log_sample_sum_dn);
        my $sample_sum_sub_fn = "$work_dn/sample_sum.submit";
        $combined_counts_fn =  "$opt_o/sample_3p_bias_data.txt";
        open my $bsfh, '>', $sample_sum_sub_fn
          or die "Unable to open file $sample_sum_sub_fn for writing ($!). Stopped";

        print {$bsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_sample_sum_dn/error
output    =  $io_sample_sum_dn/out
executable = $abs_bin 
priority = $cur_priority

$config{condor}{sample_sum_submit}
arguments = -T sample_sum -o $combined_counts_fn -c $opt_c -C $opt_C -a $opt_a $opt_I
queue
END_SUBMIT
        close $bsfh;

        print {$dfh} "JOB sample_sum $sample_sum_sub_fn DIR $io_sample_sum_dn\n";
        print {$dfh} "VARS sample_sum job_name=\"sample_sum\"\n";
    }

    if ($opt_I) {
        my $inp_file_size = -s $opt_I;
        #This is an over-estimate if we'll be consolidating at the sample
        #level but it's all we've got.
        my $num_count_split = int($inp_file_size / 40_000_000);
        $num_count_split = 1 if (!$num_count_split);
        if (!$make_sample_sum) {
            $combined_counts_fn = $opt_I;
        }
        if ($opt_a) {
            $num_samples = scalar keys %s2a;
        } else {
            #We're reading the whole input file here just to count the samples. It
            #would be nice to come up with something better...
            $num_samples = `cut -f1 $combined_counts_fn|uniq|sort -u|wc -l`;
            $num_samples =~ s/\s+$//;
        }

        #Set up the split_count job
        my $data_split_count_dn = "$data_work_dn/split_count";
        $to_clean{clean}{$data_split_count_dn} = 1;
        mkpath($data_split_count_dn) unless $s3_data_work_dn;
        my $io_split_count_dn         = "$work_dn/split_count.dir";
        $to_clean{clean_if_empty}{$io_split_count_dn} = 1;
        mkpath($io_split_count_dn);
        my $log_split_count_dn = "$work_dn/split_count.dir";
        mkpath($log_split_count_dn);
        my $split_count_sub_fn = "$work_dn/split_count.submit";

        foreach my $i (1..$num_count_split) {
            push @all_count_fn, "$data_split_count_dn/split.$i";
        }

        open my $bsfh, '>', $split_count_sub_fn
          or die "Unable to open file $split_count_sub_fn for writing ($!). Stopped";

        print {$bsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_split_count_dn/error
output    =  $io_split_count_dn/out
executable = $abs_bin 
priority = $cur_priority

$config{condor}{split_count_submit}
arguments = -T split_count -o $data_split_count_dn -c $opt_c -C $opt_C -n $num_count_split $combined_counts_fn 
queue
END_SUBMIT
        close $bsfh;

        print {$dfh} "JOB split_count $split_count_sub_fn DIR $io_split_count_dn\n";
        print {$dfh} "VARS split_count job_name=\"split_count\"\n";
        if ($make_sample_sum) {
            print {$dfh} "Parent sample_sum Child split_count\n";
        }
    }

    #Set up the sort_count jobs. One for each count file
    my @all_sort_count_jobs;
    my $data_sort_counts_dn = "$data_work_dn/sort_counts";
    $to_clean{clean}{$data_sort_counts_dn} = 1;
    mkpath($data_sort_counts_dn) unless $s3_data_work_dn;
    my $io_sort_counts_dn         = "$work_dn/sort_counts.dir";
    $to_clean{clean_if_empty}{$io_sort_counts_dn} = 1;
    mkpath($io_sort_counts_dn);
    my $log_sort_counts_dn = "$work_dn/sort_counts.dir";
    mkpath($log_sort_counts_dn);
    my $sort_counts_sub_fn = "$work_dn/sort_counts.submit";

    foreach my $i (0..$#all_count_fn) {
        my $count_fn = $all_count_fn[$i];
        my $sort_count_fn = "$data_sort_counts_dn/sort_count.$i";
        my $job_nm = "sort_count_$i";
        push @all_sort_count_jobs, $job_nm;
        print {$dfh} "JOB $job_nm $sort_counts_sub_fn DIR $io_sort_counts_dn\n";
        print {$dfh} "VARS $job_nm  job_name=\"$job_nm\" in=\"$count_fn\" out=\"$sort_count_fn\"\n";
        if ($opt_I) {
            print {$dfh} "Parent split_count Child $job_nm\n";
        } else {
            my $count_job = $count_fn2count_job{$count_fn};
            print {$dfh} "Parent $count_job Child $job_nm\n";
        }
    }


    open my $scsfh, '>', $sort_counts_sub_fn
      or die "Unable to open file $sort_counts_sub_fn for writing ($!). Stopped";

    print {$scsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_sort_counts_dn/error.\$(job_name)
output    =  $io_sort_counts_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{sort_count_submit}
arguments = -T sort_counts -o \$(out) -c $opt_c -C $opt_C \$(in)
queue
END_SUBMIT
    close $scsfh;

    #Set up the slope jobs. One for each count file
    my @all_slope_jobs;
    my $data_slopes_dn = "$data_work_dn/slopes";
    $to_clean{clean}{$data_slopes_dn} = 1;
    mkpath($data_slopes_dn) unless $s3_data_work_dn;
    my $io_slopes_dn         = "$work_dn/slopes.dir";
    $to_clean{clean_if_empty}{$io_slopes_dn} = 1;
    mkpath($io_slopes_dn);
    my $log_slopes_dn = "$work_dn/slopes.dir";
    mkpath($log_slopes_dn);
    my $slopes_sub_fn = "$work_dn/slopes.submit";

    my $min_max = $opt_m // $c_config{General}{min_counts} // 10;
    foreach my $i (0..$#all_count_fn) {
        my $count_fn = $all_count_fn[$i];
        my $slope_fn = "$data_slopes_dn/slope.$i";
        my $job_nm = "slope_$i";
        push @all_slope_jobs, $job_nm;
        print {$dfh} "JOB $job_nm $slopes_sub_fn DIR $io_slopes_dn\n";
        print {$dfh} "VARS $job_nm  job_name=\"$job_nm\" in=\"$count_fn\" out=\"$slope_fn\" "
                     . "min=\"$min_max\"\n";
        if ($opt_I) {
            print {$dfh} "Parent split_count Child $job_nm\n";
        } else {
            my $count_job = $count_fn2count_job{$count_fn};
            print {$dfh} "Parent $count_job Child $job_nm\n";
        }
    }

    my $opt_str = '';
    if ($opt_s) {
        $opt_str = '-s';
    }

    open my $bsfh, '>', $slopes_sub_fn
      or die "Unable to open file $slopes_sub_fn for writing ($!). Stopped";

    print {$bsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_slopes_dn/error.\$(job_name)
output    =  $io_slopes_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{slopes_submit}
arguments = -T slopes -o \$(out) $opt_str -c $opt_c -C $opt_C -m \$(min) \$(in)
queue
END_SUBMIT
    close $bsfh;

    #$0 -T reassort_counts -o dn -c cfg -C cfg  -n # dn
    #Currently I am chosing a completely arbitrary number of transcript
    #evaluation tasks to
    #create. It's either 100 or the number of samples, whichever is less. Need
    #to be smarter about this! Also, note that I read the whole -I combined
    #counts file to set num_samples and the only reason I am doing it is right
    #here. I can't split up into more pieces than the number of samples,
    #however, so I'm not sure what else to do... Note that I am assuming that
    #the number of transcripts is large compared to the number of samples.
    my $num_xscript_tasks = min(100, $num_samples);
    my $reassort_counts_job = 'reassort_counts';
    my $data_reassort_counts_dn = "$data_work_dn/reassort_counts";
    $to_clean{clean}{$data_reassort_counts_dn} = 1;
    mkpath($data_reassort_counts_dn) unless $s3_data_work_dn;
    my $io_reassort_counts_dn         = "$work_dn/reassort_counts.dir";
    $to_clean{clean_if_empty}{$io_reassort_counts_dn} = 1;
    mkpath($io_reassort_counts_dn);
    my $log_reassort_counts_dn = "$work_dn/reassort_counts.dir";
    mkpath($log_reassort_counts_dn);
    my $reassort_counts_sub_fn = "$work_dn/reassort_counts.submit";
    open my $rcsfh, '>', $reassort_counts_sub_fn
      or die "Unable to open file $reassort_counts_sub_fn for writing ($!). Stopped";

    print {$rcsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_reassort_counts_dn/error.\$(job_name)
output    =  $io_reassort_counts_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{reassort_counts_submit}
arguments = -T reassort_counts -o $data_reassort_counts_dn -c $opt_c -C $opt_C -n $num_xscript_tasks $data_sort_counts_dn
queue
END_SUBMIT
    close $rcsfh;

    print {$dfh} "JOB $reassort_counts_job $reassort_counts_sub_fn DIR $io_reassort_counts_dn\n";
    print {$dfh} "VARS $reassort_counts_job job_name=\"$reassort_counts_job\" \n";
    foreach my $sort_cnt_job (@all_sort_count_jobs) {
        print {$dfh} "Parent $sort_cnt_job Child $reassort_counts_job\n";
    }

#    #$0 -T test_xscript -o fn -c cfg -C cfg [-s] fn
#    #Set up the test_xscript jobs. One for each transcript sorted count file
#    my @xscript_count_fns;
#    foreach my $i (1..$num_xscript_tasks) {
#        push @xscript_count_fns, "$data_reassort_counts_dn/transcript_counts.$i";
#    }
#    my @all_test_jobs;
#    my $data_test_xscript_dn = "$data_work_dn/test_xscript";
#    $to_clean{clean}{$data_test_xscript_dn} = 1;
#    mkpath($data_test_xscript_dn) unless $s3_data_work_dn;
#    my $io_test_xscript_dn         = "$work_dn/test_xscript.dir";
#    $to_clean{clean_if_empty}{$io_test_xscript_dn} = 1;
#    mkpath($io_test_xscript_dn);
#    my $log_test_xscript_dn = "$work_dn/test_xscript.dir";
#    mkpath($log_test_xscript_dn);
#    my $test_xscript_sub_fn = "$work_dn/test_xscript.submit";
#
#    foreach my $i (0..$#xscript_count_fns) {
#        my $count_fn = $xscript_count_fns[$i];
#        my $test_fn = "$data_test_xscript_dn/test.$i";
#        my $job_nm = "test_$i";
#        push @all_test_jobs, $job_nm;
#        print {$dfh} "JOB $job_nm $test_xscript_sub_fn DIR $io_test_xscript_dn\n";
#        print {$dfh} "VARS $job_nm  job_name=\"$job_nm\" in=\"$count_fn\" "
#                     . "out=\"$test_fn\"\n";
#        print {$dfh} "Parent $reassort_counts_job Child $job_nm\n";
#    }
#
#    $opt_str = '';
#    if ($opt_s) {
#        $opt_str = '-s';
#    }
#
#    open my $txsfh, '>', $test_xscript_sub_fn
#      or die "Unable to open file $test_xscript_sub_fn for writing ($!). Stopped";
#
#    print {$txsfh} <<"END_SUBMIT";
#universe  = vanilla
#getenv    = true
#
##error and output must be accessible to execute host (NFS OK but not S3)
#error     =  $io_test_xscript_dn/error.\$(job_name)
#output    =  $io_test_xscript_dn/out.\$(job_name)
#executable = $abs_bin 
#priority = $cur_priority
#
#$config{condor}{test_xscript_submit}
#arguments = -T test_xscript -o \$(out) $opt_str -c $opt_c -C $opt_C \$(in)
#queue
#END_SUBMIT
#    close $txsfh;
    
    #$0 -T reassort_slopes -o dn [-t] -c cfg -C cfg  -n # dn
    #Currently I am chosing a completely arbitrary number of density tasks to
    #create. It's either 100 or the number of samples, whichever is less. Need
    #to be smarter about this! Also, note that I read the whole -I combined
    #counts file to set num_samples and the only reason I am doing it is right
    #here. I can't split up into more pieces than the number of samples,
    #however, so I'm not sure what else to do... Note that I am assuming that
    #the number of transcripts is large compared to the number of samples.
    my $num_density_tasks = min(100, $num_samples);
    my ($tx_reassort_job, $sm_reassort_job);
    my $data_reassort_slopes_dn = "$data_work_dn/reassort_slopes";
    $to_clean{clean}{$data_reassort_slopes_dn} = 1;
    mkpath($data_reassort_slopes_dn) unless $s3_data_work_dn;
    my $io_reassort_slopes_dn         = "$work_dn/reassort_slopes.dir";
    $to_clean{clean_if_empty}{$io_reassort_slopes_dn} = 1;
    mkpath($io_reassort_slopes_dn);
    my $log_reassort_slopes_dn = "$work_dn/reassort_slopes.dir";
    mkpath($log_reassort_slopes_dn);
    my $reassort_slopes_sub_fn = "$work_dn/reassort_slopes.submit";
    open my $rsfh, '>', $reassort_slopes_sub_fn
      or die "Unable to open file $reassort_slopes_sub_fn for writing ($!). Stopped";

    print {$rsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_reassort_slopes_dn/error.\$(job_name)
output    =  $io_reassort_slopes_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{reassort_slopes_submit}
arguments = -T reassort_slopes -o \$(out) \$(options) -c $opt_c -C $opt_C -n $num_density_tasks $data_slopes_dn 
queue
END_SUBMIT
    close $rsfh;

    my (@xscript_slope_fns, @sample_slope_fns);
    #foreach my $class ('sample', 'transcript') {
    foreach my $class ('sample') {
        my $rs_jb = "reassort_slopes_$class";
        my $options = '';
        if ($class eq 'transcript') {
            $tx_reassort_job = $rs_jb;
            $options = '-t';
            foreach my $i (1..$num_density_tasks) {
                push @xscript_slope_fns, "$data_reassort_slopes_dn/by_$class/split.$i";
            }
        } else {
            $sm_reassort_job = $rs_jb;
            foreach my $i (1..$num_density_tasks) {
                push @sample_slope_fns, "$data_reassort_slopes_dn/by_$class/split.$i";
            }
        }
        print {$dfh} "JOB $rs_jb $reassort_slopes_sub_fn DIR $io_reassort_slopes_dn\n";
        print {$dfh} "VARS $rs_jb job_name=\"$rs_jb\" out=\"$data_reassort_slopes_dn/by_$class\" "
                   . "options=\"$options\"\n";
        foreach my $slope_job (@all_slope_jobs) {
            print {$dfh} "Parent $slope_job Child $rs_jb\n";
        }
    }

    #$0 -T density -o fn [-t] -c cfg -C cfg  fn
    #Create a density job for each of the transcript and sample slope inputs
    my $data_density_dn = "$data_work_dn/density";
    $to_clean{clean}{$data_density_dn} = 1;
    mkpath($data_density_dn) unless $s3_data_work_dn;
    my $io_density_dn         = "$work_dn/density.dir";
    $to_clean{clean_if_empty}{$io_density_dn} = 1;
    mkpath($io_density_dn);
    my $log_density_dn = "$work_dn/density.dir";
    mkpath($log_density_dn);
    my $density_sub_fn = "$work_dn/density.submit";
    open my $dsfh, '>', $density_sub_fn
      or die "Unable to open file $density_sub_fn for writing ($!). Stopped";

    print {$dsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_density_dn/error.\$(job_name)
output    =  $io_density_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{density_submit}
arguments = -T density -o \$(out) \$(options) -c $opt_c -C $opt_C \$(in) 
queue
END_SUBMIT
    close $dsfh;

    my @sm_density_jobs;
    my @tx_density_jobs;
    #foreach my $class ('sample', 'transcript') {
    foreach my $class ('sample') {
        my @in_fns;
        if ($class eq 'sample') {
            @in_fns = @sample_slope_fns;
        } else {
            @in_fns = @xscript_slope_fns;
        }
        foreach my $i (0..$#in_fns) {
            my $in_fn = $in_fns[$i];
            my $out_fn = "$data_density_dn/by_${class}/density.$i";
            my $job_nm = "density_${class}_$i";
            my $options = '';
            if ($class eq 'transcript') {
                $options = '-t';
            }
            print {$dfh} "JOB $job_nm $density_sub_fn DIR $io_density_dn\n";
            print {$dfh} "VARS $job_nm job_name=\"$job_nm\" out=\"$out_fn\" "
                       . "options=\"$options\" in=\"$in_fn\" \n";
            if ($class eq 'sample') {
                print {$dfh} "Parent $sm_reassort_job Child $job_nm\n";
                push @sm_density_jobs, $job_nm;
            } else {
                print {$dfh} "Parent $tx_reassort_job Child $job_nm\n";
                push @tx_density_jobs, $job_nm;
            }
        }

    }

    #$0 -T final_density -o fn -c cfg -C cfg  dn
    #Create a final_density job for transcripts and for samples
    my $data_final_density_dn = "$data_work_dn/final_density";
    $to_clean{clean}{$data_final_density_dn} = 1;
    mkpath($data_final_density_dn) unless $s3_data_work_dn;
    my $io_final_density_dn         = "$work_dn/final_density.dir";
    $to_clean{clean_if_empty}{$io_final_density_dn} = 1;
    mkpath($io_final_density_dn);
    my $log_final_density_dn = "$work_dn/final_density.dir";
    mkpath($log_final_density_dn);
    my $final_density_sub_fn = "$work_dn/final_density.submit";
    open my $fdsfh, '>', $final_density_sub_fn
      or die "Unable to open file $final_density_sub_fn for writing ($!). Stopped";

    print {$fdsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_final_density_dn/error.\$(job_name)
output    =  $io_final_density_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{final_density_submit}
arguments = -T final_density -o \$(out) -c $opt_c -C $opt_C \$(in) 
queue
END_SUBMIT
    close $fdsfh;

    my @final_density_jobs;
    my $sample_density_job;
    my $sample_slope_density_fn;
    #foreach my $class ('sample', 'transcript') {
    foreach my $class ('sample') {
        my $in_dn = "$data_density_dn/by_${class}";
        my $job_nm = "final_density_$class";
        my $out_fn;
        if ($class eq 'sample') {
            if ($opt_a) {
                $out_fn = "$opt_o/sample_slope_density.txt";
            } else {
                $out_fn = "$opt_o/assay_slope_density.txt";
            }
        } else {
            $out_fn = "$opt_o/${class}_slope_density.txt";
        }
        push @final_density_jobs, $job_nm;
        if ($class eq 'sample') {
            $sample_density_job = $job_nm;
        }
        print {$dfh} "JOB $job_nm $final_density_sub_fn DIR $io_final_density_dn\n";
        print {$dfh} "VARS $job_nm job_name=\"$job_nm\" out=\"$out_fn\" "
                   . "in=\"$in_dn\" \n";
        if ($class eq 'sample') {
            foreach my $p_job (@sm_density_jobs) {
                print {$dfh} "Parent $p_job Child $job_nm\n";
            }
            $sample_slope_density_fn = $out_fn;
        } else {
            foreach my $p_job (@tx_density_jobs) {
                print {$dfh} "Parent $p_job Child $job_nm\n";
            }
        }

    }
    my @final_jobs = @final_density_jobs;

#    #$0 -T final_test -o fn -c cfg -C cfg  dn
#    my $data_final_test_dn = "$data_work_dn/final_test";
#    $to_clean{clean}{$data_final_test_dn} = 1;
#    mkpath($data_final_test_dn) unless $s3_data_work_dn;
#    my $io_final_test_dn         = "$work_dn/final_test.dir";
#    $to_clean{clean_if_empty}{$io_final_test_dn} = 1;
#    mkpath($io_final_test_dn);
#    my $log_final_test_dn = "$work_dn/final_test.dir";
#    mkpath($log_final_test_dn);
#    my $final_test_sub_fn = "$work_dn/final_test.submit";
#    my $report_fn;
#    if ($opt_a) {
#        $report_fn = "$opt_o/sample_transcript_report.txt";
#    } else {
#        $report_fn = "$opt_o/assay_transcript_report.txt";
#    }
#    open my $ftsfh, '>', $final_test_sub_fn
#      or die "Unable to open file $final_test_sub_fn for writing ($!). Stopped";
#
#    print {$ftsfh} <<"END_SUBMIT";
#universe  = vanilla
#getenv    = true
#
##error and output must be accessible to execute host (NFS OK but not S3)
#error     =  $io_final_test_dn/error
#output    =  $io_final_test_dn/out
#executable = $abs_bin 
#priority = $cur_priority
#
#$config{condor}{final_test_submit}
#arguments = -T final_test -o $report_fn -c $opt_c -C $opt_C $data_test_xscript_dn
#queue
#END_SUBMIT
#    close $ftsfh;
#
#    my $final_test_job = 'final_test_report';
#    print {$dfh} "JOB $final_test_job $final_test_sub_fn DIR $io_final_test_dn\n";
#    print {$dfh} "VARS $final_test_job job_name=\"$final_test_job\"\n";
#    foreach my $tjob (@all_test_jobs) {
#        print {$dfh} "Parent $tjob Child $final_test_job\n";
#    }
#    push @final_jobs, $final_test_job;

    #$0 -T sample_report -o fn -c cfg -C cfg  fn
    my $report_fn;
    my $data_sample_report_dn = "$data_work_dn/sample_report";
    $to_clean{clean}{$data_sample_report_dn} = 1;
    mkpath($data_sample_report_dn) unless $s3_data_work_dn;
    my $io_sample_report_dn         = "$work_dn/sample_report.dir";
    $to_clean{clean_if_empty}{$io_sample_report_dn} = 1;
    mkpath($io_sample_report_dn);
    my $log_sample_report_dn = "$work_dn/sample_report.dir";
    mkpath($log_sample_report_dn);
    my $sample_report_sub_fn = "$work_dn/sample_report.submit";
    if ($opt_a) {
        $report_fn = "$opt_o/sample_3p_bias_report.txt";
    } else {
        $report_fn = "$opt_o/assay_3p_bias_report.txt";
    }
    open my $srsfh, '>', $sample_report_sub_fn
      or die "Unable to open file $sample_report_sub_fn for writing ($!). Stopped";

    print {$srsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_sample_report_dn/error
output    =  $io_sample_report_dn/out
executable = $abs_bin 
priority = $cur_priority

$config{condor}{sample_report_submit}
arguments = -T sample_report -o $report_fn -c $opt_c -C $opt_C $sample_slope_density_fn
queue
END_SUBMIT
    close $srsfh;

    my $smpl_report_job = 'sample_3p_report';
    print {$dfh} "JOB $smpl_report_job $sample_report_sub_fn DIR $io_sample_report_dn\n";
    print {$dfh} "VARS $smpl_report_job job_name=\"$smpl_report_job\"\n";
    print {$dfh} "Parent $sample_density_job Child $smpl_report_job\n";
    push @final_jobs, $smpl_report_job;



    if (!$opt_K or $opt_K != -1) {
        #Set up cleanup, if requested
        my $log_clean_dn = "$work_dn/clean.dir";
        mkpath($log_clean_dn);

        my @fs_to_delete_if_empty;
        foreach my $fn (keys %{ $to_clean{clean_if_empty} }) {
            push @fs_to_delete_if_empty, $fn;
        }
        if (@fs_to_delete_if_empty) {
            my $clean_jn     = 'fsclean_empty';
            my $clean_sub_fn = "$work_dn/fsclean_empty.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $job (@final_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }

            open my $csfh, '>', $clean_sub_fn
              or die
              "Unable to open file $clean_sub_fn for writing ($!). Stopped";

            print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
executable = /usr/bin/find
priority = $cur_priority
notification = never
END_SUBMIT
            while (@fs_to_delete_if_empty) {
                my $dn = shift @fs_to_delete_if_empty;
                print {$csfh} "arguments  = $dn -empty -delete\n" . "queue\n";
            }
            close $csfh;
        }
    }

    if ($opt_K and $opt_K != -1) {

  #Unfortunately, multiple executables is (according to the 7.6 condor manual)
  #not guaranteed to work. Therefore we can't just interleave an executable of
  #s3cmd (to delete s3 based files) with an executable of 'rm' for file system
  #based files. For this reason, we (possibly) create two different submit
  #files, one to delete s3 based files and another to delete filesystem based
  #files.

        my @s3_to_delete;
        my @fs_to_delete;
        if ($opt_K > 1) {
            foreach my $fn (keys %{ $to_clean{pristine} }) {
                if ($fn =~ m/^s3:/i) {
                    push @s3_to_delete, $fn;
                }
                else {
                    push @fs_to_delete, $fn;
                }
            }
        }
        else {
            foreach my $fn (keys %{ $to_clean{clean} }) {
                if ($fn =~ m/^s3:/i) {
                    push @s3_to_delete, $fn;
                }
                else {
                    push @fs_to_delete, $fn;
                }
            }
        }
        my $log_clean_dn = "$work_dn/clean.dir";
        mkpath($log_clean_dn);

        if (@s3_to_delete) {
            my $clean_jn     = 's3clean';
            my $clean_sub_fn = "$work_dn/s3clean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $job (@final_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }

            open my $csfh, '>', $clean_sub_fn
              or die
              "Unable to open file $clean_sub_fn for writing ($!). Stopped";

            print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
executable = $s3cmd_bin 
priority = $cur_priority
notification = never
END_SUBMIT
            foreach my $fn (@s3_to_delete) {
                print {$csfh}
                  "arguments  = -c $s3cmd_cfg --recursive del $fn\n"
                  . "queue\n";
            }
            close $csfh;
        }

        if (@fs_to_delete) {
            my $clean_jn     = 'fsclean';
            my $clean_sub_fn = "$work_dn/fsclean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $job (@final_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }

            open my $csfh, '>', $clean_sub_fn
              or die
              "Unable to open file $clean_sub_fn for writing ($!). Stopped";

            print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
executable = /bin/rm
priority = $cur_priority
notification = never
END_SUBMIT
            while (@fs_to_delete) {
                my $max = 10;
                my @list;
                while (@fs_to_delete and $max) {
                    push @list, shift @fs_to_delete;
                    $max--;
                }
                print {$csfh} "arguments  = -rf @list\n" . "queue\n";
            }
            close $csfh;
        }
    }

    close $dfh;

    if (!$opt_q) {
        (my $dag_dn = $dag_fn) =~ s/\/[^\/]*$//;
        print "#If running on GridEngine, Process by running:\n"
            . "$bin_root/../util/condor/sub_edit.py -c 'aws_costcenter' -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n"
          . "condor_submit_dag -notification never $dag_fn\n";
      }
    exit;
}
elsif ($opt_T eq 'get_gff') {

    # -T get_gff  -c cfg -C cfg -o pref -n # -m # [-x] gff_fn

    my $in_fn   = shift;
    my $s3_in   = 0;
    my $cat_cmd = 'cat';
    if ($in_fn =~ m/\.gz/) {
        $cat_cmd = 'zcat';
    }
    elsif ($in_fn =~ m/\.bz2/) {
        $cat_cmd = 'bzcat';
    }
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $s3_out         = 0;
    my $local_out_pref = $opt_o;
    (my $odn = $opt_o) =~ s/\/[^\/]*$//;
    my $local_out_dn = $odn;
    (my $pref = $opt_o) =~ s/.*\///;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out         = 1;
        $local_out_dn   = tempdir(DIR => $local_dn, CLEANUP => 1);
        $local_out_pref = "$local_out_dn/$pref";
    }
    else {
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    #We need to create $opt_m sub-gff files. We open this many output files
    #and alternate which we print to.
    my $tr_cnt = 0;
    my %cnt2ofh;
    foreach my $cnt (0 .. $opt_m - 1) {
        my $ofn = "${local_out_pref}$cnt";
        open my $ofh, '>', $ofn
          or die "Unable to open file $ofn for writing ($!). Stopped";
        $cnt2ofh{$cnt} = $ofh;
    }

    my $cur_rna_id;
    my $cur_tr_id;
    my $cur_rna_line;
    my @exons;

    if (!-s $in_fn) {
        die "GFF file $in_fn does not exist. Stopped";
    }
    open my $fh, "$cat_cmd $in_fn|"
      or die "Unable to open $in_fn with $cat_cmd ($!). Stopped";
  LINE:
    while (my $line = <$fh>) {
        next LINE if ($line =~ m/^#/);
        chomp $line;
        my ($chr, $src, $rec, $start, $stop, $score, $lstrand, $frame, $attr)
          = split(/\t/, $line);
        #Use only protein coding transcripts
        next LINE if ($rec ne 'exon' and $rec !~ m/mRNA/i);
        #Use only transcripts from 'primary chromosomes' Otherwise we get
        #'duplicate' records with transcripts of different lengths.
        next LINE if (!$opt_x and $chr !~ m/^chr\d+/ and $chr !~ m/^\d+$/ and $chr ne 'chrX');
        my ($gene_id, $tr_id);
        if ($attr =~ m/GeneID[=:]([^;]+)/) {
            $gene_id = $1;
        }
        if ($attr =~ m/transcript_id=([^;]+)/) {
            $tr_id = $1;
        }
        if (!$tr_id and $attr =~ m/Genbank:([^;]+)/) {
            $tr_id = $1;
        }
        if ($rec eq 'exon') {
            my $parent = 'unk';
            if ($attr =~ m/Parent=([^;]+)/) {
                $parent = $1;
            }
            if (!$cur_rna_id or $parent ne $cur_rna_id) {
                next LINE;
            }
            push @exons,
              join("\t",
                $chr,  $src,   'exon',   $start,
                $stop, $score, $lstrand, $frame);
        }
        else {
            if ($cur_rna_line and @exons) {
                flush_gff_data($cnt2ofh{ $tr_cnt++ % $opt_m },
                    $cur_tr_id, $cur_rna_line, \@exons);
                $cur_rna_line = '';
                $cur_rna_id   = '';
                $cur_tr_id    = '';
                @exons        = ();
            }

            #Should we pick this transcript?
            #-n is the sampling rate
            if (int(rand($opt_n)) == 0 and $gene_id and $tr_id) {
                my $new_attr = "GeneID=$gene_id;transcript_id=$tr_id";
                if ($attr =~ m/ID=([^;]+)/) {
                    $cur_rna_id = $1;
                    $cur_tr_id  = $tr_id;
                }
                $cur_rna_line = join("\t",
                    $chr,     $src,   'transcript',
                    $start,   $stop,  $score,
                    $lstrand, $frame, $new_attr);
            }
        }
    }
    if ($cur_rna_line and @exons) {
        flush_gff_data($cnt2ofh{ $tr_cnt++ % $opt_m },
            $cur_tr_id, $cur_rna_line, \@exons);
    }
    close $fh;
    foreach my $ofh (values %cnt2ofh) {
        close $ofh;
    }

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy("$local_out_dn/", "$odn/", 1);
    }

    exit;
}
elsif ($opt_T eq 'count') {

    #$0 -T count -o fn -c cfg -C cfg -n # -N nm [-b lst] gff_fn bam_fn[s]

    #No quality filtering for the moment.
    my $min_base_q = 0;
    my $min_map_q  = 0;

    my $suppress_ends = 0;
    if ($opt_s) {
        $suppress_ends = 1;
    }
    my @length_bins = split(/,\s*/, $opt_b);

    my $gff_fn = shift;
    my @bam_fns = @ARGV;
    my $s3_in  = 0;
    if ($gff_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    if ($bam_fns[0] =~ m/^S3:/i) {
        die "$count_usage\nbam file may not be S3 addressed.\n";
    }
    if (!-s $bam_fns[0]) {
        die "Bam file $bam_fns[0] does not exist.\n";
    }
    my $s3_out    = 0;
    my $local_ofn = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_ofn = $tmp_fn;
    }
    elsif ($opt_o =~ m/\//) {
        (my $odn = $opt_o) =~ s/\/[^\/]+$//;
        mkpath($odn);
    }

    #If in S3, localize the gff file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($gff_fn, $tmp_fn);
        $gff_fn = $tmp_fn;
    }

    open my $ofh, '>', $local_ofn
      or die "Unable to open file $local_ofn for writing ($!). Stopped";
    print {$ofh}
      "#Sample\tTranscriptID\tGeneID\tTranscriptLength\tLengthClass(<#)\t"
      . "MaxCount\tPosition\tCount\tScaledCount\n";

    #Read one transcript's worth of exons. Decide which positions to count and
    #then call mpileup for each of these positions.
    my $cur_xscript;
    my $cur_start;
    my $cur_stop;
    my $cur_gene;
    my $cur_strand;
    my $cur_chr;
    my @exons;
    open my $fh, '<', $gff_fn
      or die "Unable to open file $gff_fn for reading ($!). Stopped";

    while (my $line = <$fh>) {
        chomp $line;
        next if ($line =~ m/^#/);
        my ($chr, $src, $rec, $start, $stop, $score, $strand, $frame, $attr) =
          split(/\t/, $line);
        if ($rec eq 'transcript') {
            if ($cur_xscript) {
                count_transcript(
                    $opt_N,      $cur_xscript, $cur_gene, $min_map_q,
                    $min_base_q,    $cur_chr,  $cur_start,
                    $cur_stop,   $cur_strand,  \@exons,   $ofh,
                    $opt_n,      \@length_bins, @bam_fns
                );
                @exons = ();
            }
            if ($attr =~ m/transcript_id=([^;]+)/) {
                $cur_xscript = $1;
                $cur_start   = $start;
                $cur_stop    = $stop;
            }
            else {
                die
                  "Expected transcript ID in $attr from line $line. Stopped";
            }
            if ($attr =~ m/GeneID=([^;]+)/) {
                $cur_gene = $1;
            }
            else {
                die "Expected GeneID in $attr from line $line. Stopped";
            }
            $cur_strand = $strand;
            $cur_chr    = $chr;
        }
        elsif ($rec eq 'exon') {
            push @exons,
              {
                start => $start,
                stop  => $stop,
              };
        }
        else {
            die "Unexpected record type $rec in line $line. Stopped";
        }
    }
    if ($cur_xscript) {
        count_transcript(
            $opt_N,      $cur_xscript, $cur_gene, $min_map_q,
            $min_base_q, $cur_chr,  $cur_start,
            $cur_stop,   $cur_strand,  \@exons,   $ofh,
            $opt_n,      \@length_bins, @bam_fns
        );
    }
    close $fh;
    close $ofh;

    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_ofn, $opt_o);
    }
    exit;
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -c cfg -C cfg -n # in_fn
    #This input file is never on S3, though the component
    #files may be.
    my $in_fn = shift;

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }

    my $local_ofn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;
    }

    #First, localize all the input files if necessary.
    my @in_fns;
    open my $fh, '<', $in_fn
      or die "Unable to open file $in_fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        if ($line =~ m/S3:/i) {
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
            close $tmp_fh;
            general_copy($line, $tmp_fn);
            push @in_fns, $tmp_fn;
        }
        else {
            push @in_fns, $line;
        }
    }
    close $fh;

    #Read each of the input files twice. First to decide on the sizes of our
    #expression value bins and second to add the bin labels to each record and
    #concatenate them into a final report.
    my $num_points = 0;
    my %counts;
    my %seen;
    my $title_str;
    foreach my $fn (@in_fns) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!). Stopped";
        $title_str = <$fh>;
        while (my $line = <$fh>) {
            chomp $line;
            my @sp = split(/\t/, $line);

            #Skip transcripts below min_count (-m)
            next if ($sp[5] < $opt_m);
            my $key = "$sp[0]-$sp[1]";

      #We only need to see one record per transcript and sample to get the max
      #counts.
            next if ($seen{$key});
            $seen{$key} = 1;
            $counts{ $sp[5] }++;
            $num_points++;
        }
    }
    undef %seen;

    #Figure out where our boundaries should be to get $opt_n bins with an
    #equal number of data points in each bin.
    my $target = $num_points / ($opt_n + 1);
    my @class_boundaries;
    my $cur_count = 0;
    foreach my $max_count (sort { $a <=> $b } keys %counts) {
        $cur_count += $counts{$max_count};
        if ($cur_count >= $target) {
            push @class_boundaries, $max_count;
            $cur_count = 0;
        }
    }

    open my $ofh, '>', $local_ofn
      or die "Unable to open file $local_ofn for writing ($!). Stopped";
    chomp $title_str;
    my @titles = split(/\t/, $title_str);
    if ($titles[5] ne 'MaxCount') {
        die "Expected $titles[5] to be MaxCount. Stopped";
    }
    push @titles, 'ExpressionLevelBin';
    print {$ofh} join("\t", @titles), "\n";

    #Now read everything again, concatenate all into a single output file, and
    #add the expression bin column.
    foreach my $fn (@in_fns) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!). Stopped";
        $title_str = <$fh>;
        while (my $line = <$fh>) {
            chomp $line;
            my @sp = split(/\t/, $line);
            next if ($sp[5] < $opt_m);
            my $class_idx = 0;
            while ( $class_idx < $#class_boundaries
                and $sp[5] > $class_boundaries[$class_idx])
            {
                $class_idx++;
            }
            push @sp, $class_idx;
            print {$ofh} join("\t", @sp), "\n";
        }
        close $fh;
    }
    close $ofh;

    #move to final location
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!).\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }
    exit;
}
elsif ($opt_T eq 'sample_sum') {
    #-T sample_sum -o dn -c cfg -C cfg -a fn fn

    my $fn = shift;

    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }

    my %a2s;
    {
        my $fn = $opt_a;
        open my $fh, '<', $fn
            or die "Unable to open file $fn for reading ($!). Stopped";
        my $title_str = <$fh>;
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($asy, $smpl) = split(/\t/, $line);
            $a2s{$asy} = $smpl;
        }
        close $fh;
    }

    #Read and substitute sample name for assay name
    #sort by sample, transcript and position
    #read and sum counts across sample transcript and position.

    my ($tmp_fh, $tmp_fn) = tempfile(DIR => $local_dn, UNLINK => 1);
    close $tmp_fh;
    my $sort_cmd = "sort -T $local_dn -k 1,1 -k2,2 -k6,6n >$tmp_fn";

    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading ($!). Stopped";
    open my $ofh, "|$sort_cmd"
        or die "Unable to open cmd $sort_cmd for writing ($!). Stopped";

    my $title_str = <$fh>;
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my ($asy, @rest) = split(/\t/, $line);
        my $smpl = $a2s{$asy}||$asy;
        print {$ofh} join("\t", $smpl, @rest), "\n";
    }
    close $fh;

    open $ofh, '>', $opt_o
        or die "Unable to open file $opt_o for writing ($!). Stopped";
    print {$ofh} $title_str;
    my $cur_smpl;
    my $cur_trx;
    my %info;
    open $fh, '<', $tmp_fn
        or die "Unable to open file $tmp_fn for reading ($!). Stopped";

    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my ($smpl, $trx, $gene, $trx_len, $len_class, $max_cnt, $pos, $cnt,
            $scaled_cnt, $exp_bin) = split(/\t/, $line);
        if ($cur_smpl and ($smpl ne $cur_smpl or $trx ne $cur_trx)) {
            flush_sample_counts ($ofh, $cur_smpl, $cur_trx,\%info);
            %info = ();
        }
        $cur_smpl = $smpl;
        $cur_trx  = $trx;
        if (!%info) {
            %info = (
                gene => $gene,
                trx_len => $trx_len,
                len_class => $len_class,
                exp_bin   => $exp_bin,   #we're not going to try recalculate this fully
            );
        }
        $info{counts}{$pos} += $cnt;
        $info{exp_bin} = max($exp_bin, $info{exp_bin});
    }
    close $fh;
    if (%info) {
        flush_sample_counts ($ofh, $cur_smpl, $cur_trx,\%info);
    }
    close $ofh;

    exit;
}
elsif ($opt_T eq 'split_count') {
    #-T split_count -o dn -c cfg -C cfg -n # fn

    my $fn = shift;

    mkpath($opt_o);
    my @out_fhs;
    foreach my $i (1..$opt_n) {
        my $ofn = "$opt_o/split.$i";
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing ($!). Stopped";
        $out_fhs[$i-1] = $ofh;
    }

    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading ($!). Stopped";
    my $i = 0;
    my ($cur_smpl, $cur_xscript);
    my $cur_ofh = $out_fhs[0];
    while (my $line = <$fh>) {
        next if ($line =~ m/^#/);
        my ($smpl, $xscript) = split(/\t/, $line);
        if ($cur_smpl and ($cur_smpl ne $smpl or $cur_xscript ne $xscript)) {
            if (++$i == $opt_n) {
                $i = 0;
            }
            $cur_ofh = $out_fhs[$i];
        }
        $cur_smpl    = $smpl;
        $cur_xscript = $xscript;
        print {$cur_ofh} $line;
    }
    close $fh;
    foreach my $i (0..$#out_fhs) {
        close $out_fhs[$i];
    }
    exit;
}
elsif ($opt_T eq 'sort_counts') {
    #-T sort_counts -o fn -c cfg -C cfg # fn

    my $fn = shift;

    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }

    my $cmd = "sort -k2,2 -T $local_dn $fn>$opt_o";
    (system ($cmd) == 0)
       or die "Unable to execute $cmd ($!). Stopped";
    exit;
}
elsif ($opt_T eq 'slopes') {
    #-T slopes -o fn [-s] -c cfg -C cfg -m # fn

    my $fn = shift;
    $opt_m // $c_config{General}{min_counts} // 0;

    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }

    my $r_bin = "/usr/local/R/4.1.2/bin/R";
    #if (!$r_bin) {
     #   die "-c file must define [General]R_bin. Stopped";
    #}
    my $slope_r = $config{R}{slope_script};
    if (!$slope_r) {
        die "-c file must define [R]slope_script. Stopped";
    }
    if ($slope_r !~ m/^\//) {
        $slope_r = "$FindBin::Bin/$slope_r";
    }

    my $opt_str = '';
    if ($opt_s) {
        $opt_str = 1;
    }
    my $cmd = "$r_bin --slave --args $fn $opt_o $opt_m $opt_str <$slope_r";
    (system ($cmd) == 0)
       or die "Unable to execute $cmd ($!). Stopped";
    exit;
}
#elsif ($opt_T eq 'test_xscript') {
#    #$0 -T test_xscript -o fn -c cfg -C cfg [-s] fn
#
#    my $fn = shift;
#
#    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
#        my $odn = $1;
#        mkpath $odn;
#    }
#
#    my $r_bin = $config{Global}{R_bin};
#    if (!$r_bin) {
#        die "-c file must define [General]R_bin. Stopped";
#    }
#    my $slope_r = $config{R}{chi2_script};
#    if (!$slope_r) {
#        die "-c file must define [R]chi2_script. Stopped";
#    }
#    if ($slope_r !~ m/^\//) {
#        $slope_r = "$FindBin::Bin/$slope_r";
#    }
#
#    my $opt_str = '';
#    if ($opt_s) {
#        $opt_str = 1;
#    }
#    my $cmd = "$r_bin --slave --args $fn $opt_o $opt_str <$slope_r";
#    (system ($cmd) == 0)
#       or die "Unable to execute $cmd ($!). Stopped";
#    exit;
#}
elsif ($opt_T eq 'density') {
    #$0 -T density -o fn [-t] -c cfg -C cfg  fn

    my $fn = shift;
    if (!-s $fn) {
        warn "No input file provided for $0 -T density. May be empty dataset.";
        exit;
    }

    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }

    my $r_bin = $config{Global}{R_bin};
    if (!$r_bin) {
        die "-c file must define [General]R_bin. Stopped";
    }
    my $density_r = $config{R}{density_script};
    if (!$density_r) {
        die "-c file must define [R]density_script. Stopped";
    }
    if ($density_r !~ m/^\//) {
        $density_r = "$FindBin::Bin/$density_r";
    }

    my $mode = 's';
    if ($opt_t) {
        $mode = 't';
    }
    my $cmd = "$r_bin --slave --args $fn $opt_o $mode <$density_r";
    (system ($cmd) == 0)
       or die "Unable to execute $cmd ($!). Stopped";
    exit;
}
elsif ($opt_T eq 'reassort_counts') {
    #$0 -T reassort_counts -o dn -c cfg -C cfg  -n # dn

    my $in_dn = shift;
    mkpath ($opt_o); 

    my @out_fhs;
    foreach my $i (1..$opt_n) {
        my $ofn = "$opt_o/transcript_counts.$i";
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing ($!). Stopped";
        $out_fhs[$i-1] = $ofh;
    }

    #Inputs are already sorted by transcript ID, we merge them and
    #then split the results up so as not to separate data for a transcript

    #sample is in column 1 transcript in column 2
    my $sc = 1;
    my $sort_cmd = "sort -m -T $local_dn -k 2,2 $in_dn/*";
    open my $fh, "$sort_cmd|"
        or die "Unable to open $sort_cmd for reading ($!). Stopped";
    my $i = 0;
    my ($cur_id);
    my $cur_ofh = $out_fhs[0];
    while (my $line = <$fh>) {
        next if ($line =~ m/^sample\ttranscript/);
        my ($smpl, $xscript) = split(/\t/, $line);
        my $id = $xscript;
        if ($cur_id and $cur_id ne $id) {
            if (++$i == $opt_n) {
                $i = 0;
            }
            $cur_ofh = $out_fhs[$i];
        }
        $cur_id    = $id;
        print {$cur_ofh} $line;
    }
    close $fh;
    foreach my $i (0..$#out_fhs) {
        close $out_fhs[$i];
    }
    exit;
}
elsif ($opt_T eq 'reassort_slopes') {
    #$0 -T reassort_slopes -o dn [-t] -c cfg -C cfg  -n # dn

    my $in_dn = shift;
    mkpath ($opt_o); 

    my @out_fhs;
    foreach my $i (1..$opt_n) {
        my $ofn = "$opt_o/split.$i";
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing ($!). Stopped";
        $out_fhs[$i-1] = $ofh;
    }

    #Get the inputs sorted either by transcript id or by sample
    #and then split the results up so as not to separate data for a transcript
    #(or sample).

    #sample is in column 1 transcript in column 2
    my $sc = 1;
    if ($opt_t) {
        $sc = 2;
    }
    my $sort_cmd = "sort -T $local_dn -k $sc,$sc $in_dn/slope.*";
    open my $fh, "$sort_cmd|"
        or die "Unable to open $sort_cmd for reading ($!). Stopped";
    my $i = 0;
    my ($cur_id);
    my $cur_ofh = $out_fhs[0];
    while (my $line = <$fh>) {
        next if ($line =~ m/^sample\ttranscript/);
        my ($smpl, $xscript) = split(/\t/, $line);
        my $id = $smpl;
        if ($opt_t) {
            $id = $xscript;
        }
        if ($cur_id and $cur_id ne $id) {
            if (++$i == $opt_n) {
                $i = 0;
            }
            $cur_ofh = $out_fhs[$i];
        }
        $cur_id    = $id;
        print {$cur_ofh} $line;
    }
    close $fh;
    foreach my $i (0..$#out_fhs) {
        close $out_fhs[$i];
    }
    exit;
}
elsif ($opt_T eq 'final_density') {
    #$0 -T final_density -o fn -c cfg -C cfg  dn

    my $in_dn = shift;
    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }
    open my $ofh, '>', $opt_o
        or die "Unable to open file $opt_o for writing ($!). Stopped";

    my $heads = 0;
    foreach my $fn (glob("$in_dn/*")) {
        open my $fh, '<', $fn
            or die "Unable to open file $fn for reading ($!). Stopped";
        my $title_str = <$fh>;
        if (!$heads) {
            print {$ofh} $title_str;
            $heads = 1;
        }
        while (my $line = <$fh>) {
            print {$ofh} $line;
        }
        close $fh;
    }

}
elsif ($opt_T eq 'sample_report') {
    #$0 -T sample_report -o fn -c cfg -C cfg  fn

    my $fn = shift;
    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
        my $odn = $1;
        mkpath $odn;
    }
    open my $ofh, '>', $opt_o
        or die "Unable to open file $opt_o for writing ($!). Stopped";

    print {$ofh} "Assay\tMostCommonSlope\n";
    my ($cur_id, $cur_max_slope, $max_density);
    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading ($!). Stopped";
    my $title_str = <$fh>;
    while (my $line = <$fh>) {
        $line =~ s/\s+$//;
        my ($id, $slope, $density) = split(/\t/, $line);
        if ($cur_id and $id ne $cur_id) {
            print {$ofh} "$cur_id\t$cur_max_slope\n";
            undef $cur_max_slope;
            undef $max_density;
        }
        $cur_id = $id;
        if (!$max_density or $density > $max_density) {
            $cur_max_slope = $slope;
            $max_density = $density;
        }
    }
    if ($cur_id and $cur_max_slope) {
        print {$ofh} "$cur_id\t$cur_max_slope\n";
    }
    close $fh;
    close $ofh;
    exit;
}
#elsif ($opt_T eq 'final_test') {
#    #$0 -T final_test -o fn -c cfg -C cfg  dn
#
#    my $in_dn = shift;
#    if ($opt_o =~ m/(.*)\/[^\/]+$/) {
#        my $odn = $1;
#        mkpath $odn;
#    }
#    open my $ofh, '>', $opt_o
#        or die "Unable to open file $opt_o for writing ($!). Stopped";
#
#    my $heads = 0;
#    foreach my $fn (glob("$in_dn/*")) {
#        open my $fh, '<', $fn
#            or die "Unable to open file $fn for reading ($!). Stopped";
#        my $title_str = <$fh>;
#        if (!$heads) {
#            print {$ofh} $title_str;
#            $heads = 1;
#        }
#        while (my $line = <$fh>) {
#            print {$ofh} $line;
#        }
#        close $fh;
#    }
#    exit;
#}
else {
    die "Impossible to get here. Stopped";
}
exit;


sub flush_gff_data {
    my ($ofh, $tr_id, $rna_line, $ex_lref) = @_;

    print {$ofh} "$rna_line\n";
    foreach my $ex_line (@$ex_lref) {
        print {$ofh} "$ex_line\tParent=$tr_id\n";
    }
}

sub count_transcript {
    my (
        $smpl,       $tr_id,  $eg,      $min_map_q,
        $min_base_q, $chr,     $start,
        $stop,       $strand, $ex_lref, $ofh,
        $num_pos,    $lengths_lref, @bam_fns,
    ) = @_;

    my $tr_length = 0;
    my $num_ex;
    foreach my $ex (@$ex_lref) {
        $tr_length += $ex->{stop} - $ex->{start};
        $num_ex++;
    }

    #warn "num_exons= $num_ex\n";
    my $len_class = 0;
    while ( $len_class < $#{$lengths_lref}
        and $tr_length > $lengths_lref->[$len_class])
    {
        $len_class++;
    }

    ##Figure out which positions we want to look at in this transcript.
    #Note base_skip is non-integer
    #Note we want to sample from the middle of each segment, not the
    #beginning, so we start at an offset of $base_skip/2;
    my $base_skip = $tr_length / $num_pos;
    my @pos;
    my $cur_g_pos;

    #warn "Strand=$strand\n";
    if ($strand eq '+') {
        my $cur_exon = shift @$ex_lref;
        $cur_g_pos = $cur_exon->{start} + $base_skip / 2;
        while ($cur_exon and @pos < $num_pos) {
            while ($cur_exon and $cur_g_pos > $cur_exon->{stop}) {
                my $new_exon = shift @$ex_lref;
                if ($new_exon) {
                    $cur_g_pos =
                      $new_exon->{start} + ($cur_g_pos - $cur_exon->{stop});
                }
                $cur_exon = $new_exon;
            }

            if ($cur_exon) {
                push @pos, int($cur_g_pos);
            }
            $cur_g_pos += $base_skip;
        }
    }
    else {
        my @exons    = reverse @$ex_lref;
        my $cur_exon = shift @exons;
        $cur_g_pos = $cur_exon->{stop} - $base_skip / 2;
        while ($cur_exon and @pos < $num_pos) {
            while ($cur_exon and $cur_g_pos < $cur_exon->{start}) {
                my $new_exon = shift @exons;
                if ($new_exon) {
                    $cur_g_pos =
                      $new_exon->{stop} - ($cur_exon->{start} - $cur_g_pos);
                }
                $cur_exon = $new_exon;
            }

            if ($cur_exon) {
                push @pos, int($cur_g_pos);
            }

            $cur_g_pos -= $base_skip;
        }

        #We want pos ordered numerically
        @pos = reverse @pos;
    }

#warn "For tr $tr_id, length $tr_length. Num_pos = ", (scalar @pos), " AllPos= @pos\n";
    ##Now we know what positions we want to check
    #run mpileup for the whole transcript region and then check the positions
    #we are interested in.
    do_mpileup_count(
        $smpl,                       $tr_id,
        $eg,                         $tr_length,
        $lengths_lref->[$len_class], $num_pos,
        $min_map_q,                  $min_base_q,
        $chr, $start,                      $stop,
        $strand,                     \@pos,
        $ofh,                       
        @bam_fns,
    );
}

#get a single mpileup covering the entire transcript region and then just pay
#attention to the positions we want. Positions are ordered numerically by chr
#position. Sum over multiple bam files.
sub do_mpileup_count {
    my (
        $nm,      $tr_id,     $gene_id,    $tr_len,   $len_class,
        $num_pos, $min_map_q, $min_base_q, 
        $chr, $start,   $stop,      $strand,     $pos_lref, $ofh,
        @bam_fns,
    ) = @_;

    my $rgn = "$chr:$start-$stop";
    my @counts = (0) x (scalar @$pos_lref);

    foreach my $bam_fn (@bam_fns) {
        my @positions = @$pos_lref;
        my $cmd = "$sam_bin mpileup -A -B -d 50000  -r $rgn "
          . "-Q $min_base_q -q $min_map_q $bam_fn";

        #counts is indexed by 'logical position'. That is, position 0 is always
        #the 5' most position and position 99 is the 3' most position (if $num_pos
        #== 100).
        open my $fh, "$cmd|"
          or die "Unable to open $cmd for reading ($!). Stopped";
        my $log_pos = 0;
        if ($strand eq '-') {
            $log_pos = $num_pos - 1;
        }
        my $next_phys_pos = shift @positions;
     LINE:
        while (my $line = <$fh>) {
            my ($chr, $pos, $rbase, $depth, $bases, $bq) = split(/\t/, $line);
            if ($pos > $next_phys_pos) {
                $next_phys_pos = shift @positions;
                last LINE if (!$next_phys_pos);
                if ($strand eq '+') {
                    $log_pos++;
                }
                else {
                    $log_pos--;
                }
            }
            next LINE if ($pos < $next_phys_pos);

            #We have a position we care about. Record coverage info.
            $rbase = uc($rbase);

            #remove start and end read marks
            $bases =~ s/\^.//g;
            $bases =~ s/\$//g;

            #remove insertions and deletions
            $bases =~ s/\*//g;
            $bases =~ s/[-+]\d+//g;

            #remove start and end read marks
            $bases =~ s/\^.//g;
            $bases =~ s/\$//g;

            my $plus_cnt  = ($bases =~ tr/ACTGN.//d);
            my $minus_cnt = ($bases =~ tr/actgn,//d);
            my $total     = $plus_cnt + $minus_cnt;
            if ($total) {
                $counts[$log_pos] += $total;
            }
        }
        close $fh;
    }

    #if we have no coverage over the entire transcript we just suppress it.
    my $max_count = max(@counts);
    if ($max_count) {

        #Print out counts for each position of the transcript
        foreach my $pos (0 .. $#counts) {
            my $count = $counts[$pos] ||= 0;
            my $scaled_cnt = sprintf("%.2f", 100 * ($count / $max_count));
            print {$ofh} join("\t",
                $nm,     $tr_id,     $gene_id,
                $tr_len, $len_class, $max_count,
                $pos,    $count,     $scaled_cnt),
              "\n";

        }
    }
}

sub flush_sample_counts {
    my ($ofh, $smpl, $trx, $inf_href) = @_;

    my $max_cnt = max (values %{$inf_href->{counts}});
    my $sum_cnt = sum (values %{$inf_href->{counts}});
    foreach my $pos (sort keys %{$inf_href->{counts}}) {
        my $cnt =  $inf_href->{counts}{$pos};
        my $scaled_cnt = sprintf("%.2f",($cnt/$sum_cnt)*100);
        print {$ofh} join("\t", $smpl, $trx, $inf_href->{gene},
                                $inf_href->{trx_len}, $inf_href->{len_class},
                                $max_cnt, $pos, $cnt, $scaled_cnt,
                                $inf_href->{exp_bin}), "\n";
    }

}
