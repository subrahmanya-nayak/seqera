#!/bin/env perl
#===============================================================================
#
#         FILE:  run_oddity_counts.pl
#
#        USAGE:  ./run_oddity_counts.pl
#
#  DESCRIPTION:  Read a BAM file in the context of GFF based gene models and
#  report on oddities:
#       clusters of softclipped reads
#       Improperly-paired reads
#       inter-genic reads
#       reads that are split between multiple genes or genes and non-genes
#
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  01/6/15
#     REVISION:  ---
#     REVISION HISTORY:
#    0.20 James Scherschel 2024-02-01
#       --Added requirement for AWS_COSTCENTER env var
#    0.19 John Calley 9/14/23
#      --Added success checking to a move
#    0.18 John Calley 2/14/23
#      --Fixed another one
#    0.17 John Calley 2/14/23
#      --Fixed a now fatal warning in record_one_end_mapped
#    0.16 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.15 John Calley 11/10/21
#      --Die if the -g gff file doesn't exist. Formerly we were silently
#      failing to find anything but soft-clipped reads.
#      --Attempted to use MiniMap2 SA tags as equivalent to GSNAP XT tags.
#    0.14 John Calley 5/24/21
#      --Experimental addition of one_end_mapped as an aid to identifying
#      insertion sites
#    0.13 John Calley 9/8/20
#      --Have been meaning to add multimapped read clusters for a long time.
#      Finally getting around to it.
#    0.12 John Calley 12/19/19
#      --Fixed some more places that '.' could sneak into a job name.
#    0.11 John Calley 9/4/19
#      --DAGMan no longer allows '.' in job names.
#    0.10 John Calley 6/15/16
#      --Fixed a problem in setting up cleaning jobs that could lead to an
#      infinite loop.
#    0.09 John Calley 6/13/16
#      --Continued removing log_dn as it was causing problems under SGE.
#    0.08 John Calley 6/8/16
#      --To support SGE bridge ensured that every JOB has a DIR and defines
#      job_name
#      --Removed no longer needed log files
#      --Added reminder to run sub_edit if appropriate.
#    0.07 John Calley 3/9/16
#      --Switched to importing identify_aln_rgns from counting_utils.
#    0.06 John Calley 7/30/15
#      --Added a NOOP final task that depends on everything in this DAG. This
#      is helpful when we run this as a spliced dag because it means that
#      dependencies will only be on this single final node rather than on all
#      possible final nodes which can result in combinatorial explosion of
#      dependencies.
#    0.05 John Calley 6/29/15
#      --Changed to using std dagman variable JOB for submit files. Needed by
#      SGE bridge.
#    0.04 John Calley 2/19/15
#      --Moved transport.pm to ../lib.
#    0.03 John Calley 1/29/15
#      --Fixed several issues with gene identification. Overlapping genes were
#      not always correctly handled, and the gene id caching was not always
#      doing the right thing.
#      --There was a serious issue with adding splice distances in
#      identify_aln_rgns which meant that we were not correctly identifying
#      multi_gene_splices.
#      --Added paired reads that identify multiple genes (but are still
#      properly paired).
#    0.02 John Calley 1/14/15
#      --Removed die on make_path failure in lots of places because we had
#      rare failures when two processes race to create the directory.
#    0.01 John Calley 1/6/15
#      --Hacked out of bam2simple_conts v 0.38

####TODO Jan 30, 2015
# Move gene identity stuff from here and fusion_check into a module

use strict;
use warnings FATAL => 'all';

use Getopt::Std;
use List::Util qw(min max sum);
use File::Temp qw(tempfile);
use Config::Std;
use File::Copy qw(copy);
use File::Path qw(make_path remove_tree);
use Cwd qw(abs_path cwd);
use CDB_File;
use FindBin;
use lib "$FindBin::Bin/../lib";
use transport qw(general_copy);
use counting_utils qw(identify_aln_rgns);


my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my ($cache_misses, $cache_hits);
my $cache_size = 5;

my $DEBUG = 0;

our (
    $opt_T, $opt_o, $opt_c, $opt_C, $opt_N, $opt_g, $opt_f, $opt_P,
    $opt_m, $opt_w, $opt_l, $opt_q, $opt_M, $opt_K, $opt_x, $opt_n,
);
my $def_split_chunk = 50_000;

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep -o dn -c cfg -C cfg -N nm -n # -g gff [-f fn] [-P #] [-m] [-w dn] [-l dn] [-q] [-M #] [-K #] sample2bam_fn
       [-d #,#] [-h fn] [-R] [-K #] bam_fn
-o dn         --Path to directory which will contain counts for each BAM file.
                The name used will be based on the ID column of the input
                sample2bam file. Each file will be bgzipped and tabix indexed.
-c cfg        --Config file with compute configuration values.
-C cfg        --Config file with parameter values.
-N nm         --Path to location where dagman/condor files will be placed. End
                path is the name that will be used to identify the job.
                Temporary files used during the run will also be placed in
                this directory.
-n #          --Targetted number of MB to be analyzed in a 'chunk'. That is,
                for -n 50, we will attempt to split each BAM file into chunks
                of approximately 50MB in size. There's some guesswork involved
                in this.
                Required unless set in config file ([Split]mb_target)
-g gen_fn     --GFF3 gene model file. 
                Required unless set in -C config file.
[-f fn]       --sample2fq file that will be used to estimate BAM file size in
                the absence of BAM files. Must be used if the BAM files referenced in the
                sample2bam file do not yet exist.
[-P #]        --Priority for the job. Bigger is better.
[-m]          --Count multiply aligned reads (every time they appear). By
                default these are ignored.
[-M #]        --Min mapping quality. Not necessarily BAM map-quality if XQ
                quality is available.
                May be set in -C config file.
[-K #]        --Set -K 1 for basic cleanup. Delete all intermediate result files
                when the job completes.  Set -K2 for complete cleanup, delete
                all intermediate results (as above) but also delete all the
                stderr stdout and sub-task logs files. Note that we cannot
                delete the overall dagman log file since (I presume) this
                would confuse dagman.  We always delete empty stderr and
                stdout files.
                Set -K -1 for do no cleanup at all (including no cleanup of empty
                files and directories. This is necessary when executed as a spliced
                in DAG.

[-q]          --Suppress 'condor_submit_dag message'.
[-w dn]       --Working directory where temporary results will be placed. If
                not specified the directory referenced by -N will be used.
[-l dn]       --If specified, this will be the directory where the condor logs
                are stored. It is required by condor that this be local to
                the submit host (no NFS or S3). It defaults to [Global]log_dn in
                the config file.
bam_fn        --File mapping an ID to a BAM file (sample2bam.txt). The BAM files
                may not exist when this script is run. If they do not exist,
                -f must be specified to point to fastq files which will be
                used to estimate the BAM file size. 

prep will build a directory structure and set of files setting up a condor
dagman job to complete the entire job using the partial steps below.
Usually there is no need to know anything about the tasks below. Prep will set
this all up automatically.

Report counts of reads that are 'odd':
    clusters of soft-clipped reads
    improperly-paired reads
    reads that join multiple genes or a gene and a non-genic region
    clusters of reads in non-genic regions.
    multimapped reads

Cautions:
  Relies on xt_index files that make sense in the context of the GSNAP
  aligner.

  Bam_fn may not exist. If it does not exist, -n MB mechanism cannot
  be used.
END_USAGE

my $split_usage = <<"END_USAGE";
$0  -T split -o dn -n # [-M #] bam_fn
-o dn   --Directory to contain the results. We assume that this directory is
          unique for the input BAM file. Files in this directory will be named:
            split_1.sam.gz
            split_2.sam.gz
            ...
          Note: If the requested split is '1', a symlink to the original bam
          file is placed here. Note that this means that in this case we have
          .bam, not .sam.gz so following tasks must be able to deal with this.
-n #    --Number of files to split the incoming BAM into.
[-M #]  --Number of reads to place in each file at a time. Default is
          $def_split_chunk.

bam_fn  path to bam file

Split the bam file into the indicated number of 'chunks'.
END_USAGE

my $xt_index_usage = <<"END_USAGE";
$0  -T xt_index -o fn bam_fn
-o fn   Output file name for the XT/SA cdb index.

bam_fn  path to bam file

Generate a CDB index for each read containing an XT or SA tag that returns the
locations of all portions of the read.

If the CDB file already exists it will not be re-created.
END_USAGE

my $def_min_mapq = 20;
my $count_usage  = <<"END_USAGE";
$0 -T count  -o fn [-m] [-M #] -x xt_idx -g gen_gff bam_fn
-o fn         --Output file. Required.
-g gen_fn     --GFF3 gene model file. Currently assumed to be an NCBI GFF3 file
                (with seq_ids renamed to chr). Must be tabix indexed.
-x fn        --xt_index cdb file. Currently required.
[-m]          --Count multiply aligned reads (every time they appear). By
                default these are ignored.
[-M #]        --Alignments with mapping quality less than this
                will be discarded. Default is $def_min_mapq.
                If possible we do NOT just use the standard mapping quality
                for this as it goes low very fast for multiply aligned reads,
                even with very good alignments. We use the XQ tag if it exists
                and fall back on standard map quality if there is no XQ.
[-q]          --quiet. Suppress informational data to stderr. Only true
                warnings will be printed.

bam_fn        --input RNAseq genomic alignment file
                BAM or SAM file (optionally gzipped)
                Input type is determined by extension:
                  .bam
                  .sam
                  .sam.gz


Go through the alignment file and identify anomalous reads in the following
classes:
      -gene fusions (ends in different genes or xt reads than span different
                     genes, etc)
      -clusters of soft-clipped reads
      -improperly paired reads that may be indicative of genomic structural
       variants.
      -clusters of intergenic reads
      -multi-mapped reads
      -paired-reads where only one end maps
There is no filtering on cluster counts at this step since we do not have 
complete information. This filtering is done during the merging.
#Results will be sorted by genomic location to facilitate merging.
END_USAGE

my $merge_counts_usage = <<"END_USAGE";
-T merge_counts -o fn -C cfg_fn dn
-o fn        --Final results file

dn           --Directory containing counts for subsets of the input BAM reads

Read all the files in the input directory, combine counts for the same
entities and print them to the final file with complete data for an input BAM.
Filtering specified by the config is done here since we now have complete
information.
Results will be sorted by genomic location, bgzipped and tabix indexed. If the
output file name does not end in .gz, this will be added.
END_USAGE

my $cleanup_usage = <<"END_USAGE";
-T cleanup dn [dn] [...]

dn [dn]      --A set of directories to be removed.
END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman task to accomplish the entire workflow.
    split            --Split the input BAM file into the indicated number of
                       gzipped SAM files.
    xt_index         --Create an index into XT or SA reads for a BAM file (if
                       needed)
    count            --Generate counts of 'oddities' for a piece of a BAM file
    merge_counts     --Produce a single combined counts file for a sample.
    cleanup          --Delete non-final data.

For detail on an individual subtask:
 $0 -T <task>
END_USAGE

if (!getopts('T:o:c:C:N:n:g:P:mw:l:qM:K:x:f:') and $#ARGV != 0) {
    die $usage;
}

if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}

my $cur_priority = $opt_P || 0;

#Read the required config files.
#Note that command line parameters always trump the config file values.
my %config;
if ($opt_c) {
    read_config($opt_c, %config);
}
my %c_config;
if ($opt_C) {
    read_config($opt_C, %c_config);
}

$opt_M //= $c_config{Requirements}{min_mapq} // $def_min_mapq;
$opt_g ||= $c_config{Genes}{gene_gff};

#config
my $mb_split_target = $opt_n || $c_config{Split}{mb_target};
my $read_chunk        = $c_config{Split}{read_chunk}               || 100_000;
my $min_soft_clip     = $c_config{Requirements}{min_soft_clip}     || 10;
my $min_non_soft_clip = $c_config{Requirements}{min_non_soft_clip} || 20;
my $min_soft_clip_cnts = $c_config{Requirements}{min_soft_clip_cnts} || 5;
my $soft_clip_slop     = $c_config{Requirements}{soft_clip_slop}     || 10;

my $min_improper_pair_cnts =
  $c_config{Requirements}{min_improper_pair_cnts} || 1;
my $improper_pair_locality =
  $c_config{Requirements}{improper_pair_locality} || 100_000;

my $min_multimap_cnts = $c_config{Requirements}{min_multimap_cnts} || 50;
my $multimap_slop     = $c_config{Requirements}{multimap_slop}     || 10;

my $min_one_end_mapped_cnts = $c_config{Requirements}{min_one_end_mapped_cnts} || 20;
my $one_end_mapped_slop     = $c_config{Requirements}{one_end_mapped_slop}     || 50;

my $min_multi_gene_pair_cnts =
  $c_config{Requirements}{min_multi_gene_pair_cnts} || 1;
my $multi_gene_pair_locality =
  $c_config{Requirements}{multi_gene_pair_locality} || 100_000;

my $min_xt_cnts = $c_config{Requirements}{min_xt_cnts} || 1;
my $xt_locality = $c_config{Requirements}{xt_locality} || 100_000;

my $min_multi_splice_cnts =
  $c_config{Requirements}{min_multi_splice_cnts} || 1;
my $multi_splice_locality =
  $c_config{Requirements}{multi_splice_locality} || 100_000;

my $min_intergenic_cnts = $c_config{Requirements}{min_intergenic_cnts} || 25;
my $intergenic_slop     = $c_config{Requirements}{intergenic_slop}     || 300;

#local_config
my $local_dn = $config{Global}{local_dn};
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR} || $local_dn;
$opt_l ||= $config{Global}{log_dn};
my $sam_bin     = $config{Global}{sam_bin};
my $tabix_bin   = $config{Global}{tabix_bin};
my $bgzip_bin   = $config{Global}{bgzip_bin};
my $dat_bin     = $config{Global}{dat_bin} || '';
my $cdbmake_bin = $config{Global}{cdbmake_bin} || '';

if ($opt_T eq 'prep') {

#-T prep -o dn -c cfg -C cfg -N nm -n # -g gff [-f fn] [-P #] [-m] [-w dn] [-l dn] [-q] [-M #] [-K #] sample2bam_fn
    if (!$opt_o or !$opt_N or $#ARGV != 0) {
        die "$prep_usage\n prep is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'split') {

    #-T split -o dn -n # [-M #] bam_fn

    if (!$opt_o or !$opt_n or $#ARGV != 0) {
        die "$split_usage\n split is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'xt_index') {

    #-T xt_index -o fn bam_fn

    if (!$opt_o or $#ARGV != 0) {
        die "$xt_index_usage\n xt_index is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'count') {

    #-T count  -o fn [-m] [-M #] -x xt_idx -g gen_gff bam_fn
    if (!$opt_o or !$opt_x or !$opt_g or $#ARGV != 0) {
        die "$count_usage\n count is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'merge_counts') {

    #-T merge_counts -o fn  dn

    #-o fn dn [dn]
    if (!$opt_o or $#ARGV != 0) {
        die
"$merge_counts_usage\n merge_counts is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'cleanup') {
    if (!@ARGV) {
        die "$cleanup_usage\n";
    }
}
else {
    die "$usage\nUnexpected -T $opt_T\n";
}

if (!$opt_c and $opt_T ne 'cleanup') {
    die "$usage\n\n-c is required.\n";
}
if (!$opt_C and $opt_T ne 'cleanup') {
    die "$usage\n\n-C is required.\n";
}
if (!$cdbmake_bin) {
    die "[Global]cdbmake_bin must be defined in $opt_c\n";
}
if (!$dat_bin) {
    die "[Global]dat_bin must be defined in $opt_c\n";
}

if ($opt_T eq 'prep') {

#-T prep -o dn -c cfg -C cfg -N nm -n # -g gff [-f fn] [-P #] [-m] [-w dn] [-l dn] [-q] [-M #] [-K #] sample2bam_fn

    $opt_c = abs_path($opt_c);
    $opt_C = abs_path($opt_C);
    if (-s $opt_g) {
        $opt_g = abs_path($opt_g);
    } else {
        die "No gff at $opt_g. Stopped";
    }

    #can't use abs_path on a non-existent file
    if ($opt_o !~ m/^\//) {
        $opt_o = cwd() . "/$opt_o";
    }
    my $smpl2bam_fn = shift;

    my %info;

    #Read in bam file locations. If they exist, add their sizes
    my $have_all_sizes = 1;
    my %all_assays;
    {
        open my $fh, '<', $smpl2bam_fn
          or die "Unable to open file $smpl2bam_fn for reading ($!). Stopped";
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($asy, $bam) = split(/\t/, $line);

            #Note that $bam must be a full path.
            $info{bam}{$asy} = $bam;
            $all_assays{$asy} = 1;
            if (my $size = -s $bam) {
                $info{input_size}{$asy} = $size;
            }
            else {
                $have_all_sizes = 0;
            }
        }
        close $fh;
    }

    #If we don't have all sizes we must have fastq files from which to
    #estimate sizes. To a first approximation, a bam file is the same size as
    #the input fastq file(s).
    if (!$have_all_sizes) {
        if (!$opt_f or !-s $opt_f) {
            die
              "$prep_usage\nNot all BAM files exist, so -f must be provided "
              . "to allow size estimates based on fastq file size.\n";
        }
        open my $fh, '<', $opt_f
          or die "Unable to open file $opt_f for reading ($!). Stopped";
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($asy, $fn1, $fn2) = split(/\t/, $line);
            my $size = -s $fn1;
            if ($fn2) {
                $size *= 2;
            }
            $info{input_size}{$asy} = $size;
        }
        close $fh;

        #No do we have a size for every assay?
        my @missing;
        foreach my $asy (keys %all_assays) {
            if (!$info{input_size}{$asy}) {
                push @missing, $asy;
            }
        }
        if (@missing) {
            die
"No fastq or bam available for the following assays: @missing\n";
        }
    }

    my ($log_dn, $work_dn, $job_nm, $data_work_dn);
    if ($opt_N =~ m{(.*?)/?([^/]+)$}) {
        $work_dn = $1 || cwd();
        $job_nm = $2;
        if (!$job_nm) {
            die "-N must end in a job_name (after an optional path).\n";
        }
        $work_dn .= "/$job_nm";
    }
    else {
        die "Unable to parse output path and job_name out of $opt_N.\n";
    }
    if ($opt_w) {
        $work_dn = $opt_w;
    }
    make_path($work_dn);
    $work_dn = abs_path($work_dn);

    if ($opt_l) {

        #Note that -l is set by config if not specified on command line.
        $log_dn = "$opt_l/$job_nm";
    }
    else {
        $log_dn = $work_dn;
    }
    $log_dn = "$log_dn/$job_nm";
    make_path($log_dn);

    $data_work_dn = $work_dn;

    my %to_clean;

#For pristine we can just delete both of these directories (which may be identical)
    $to_clean{pristine}{$work_dn}      = 1;
    $to_clean{pristine}{$data_work_dn} = 1;

    #Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!).  Stopped";

    #Set up split tasks
    my $split_dn = "$data_work_dn/split";
    $to_clean{clean}{$split_dn} = 1;
    my $log_split_dn = "$work_dn/split.dir";
    $to_clean{clean_if_empty}{$log_split_dn} = 1;
    make_path($split_dn, $log_split_dn);
    my $split_sub_fn = "$work_dn/split.submit";
    my $task         = 1;

    #$0  -T split -o dn -n # [-M #] bam_fn
    foreach my $asy (keys %all_assays) {
        my $job = "bam_split_$asy";
        $job =~ s/\./_/g;
        my $odn = "$split_dn/$asy";

        #We split such that each sub_bam is approximately -n megabytes in
        #size.
        my $num_split =
          int($info{input_size}{$asy} / ($mb_split_target * 1_000_000));
        if (!$num_split) {
            $num_split = 1;
        }
        $info{num_split}{$asy} = $num_split;
        $info{split_dn}{$asy}  = $odn;
        $info{split_job}{$asy} = $job;
        print {$dfh} "JOB $job $split_sub_fn DIR $log_split_dn\n"
          . "VARS $job job_name=\"$job\" bam=\"$info{bam}{$asy}\" odn=\"$odn\" "
          . "num_split=\"$num_split\"\n";
        print {$dfh} "RETRY $job 2\n";
    }

    #Create split submit file
    open my $split_fh, '>', $split_sub_fn
      or die "Unable to open $split_sub_fn for writing ($!). Stopped";
    print {$split_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
#error and output must be accessible to exesplitte host (NFS OK)
error     =  $log_split_dn/error.\$(job_name)
output    =  $log_split_dn/out.\$(job_name)
executable = $abs_bin
$config{condor}{split_submit}
priority = $cur_priority

arguments = -T split -q -o \$(odn) -c $opt_c -C $opt_C -n \$(num_split) -M $read_chunk \$(bam)
queue
END_SUBMIT
    close $split_fh;
    chmod 0755, $split_sub_fn;

    #Set up individual xt_index jobs

    my $data_xt_index_dn = "$data_work_dn/xt_index";
    $to_clean{clean}{$data_xt_index_dn} = 1;
    make_path($data_xt_index_dn);
    my $io_xt_index_dn = "$work_dn/xt_index.dir";
    $to_clean{clean_if_empty}{$io_xt_index_dn} = 1;
    make_path($io_xt_index_dn);
    my $log_xt_index_dn = "$work_dn/xt_index.dir";
    make_path($log_xt_index_dn);
    my $xt_index_sub_fn = "$work_dn/xt_index.submit";

    foreach my $asy (keys %all_assays) {
        my $job_nm = "xt_index_${asy}";
        $job_nm =~ s/\./_/g;
        $info{xt_index_job}{$asy} = $job_nm;
        my $bam_fn = $info{bam}{$asy};
        (my $ofn = $bam_fn) =~ s/\.bam$/.xt_index.cdb/;
        if ($ofn eq $bam_fn) {
            die "Incoming bam file $bam_fn must end in '.bam'. Stopped";
        }
        $info{xt_index}{$asy} = $ofn;
        print {$dfh} "JOB $job_nm $xt_index_sub_fn DIR $io_xt_index_dn\n";
        print {$dfh} "VARS $job_nm job_name=\"$job_nm\" in=\"$bam_fn\" "
          . "out=\"$ofn\"\n";
    }

    open my $xsfh, '>', $xt_index_sub_fn
      or die "Unable to open file $xt_index_sub_fn for writing ($!). Stopped";

    print {$xsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_xt_index_dn/error.\$(job_name)
output    =  $io_xt_index_dn/\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{xt_index_submit}
arguments =  -T xt_index -o \$(out) -c $opt_c -C $opt_C  \$(in) 
queue
END_SUBMIT
    close $xsfh;

    #Set up a count job for each split result.
    #-T count  -o fn [-m] [-M #] -x xt_idx -g gen_gff bam_fn

    my $data_count_dn = "$data_work_dn/count";
    $to_clean{clean}{$data_count_dn} = 1;
    if (!-d $data_count_dn) {
        make_path($data_count_dn);
    }
    my $io_count_dn = "$work_dn/count.dir";
    $to_clean{clean_if_empty}{$io_count_dn} = 1;
    if (!-d $io_count_dn) {
        make_path($io_count_dn);
    }
    my $log_count_dn = "$work_dn/count.dir";
    if (!-d $log_count_dn) {
        make_path($log_count_dn);
    }

    my $count_sub_fn = "$work_dn/count.submit";

    foreach my $asy (keys %all_assays) {
        my $odn = "$data_count_dn/$asy";
        $info{count_dn}{$asy} = $odn;
        foreach my $split (1 .. $info{num_split}{$asy}) {
            my $job_nm = "odd_count_${asy}_${split}";
            $job_nm =~ s/\./_/g;
            $info{count_jobs}{$asy}{$job_nm} = 1;
            my $in_dn = $info{split_dn}{$asy};
            my $in_fn = "$in_dn/split_${split}.sam.gz";
            my $ofn   = "$odn/count.$split";
            print {$dfh} "JOB $job_nm $count_sub_fn DIR $io_count_dn\n";
            print {$dfh} "VARS $job_nm job_name=\"$job_nm\" in=\"$in_fn\" "
              . "out=\"$ofn\" xt_idx = \"$info{xt_index}{$asy}\"\n";
            print {$dfh} "Parent $info{split_job}{$asy} Child $job_nm\n";
            print {$dfh} "Parent $info{xt_index_job}{$asy} Child $job_nm\n";
        }
    }

    open my $csfh, '>', $count_sub_fn
      or die "Unable to open file $count_sub_fn for writing ($!). Stopped";

    my $opt_arg = '';
    if ($opt_m) {
        $opt_arg = '-m';
    }
    print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_count_dn/error.\$(job_name)
output    =  $io_count_dn/\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{count_submit}
arguments =  -T count $opt_arg -o \$(out) -c $opt_c -C $opt_C -M $opt_M -x \$(xt_idx) -g $opt_g \$(in) 
queue
END_SUBMIT
    close $csfh;

    #Set up a merge_counts job for each assay
    #-T merge_counts -o fn -C cfg_fn dn

    my $data_merge_counts_dn = "$data_work_dn/merge_counts";
    $to_clean{clean}{$data_merge_counts_dn} = 1;
    make_path($data_merge_counts_dn);
    my $io_merge_counts_dn = "$work_dn/merge_counts.dir";
    $to_clean{clean_if_empty}{$io_merge_counts_dn} = 1;
    make_path($io_merge_counts_dn);
    my $log_merge_counts_dn = "$work_dn/merge_counts.dir";
    make_path($log_merge_counts_dn);
    my $merge_counts_sub_fn = "$work_dn/merge_counts.submit";

    my @merge_jobs;
    foreach my $asy (keys %all_assays) {
        my $ofn    = "$opt_o/${asy}.txt";
        my $idn    = $info{count_dn}{$asy};
        my $job_nm = "merge_odd_counts_${asy}";
        $job_nm =~ s/\./_/g;
        push @merge_jobs, $job_nm;
        $info{merge_counts_job}{$asy} = $job_nm;
        print {$dfh}
          "JOB $job_nm $merge_counts_sub_fn DIR $io_merge_counts_dn\n";
        print {$dfh} "VARS $job_nm job_name=\"$job_nm\" in=\"$idn\" "
          . "out=\"$ofn\" \n";
        foreach my $cnt_job (keys %{ $info{count_jobs}{$asy} }) {
            print {$dfh} "Parent $cnt_job Child $job_nm\n";
        }
    }

    open my $msfh, '>', $merge_counts_sub_fn
      or die
      "Unable to open file $merge_counts_sub_fn for writing ($!). Stopped";

    print {$msfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_merge_counts_dn/error.\$(job_name)
output    =  $io_merge_counts_dn/\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{merge_counts_submit}
arguments =  -T merge_counts -o \$(out) -c $opt_c -C $opt_C \$(in) 
queue
END_SUBMIT
    close $msfh;

    my @final_jobs = @merge_jobs;

  #Unfortunately, multiple executables is (according to the 7.6 condor manual)
  #not guaranteed to work. Therefore we can't just interleave an executable of
  #s3cmd (to delete s3 based files) with an executable of 'rm' for file system
  #based files. For this reason, we (possibly) create two different submit
  #files, one to delete s3 based files and another to delete filesystem based
  #files.
    my $log_clean_dn = "$work_dn/clean.dir";
    make_path($log_clean_dn);
    if (!$opt_K or $opt_K != -1) {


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
            push @final_jobs, $clean_jn;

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

    if ($opt_K and !$opt_K == -1) {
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

        if (@s3_to_delete) {
            die "Not currently supporting S3 based inputs. Stopped";
            my $clean_jn     = 's3clean';
            my $clean_sub_fn = "$work_dn/s3clean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $job (@final_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }
            push @final_jobs, $clean_jn;

            open my $csfh, '>', $clean_sub_fn
              or die
              "Unable to open file $clean_sub_fn for writing ($!). Stopped";

            print {$csfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
executable = #s3cmd_bin
priority = $cur_priority
notification = never
END_SUBMIT
            foreach my $fn (@s3_to_delete) {

                #print {$csfh}
                #     "arguments  = -c $s3cmd_cfg --recursive del $fn\n"
                #  . "queue\n";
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
            push @final_jobs, $clean_jn;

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



    #We add a final, NOOP job that depends on all final_jobs. This is so that
    #if we include this DAG within another DAG which has dependencies on this
    #DAG, all the generated dependencies will be on this single, final JOB
    #rather than on all final jobs which can lead to combinatorial explosion
    #and long dag parsing times.
    my $final_jn     = 'final_noop';
    my $final_sub_fn = "$work_dn/final_noop.submit";

    print {$dfh} "JOB $final_jn $final_sub_fn NOOP\n";
    foreach my $job (@final_jobs) {
        print {$dfh} "Parent $job Child $final_jn\n";
    }

    open my $fsfh, '>', $final_sub_fn
      or die "Unable to open file $final_sub_fn for writing ($!). Stopped";

            print {$fsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
executable = 
priority = $cur_priority
notification = never
END_SUBMIT
    close $fsfh;

    close $dfh;

    if (!$opt_q) {
        (my $dag_dn = $dag_fn) =~ s/\/[^\/]*$//;
        warn "#If running on GridEngine, Process by running:\n"
            . "$bin_root/../util/condor/sub_edit.py -c $ENV{AWS_COSTCENTER} -D -S -d $dag_dn\n";
        warn "#Type the following to run the job:\n";
        warn "condor_submit_dag -notification never $dag_fn\n";
    }

}

elsif ($opt_T eq 'split') {

#-T split -q -o \$(odn) -c $opt_c -C $opt_C -n \$(num_split) -M $read_chunk \$(bam)
    my $chunk_size = $opt_M || $read_chunk;
    my $bam_fn = shift;

    my $odn = $opt_o;
    if (!-d $odn) {
        make_path($odn);
    }

    #If we are asked to split once, we just insert a symlink to the original
    #bam file.
    if ($opt_n < 2) {
        (my $new_fn = $bam_fn) =~ s/.*\///;
        $new_fn = "$odn/$new_fn";
        symlink($bam_fn, $new_fn);
    }

    #Open the BAM file and enough file handles to split things up and send
    #chunk_size reads at a pop to each file until we're done.
    my @handles;
    foreach my $i (1 .. $opt_n) {
        my $ofn = "$odn/split_${i}.sam.gz";
        open my $ofh, "|gzip -c > $ofn"
          or die "Unable to open $ofn for writing with gzip ($!). Stopped";
        push @handles, $ofh;
    }
    open my $fh, "$sam_bin view $bam_fn|"
      or die
      "Unable to open file $bam_fn for reading with $sam_bin($!). Stopped";
    my $fn_cnt = 0;
  INPUT:
    while (1) {
        my $line_cnt = 0;
        my $ofh      = $handles[ $fn_cnt++ ];
        $fn_cnt = 0 if ($fn_cnt > $#handles);
        while (++$line_cnt < $chunk_size) {
            my $line = <$fh>;
            if ($line) {
                print {$ofh} $line;
            }
            else {
                last INPUT;
            }
        }
    }
    close $fh
      or die "Unable to close filehandle for $bam_fn ($!). Stopped";
    foreach my $ofh (@handles) {
        close $ofh
          or die "Unable to close file handle for split file in $odn ($!). "
          . " Stopped";
    }
    exit;
}
elsif ($opt_T eq 'xt_index') {

    #$0  -T xt_index -o fn bam_fn

    my $in_bam = shift;
    my $s3_in  = 0;
    if ($in_bam =~ m/S3:/i) {
        $s3_in = 1;
    }

    my $local_bam = $in_bam;
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_bam, $tmp_fn);
        $local_bam = $tmp_fn;
    }
    if (!-s $local_bam) {
        die "No bam file exists at $local_bam ($in_bam)\n";
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }

    my $local_ofn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            make_path($odn);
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

    #Actual compute goes here
    #If we're not S3 based we can check easily, check if the output file
    #already exists. If it does, and if the xt_indx is newer than the bam
    #file, we will skip the computation.
    if ($local_ofn eq $opt_o and -s $opt_o) {
        if (-M $local_ofn < -M $local_bam) {
            exit;
        }
    }
    my %rd2loc;
    open my $fh, "$sam_bin view $local_bam|"
      or die
      "Unable to open $local_bam for reading with $sam_bin ($!). Stopped";
    while (my $line = <$fh>) {
        if ($line =~ m/XT:/ or $line =~ m/SA:Z:/) {

            #update xt index
            my (
                $rd, $flg, $ref,  $pos, $mq,   $cig,
                $rn, $pn,  $tlen, $seq, $qual, @attr
            ) = split(/\t/, $line);
            if ("@attr" =~ m/XT:/ or $line =~ m/SA:Z:/) {
                my $rd_num = 1;
                if ($flg & 0x80) {
                    $rd_num = 2;
                }
                my $loc = "$ref:$pos";
                my $key = "$rd/$rd_num";
                $rd2loc{$key}{$loc} = 1;
            }
        }
    }
    close $fh
      or die
      "Unable to close reading of $local_bam with samtools. ($!). Stopped";

    #Create the xt index
    my $tmp_fn = "$local_ofn.tmp.$$";
    open my $cfh, "|$dat_bin|$cdbmake_bin $local_ofn $tmp_fn"
      or die "Unable to open cdbmake pipe ($!). Stopped";
    while (my ($key, $rec) = each %rd2loc) {
        my @locs = keys %$rec;
        print {$cfh} join("\t", $key, @locs), "\n";
    }
    close $cfh
      or die "Unable to close cdmake pipe ($!). Stopped";

    #move to final location
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!)\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }
    exit;

}
elsif ($opt_T eq 'count') {

#-T count -o \$(out) [-m] -c $opt_c -C $opt_C [-M #] -x \$(xt_idx) -g $opt_g \$(in)

    my $bam = shift;
    my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
    if (!-d $odn) {
        make_path($odn);
    }

    read_gene_info($opt_g);

    my %xt_rd2loc;
    tie %xt_rd2loc, 'CDB_File', $opt_x
      or die "Unable to tie with CDB_File to $opt_x ($!). Stopped";

    my $fh;
    if ($bam =~ m/\.bam$/) {
        open $fh, "$sam_bin view $bam|"
          or die "Unable to open file $bam with samtools($!). Stopped";
    }
    elsif ($bam =~ m/\.sam$/) {
        open $fh, '<', $bam
          or die "Unable to open file $bam for reading($!). Stopped";
    }
    elsif ($bam =~ m/\.sam\.gz$/) {
        open $fh, "zcat $bam|"
          or die
          "Unable to open file $bam for reading with gzip($!). Stopped";
    }

    open my $ofh, "|sort -T $local_tmp -k1,1 -k2,2n -k3,3n >$opt_o"
      or die "Unable to open file ${opt_o} for writing ($!). Stopped";
    print {$ofh}
      "Chr\tStart\tStop\tEventType\tSubtype\tGene\tOtherGene\tReadCount\n";
    my %stats;

  LINE:
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my (
            $rd_nm, $flg, $chr, $pos, $bam_mq, $cigar,
            $rn,    $pn,  $tl,  $seq, $q,      @tags
        ) = split(/\t/, $line);

        #ignore unaligned reads
        next if ($flg & 0x4);
        my %tag2value;
        foreach my $tag (@tags) {
            my ($nm, $type, $value) = split(/:/, $tag);
            $tag2value{$nm} = $value;
        }
        $tag2value{XO} ||= '';

        my $num_alignments = $tag2value{NH}||0;
        if ($num_alignments > 1) {
            record_multi_mapped($ofh, \%stats, $num_alignments, $min_multimap_cnts,
                $multimap_slop, $chr, $pos);
            #Ignore multiply mapped reads for subsequent analyses (in the absence of -m)
            if (!$opt_m) {
                next LINE if ($num_alignments > 1);
            }
        }
        if ($rn eq '=') {
            $rn = $chr;
        }

        if ($flg & 0x1 and $flg & 0x8) {
            #Read is paired and the mate doesn't map. We already know that
            #this read is mapped if we got this far.
            record_one_end_mapped($ofh, \%stats, 'one', $min_one_end_mapped_cnts,
                $one_end_mapped_slop, $chr, $pos);
        }

        #Ignore reads with mapping quality < $opt_M (derived from XQ if
        #available, otherwise from $mq)
        if ($opt_M) {
            my $mq = $tag2value{XQ} || $bam_mq;
            next LINE if ($mq < $opt_M);
        }

    #Identify the set of genomic regions covered by this read alignment. There
    #may be several due to intron skips (N). We don't separate into multiple
    #regions based on simple insertions or deletions.
        my @rgns = identify_aln_rgns($chr, $pos, $cigar, $seq);
        my @rgn_identities = lookup_rgn_identities(\@rgns, 0, $opt_n);

    #We can connect to another region in two different ways:
    #    1) via an XT read
    #    2) via the other end of a read pair.
    #For both of these, all we know from this end is the single location where
    #the alignment starts. We don't have access to the alignment itself with
    # length and intron skip information. We can still get two regions,
    # however, because we can have an XT and and a paired read.
        my $xt_identity;
        #MiniMap2 SA tags are very similar to Gsnap XT tags, we're going to
        #pretend they're identical for now.
        if ($tag2value{XT} or $tag2value{SA}) {

            #Add read number to the name (for XT lookup)
            my $rd_num = 1;
            if ($flg & 0x80) {
                $rd_num = 2;
            }
            $rd_nm = "$rd_nm/$rd_num";

        #Tom Wu has just added XT splice location information to the XT tag,
        #but for the moment we don't have any BAM's processed by this version
        #of gsnap, so we're using a cdb index to connect XT locations. Need to
        #take advantage of the information in the tag once it's there.
            my $loc_str = $xt_rd2loc{$rd_nm} || '';
            my @locs = split(/\t/, $loc_str);
            if (scalar @locs == 2) {

                #We ignore XT's with more than 2 locations as too complicated
                my $other_loc = $locs[0];
                if ($other_loc eq "$chr:$pos") {
                    $other_loc = $locs[1];
                }
                if ($other_loc =~ m/^([^:]+):(\d+)$/) {
                    $xt_identity =
                      (lookup_rgn_identities([ [ $1, $2, $2 ] ], 1, $opt_n))
                      [0];
                }
                else {
                    die
"malformed XT read location $other_loc in $opt_x for $rd_nm. Stopped";
                }
                record_xt($ofh, \%stats, ($tag2value{XO}||'none'), 1, $xt_locality,
                    $chr, $pos, \@rgn_identities, $xt_identity);
            }
        }

        #if next read exists and is mapped, get the identity of its location
        my $other_pair_identity;
        if (not($flg & 0x8) and $flg & 0x1) {
            $other_pair_identity =
              (lookup_rgn_identities([ [ $rn, $pn, $pn ] ], 1, $opt_n))[0];
        }

#Look for 'significant' simple soft-clipping (would be better to require high base quality...)
        if ($cigar =~ m/(\d+)[=M](\d+)S$/) {

            #softclip at the end of a cigar string
            my $match_len = $1;
            my $clip_len  = $2;
            if (    ($clip_len >= $min_soft_clip)
                and ($match_len >= $min_non_soft_clip))
            {
                my $loc         = $pos + $match_len;
                my $clipped_seq = substr($seq, $match_len - 1);
                my $matched_seq = substr($seq, 0, $match_len);
                record_soft_clip($ofh, \%stats, 'trailing', 1,
                    $soft_clip_slop, $chr, $loc, $rgn_identities[-1]);
            }
        }
        if ($cigar =~ m/^(\d+)S(\d+)[M=]/) {

            #softclip at the beginning of a cigar string
            my $clip_len  = $1;
            my $match_len = $2;
            if (    ($clip_len >= $min_soft_clip)
                and ($match_len >= $min_non_soft_clip))
            {
                my $loc         = $pos + $clip_len;
                my $clipped_seq = substr($seq, 0, $clip_len);
                my $matched_seq = substr($seq, $match_len - 1);
                record_soft_clip($ofh, \%stats, 'leading', 1, $soft_clip_slop,
                    $chr, $loc, $rgn_identities[0]);
            }
        }

     #record where the paired-ends identify multiple genes (or a gene and a
     #non-gene), and (separately) where paired-ends don't meet the aligner's 
     #criteria for proper pairing
     #they don't meet the aligner's criteria for proper pairing
        if (not($flg & 0x8) and ($flg & 0x1)) {
            if (not ($flg & 0x2)) {
                record_improper_paired($ofh, \%stats, $tag2value{XO}, 1,
                    $improper_pair_locality, $chr, $pos, \@rgn_identities,
                    $other_pair_identity);
            } else {
                #If our two reads span gene to non-gene or cover two
                #different genes, record as multi_gene_pair.
                #For this purpose, we're going to join all the identities from
                #the current read and just check to see if the second read has
                #an identity that is not one of those for the current read. We
                #look more carefully at the current read below.
                my %all_current_ids;
                foreach my $id (@rgn_identities) {
                    if ($id =~ m/GENIC/) {
                        #We don't care about the details of integenic here
                        $all_current_ids{INTERGENIC} = 1;
                    } else {
                        foreach my $one (split(/;/, $id)) {
                            $all_current_ids{$one} = 1;
                        }
                    }
                }
                my $common = 0;
                foreach my $id (split(/;/, $other_pair_identity)) {
                    if ($id =~ m/GENIC/) {
                        $id = 'INTERGENIC';
                    }
                    if (exists $all_current_ids{$id}) {
                        $common = 1;
                        last;
                    }
                }
                if (!$common) {
                    record_multi_gene_paired($ofh, \%stats, $tag2value{XO}, 1,
                        $multi_gene_pair_locality, $chr, $pos, \@rgn_identities,
                        $other_pair_identity);
                }
            }
        }


      #Record reads that align to intergenic regions. We have several classes.
      #  Spliced from gene into non-gene
      #  non-spliced from gene into non-gene
      #  Spliced and unspliced fully in non-genic region.
        my $any_intergenic = 0;
        my $all_intergenic = 1;
        my $num_regions    = 0;
        foreach my $id (@rgn_identities) {
            $num_regions++;
            if ($id =~ m/INTERGENIC/) {
                $any_intergenic = 1;
            }
            else {
                $all_intergenic = 0;
            }
        }
        if ($any_intergenic) {
            my $class;
            my $subtype = 'unspliced';
            if ($all_intergenic) {
                $class = 'fully_intergenic';
            }
            else {
                $class = 'gene2intergenic';
            }
            if ($num_regions > 1) {
                $subtype = 'spliced';
            }
            record_intergenic($ofh, \%stats, $class, $subtype, 1,
                $intergenic_slop, $chr, $pos, \@rgn_identities);
        }
        elsif ($num_regions > 1) {

            #Record reads that splice between multiple genes
            my %gene_set;
            @gene_set{ split(/;/, $rgn_identities[0]) } = ();

           #at least one gene id in each region must be in the set of genes in
           #the initial region.
            my $multi_genic = 0;
            foreach my $i (1 .. $#rgn_identities) {
                my $got_one = 0;
                foreach my $id (split(/;/, $rgn_identities[$i])) {
                    if (exists $gene_set{$id}) {
                        $got_one = 1;
                        last;
                    }
                }
                if (!$got_one) {
                    $multi_genic = 1;
                    last;
                }
            }
            if ($multi_genic) {
                record_multi_gene_splice($ofh, \%stats, 'record', 1,
                    $multi_splice_locality, $chr, $pos, \@rgn_identities);
            }
        }

    }
    record_soft_clip($ofh, \%stats, 'flush', 1, $soft_clip_slop);
    record_improper_paired($ofh, \%stats, 'flush', 1,
        $improper_pair_locality);
    record_multi_mapped($ofh, \%stats, 'flush', $min_multimap_cnts,
        $multimap_slop);
    record_one_end_mapped($ofh, \%stats, 'flush', $min_one_end_mapped_cnts,
        $one_end_mapped_slop);
    record_multi_gene_paired($ofh, \%stats, 'flush', 1,
        $multi_gene_pair_locality);
    record_xt($ofh, \%stats, 'flush', 1, $xt_locality);
    record_intergenic($ofh, \%stats, 'flush', '', 1, $intergenic_slop);
    record_multi_gene_splice($ofh, \%stats, 'flush', 1,
        $multi_splice_locality);


#warn "cache_hits = $cache_hits misses = $cache_misses cache_size=$cache_size\n";
    exit;

}
elsif ($opt_T eq 'merge_counts') {

    #-T merge_counts -o \$(out) -c $opt_c -C $opt_C \$(in)

    my $in_dn = shift;
    $opt_o =~ s/\.gz$//;
    my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
    if (!-d $odn) {
        make_path($odn);
    }

    #merge the already sorted input files, we'll then read the combined file
    #and do any required clustering and filtering.
    my ($tfh, $merged_fn) = tempfile(DIR => $local_tmp, UNLINK => 1);
    close $tfh;
    my $sort_cmd =
      "sort -T $local_tmp -k1,1 -k2,2n -k3,3n -m $in_dn/*> $merged_fn";

    (system($sort_cmd) == 0)
      or die "Unable to execute $sort_cmd ($!). Stopped";

    #config cluster parms are read at the beginning of script and get here
    #globally, not ideal...
    my %evt2cluster_parms = (
        softclip => {
            cluster_method => 'slop',
            slop           => $soft_clip_slop,
            min_cnt        => $min_soft_clip_cnts,
        },
        multimap => {
            cluster_method => 'slop',
            slop           => $multimap_slop,
            min_cnt        => $min_multimap_cnts,
        },
        one_end_mapped => {
            cluster_method => 'slop',
            slop           => $one_end_mapped_slop,
            min_cnt        => $min_one_end_mapped_cnts,
        },
        improper_pair => {
            cluster_method => 'id_pair',
            min_cnt        => $min_improper_pair_cnts,
            locality       => $improper_pair_locality,
        },
        multi_gene_pair => {
            cluster_method => 'id_pair',
            min_cnt        => $min_multi_gene_pair_cnts,
            locality       => $multi_gene_pair_locality,
        },
        multi_gene_splice => {
            cluster_method => 'id_pair',
            min_cnt        => $min_multi_splice_cnts,
            locality       => $multi_splice_locality,
        },
        xt_splice => {
            cluster_method => 'id_pair',
            min_cnt        => $min_xt_cnts,
            locality       => $xt_locality,
        },
        fully_intergenic => {
            cluster_method => 'slop',
            slop           => $intergenic_slop,
            min_cnt        => $min_intergenic_cnts,
        },
        gene2intergenic => {
            cluster_method => 'slop',
            slop           => $intergenic_slop,
            min_cnt        => $min_intergenic_cnts,
        },
    );

    #Unfortunately we need to re-sort the results, even though the input is
    #sorted, because we're clustering by type of event and things can get
    #mildly out of order. We could be smarter and avoid.
    open my $ofh, "|sort -T $local_tmp -k1,1 -k2,2n -k3,3n |$bgzip_bin -c >${opt_o}.gz"
      or die "Unable to open file ${opt_o} for writing ($!). Stopped";
    print {$ofh}
      "Chr\tStart\tStop\tEventType\tSubtype\tGene\tOtherGene\tReadCount\n";

    open my $fh, '<', $merged_fn
      or die "Unable to open file $merged_fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        next if ($line =~ m/^Chr\tStart/);
        $line =~ s/\R$//;
        my ($chr, $start, $stop, $event_type, $sub_type, $eg, $other_eg,
            $count)
          = split(/\t/, $line);
        merge_clusters($ofh, $chr, $start, $stop,
            $event_type, $sub_type, $eg, $other_eg,
            $count, $evt2cluster_parms{$event_type});
    }
    flush_merged_clusters($ofh, \%evt2cluster_parms);
    close $ofh;
    close $fh;

    my $cmd = "$tabix_bin -s 1 -b 2 -e 2 -S 1 ${opt_o}.gz";
    (system($cmd) == 0)
       or die "Unable to create tabix index with $cmd. ($!). Stopped";
    exit;
}
elsif ($opt_T eq 'cleanup') {
    remove_tree(@ARGV);
}

#Add to the current soft-clip cluster if we're within bounds. Otherwise, flush
#the current cluster and start a new one.  We treat leading and trailing as
#separate clusters.  Note that our ability to recognize softclip clusters
#isn't perfect here, because we rely on a single leading or trailing current
#cluster. We could have multiple trailing clusters due to splices that go to
#different places. I'm not going to worry about this.
my %soft_info;    #record current soft-clipped cluster

sub record_soft_clip {
    my ($ofh, $stats_href, $direction, $min_cnt, $slop, $chr, $loc, $identity)
      = @_;

    if ($direction eq 'flush') {
        foreach my $direction (keys %soft_info) {
            my $r = $soft_info{$direction};
            if ($r->{count} >= $min_cnt) {

                #Record current cluster before we start a new one.
                my $identity = join(';', sort keys %{ $r->{identity} });
                print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                  . "softclip\t$direction\t$identity\tNA\t$r->{count}\n";
                $stats_href->{softclip}{$direction}{clusters}++;
                $stats_href->{softclip}{$direction}{reads} += $r->{count};
            }
        }
        return;
    }
    else {
        my $r = $soft_info{$direction};
        if ($r) {
            if (
                $chr eq $r->{chr}
                and (  abs($loc - $r->{start}) <= $slop
                    or abs($loc - $r->{stop}) <= $slop)
              )
            {
                #Update existing cluster with this read
                $r->{start} = min($r->{start}, $loc);
                $r->{stop} = max($r->{stop}, $loc);
                $r->{count}++;
                $r->{identity}{$identity} = 1;
                return;
            }
        }

        if ($r and $r->{count} >= $min_cnt) {

            #Report current cluster before we start a new one.
            my $identity = join(';', sort keys %{ $r->{identity} });
            print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
              . "softclip\t$direction\t$identity\tNA\t$r->{count}\n";
            $stats_href->{softclip}{$direction}{clusters}++;
            $stats_href->{softclip}{$direction}{reads} += $r->{count};
        }

        #start a new cluster with this information
        $soft_info{$direction} = {
            start    => $loc,
            stop     => $loc,
            chr      => $chr,
            count    => 1,
            identity => { $identity, 1 },
        };
    }
}

#If we have an existing cluster with the same id and o_id, add to it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster with this identity.
my %improper_info;    #record local improper pairing clusters.

#The check to see if we have any data that's out of our locality and should be
#flushed is quite time consuming (according to NYTProf, so we only do this
#check once every 100 times we have a new cluster.
my $improper_flush_cnt;

sub record_improper_paired {
    my (
        $ofh, $stats_href, $tag,     $min_cnt, $locality,
        $chr, $loc,        $id_lref, $o_id
    ) = @_;

    $o_id ||= '';
    if ($tag eq 'flush') {
        foreach my $identity (keys %improper_info) {
            foreach my $o_id (keys %{ $improper_info{$identity} }) {
                my $r = $improper_info{$identity}{$o_id};
                if ($r->{count} >= $min_cnt) {

                    #Record current cluster before we start a new one.
                    my $tag = join(';', sort keys %{ $r->{tag} });
                    print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                      . "improper_pair\t$tag\t$identity\t$o_id\t$r->{count}\n";
                    $stats_href->{improper_pair}{$tag}{clusters}++;
                    $stats_href->{improper_pair}{$tag}{reads} += $r->{count};
                }
                delete $improper_info{$identity}{$o_id};
            }
        }
        return;
    }
    else {
        my %uniq;
        @uniq{@$id_lref} = ();
        my $cur_identity = join(';', sort keys %uniq);
        my $r = $improper_info{$cur_identity}{$o_id};
        $tag ||= '';
        if ($r) {

            #Update existing cluster with this read
            $r->{start} = min($r->{start}, $loc);
            $r->{stop} = max($r->{stop}, $loc);
            $r->{count}++;
            $r->{tag}{$tag} = 1;
            return;
        }
        else {
            if (++$improper_flush_cnt > 100) {
                $improper_flush_cnt = 0;
                foreach my $identity (keys %improper_info) {
                    foreach my $o_id (keys %{ $improper_info{$identity} }) {
                        my $r = $improper_info{$identity}{$o_id};
                        if ($r->{chr} ne $chr
                            or abs($r->{start} - $loc) > $locality)
                        {
                            if ($r->{count} >= $min_cnt) {

                            #Record current cluster before we start a new one.
                                my $tag = join(';', sort keys %{ $r->{tag} });
                                print {$ofh}
                                  "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                                  . "improper_pair\t$tag\t$identity\t$o_id\t$r->{count}\n";
                                $stats_href->{improper_pair}{$tag}
                                  {clusters}++;
                                $stats_href->{improper_pair}{$tag}{reads} +=
                                  $r->{count};
                            }
                            delete $improper_info{$identity}{$o_id};
                        }
                    }
                }
            }

            #start a new cluster with this information
            $improper_info{$cur_identity}{$o_id} = {
                start => $loc,
                stop  => $loc,
                chr   => $chr,
                count => 1,
                tag   => { $tag, 1 },
            };
        }
    }
}

#If we have an existing cluster with the multimapping level, update it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster with this multimapping level
my %multimap_info;    #record local multimapping clusters.

#The check to see if we have any data that's out of our locality and should be
#flushed is quite time consuming (according to NYTProf, so we only do this
#check once every 100 times we have a new cluster.
my $multimap_flush_cnt;

sub record_multi_mapped {
    my (
        $ofh, $stats_href, $num_aln,     $min_cnt, $slop,
        $chr, $loc,  
    ) = @_;

    if ($num_aln eq 'flush') {
        foreach my $level (keys %multimap_info) {
            my $r = $multimap_info{$level};
            if ($r->{count} >= $min_cnt) {

                #print them all out
                print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                  . "multimap\t$level\tNA\tNA\t$r->{count}\n";
                $stats_href->{multimap}{$level}{clusters}++;
                $stats_href->{multimap}{$level}{reads} += $r->{count};
            }
            delete $multimap_info{$level};
        }
        return;
    }
    else {
        my $level = int($num_aln/10) * 10 + 1;
        $level = $level . '-' . (9+$level);
        my $r = $multimap_info{$level};
        if ($r) {
            if (
                $chr eq $r->{chr}
                and (  abs($loc - $r->{start}) <= $slop
                    or abs($loc - $r->{stop}) <= $slop)
              ) {
                #Update existing cluster with this read
                $r->{start} = min($r->{start}, $loc);
                $r->{stop} = max($r->{stop}, $loc);
                $r->{count}++;
                return;
            }
        }
        if ($r and $r->{count} >= $min_cnt) {

            #Record current cluster before we start a new one.
            print {$ofh}
            "$r->{chr}\t$r->{start}\t$r->{stop}\t"
            . "multimap\t$level\tNA\tNA\t$r->{count}\n";
            $stats_href->{multimap}{$level}{clusters}++;
            $stats_href->{multimap}{$level}{reads} +=
            $r->{count};
        }
        delete $multimap_info{$level};

        #start a new cluster with this information
        $multimap_info{$level} = {
            start => $loc,
            stop  => $loc,
            chr   => $chr,
            count => 1,
        };
    }
}

#If we have an existing one_end_mapped cluster, update it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster
my %one_end_mapped_info;    #record current one_end_mapped cluster

#The check to see if we have any data that's out of our locality and should be
#flushed is quite time consuming (according to NYTProf, so we only do this
#check once every 100 times we have a new cluster.
my $one_end_mapped_flush_cnt;

sub record_one_end_mapped {
    my (
        $ofh, $stats_href, $mode, $min_cnt, $slop, $chr, $loc) = @_;

    if ($mode eq 'flush') {
        if (%one_end_mapped_info and $one_end_mapped_info{count} >= $min_cnt) {

            #print them all out
            print {$ofh} "$one_end_mapped_info{chr}\t$one_end_mapped_info{start}\t"
              . "$one_end_mapped_info{stop}\t"
              . "one_end_mapped\tNA\tNA\tNA\t$one_end_mapped_info{count}\n";
            $stats_href->{one_end_mapped}{NA}{clusters}++;
            $stats_href->{one_end_mapped}{NA}{reads} += $one_end_mapped_info{count};
        }
        undef %one_end_mapped_info;
        return;
    }
    else {
        if (%one_end_mapped_info) {
            if (
                $chr eq $one_end_mapped_info{chr}
                and (  abs($loc - $one_end_mapped_info{start}) <= $slop
                    or abs($loc - $one_end_mapped_info{stop}) <= $slop)
              ) {
                #Update existing cluster with this read
                $one_end_mapped_info{start} = min($one_end_mapped_info{start}, $loc);
                $one_end_mapped_info{stop} = max($one_end_mapped_info{stop}, $loc);
                $one_end_mapped_info{count}++;
                return;
            }
            if ($one_end_mapped_info{count} >= $min_cnt) {

                #Record current cluster before we start a new one.
                print {$ofh}
                "$one_end_mapped_info{chr}\t$one_end_mapped_info{start}\t$one_end_mapped_info{stop}\t"
                . "one_end_mapped\tNA\tNA\tNA\t$one_end_mapped_info{count}\n";
                $stats_href->{one_end_mapped}{NA}{clusters}++;
                $stats_href->{one_end_mapped}{NA}{reads} += $one_end_mapped_info{count};
            }
            undef %one_end_mapped_info;
        }

        #start a new cluster with this information
        %one_end_mapped_info = (
            start => $loc,
            stop  => $loc,
            chr   => $chr,
            count => 1,
        );
    }
}

#If we have an existing cluster with the same id and o_id, add to it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster with this identity.
my %multi_gene_info;    #record local multi_gene pairing clusters.

#The check to see if we have any data that's out of our locality and should be
#flushed is quite time consuming (according to NYTProf, so we only do this
#check once every 100 times we have a new cluster.
my $multi_gene_flush_cnt;

sub record_multi_gene_paired {
    my (
        $ofh, $stats_href, $tag,     $min_cnt, $locality,
        $chr, $loc,        $id_lref, $o_id
    ) = @_;

    $o_id ||= '';
    if ($tag eq 'flush') {
        foreach my $identity (keys %multi_gene_info) {
            foreach my $o_id (keys %{ $multi_gene_info{$identity} }) {
                my $r = $multi_gene_info{$identity}{$o_id};
                if ($r->{count} >= $min_cnt) {

                    #Record current cluster before we start a new one.
                    my $tag = join(';', sort keys %{ $r->{tag} });
                    print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                      . "multi_gene_pair\t$tag\t$identity\t$o_id\t$r->{count}\n";
                    $stats_href->{multi_gene_pair}{$tag}{clusters}++;
                    $stats_href->{multi_gene_pair}{$tag}{reads} += $r->{count};
                }
                delete $multi_gene_info{$identity}{$o_id};
            }
        }
        return;
    }
    else {
        my %uniq;
        @uniq{@$id_lref} = ();
        my $cur_identity = join(';', sort keys %uniq);
        my $r = $multi_gene_info{$cur_identity}{$o_id};
        $tag ||= '';
        if ($r) {

            #Update existing cluster with this read
            $r->{start} = min($r->{start}, $loc);
            $r->{stop} = max($r->{stop}, $loc);
            $r->{count}++;
            $r->{tag}{$tag} = 1;
            return;
        }
        else {
            if (++$multi_gene_flush_cnt > 100) {
                $multi_gene_flush_cnt = 0;
                foreach my $identity (keys %multi_gene_info) {
                    foreach my $o_id (keys %{ $multi_gene_info{$identity} }) {
                        my $r = $multi_gene_info{$identity}{$o_id};
                        if ($r->{chr} ne $chr
                            or abs($r->{start} - $loc) > $locality)
                        {
                            if ($r->{count} >= $min_cnt) {

                            #Record current cluster before we start a new one.
                                my $tag = join(';', sort keys %{ $r->{tag} });
                                print {$ofh}
                                  "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                                  . "multi_gene_pair\t$tag\t$identity\t$o_id\t$r->{count}\n";
                                $stats_href->{multi_gene_pair}{$tag}
                                  {clusters}++;
                                $stats_href->{multi_gene_pair}{$tag}{reads} +=
                                  $r->{count};
                            }
                            delete $multi_gene_info{$identity}{$o_id};
                        }
                    }
                }
            }

            #start a new cluster with this information
            $multi_gene_info{$cur_identity}{$o_id} = {
                start => $loc,
                stop  => $loc,
                chr   => $chr,
                count => 1,
                tag   => { $tag, 1 },
            };
        }
    }
}

#If we have an existing cluster with the same id and o_id, add to it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster with this identity.
my %multi_info;    #record local multi pairing clusters.
my $multi_flush_cnt;

sub record_multi_gene_splice {
    my ($ofh, $stats_href, $tag, $min_cnt, $locality, $chr, $loc, $id_lref) =
      @_;

    if ($tag eq 'flush') {
        foreach my $identity (keys %multi_info) {
            foreach my $o_id (keys %{ $multi_info{$identity} }) {
                my $r = $multi_info{$identity}{$o_id};
                if ($r->{count} >= $min_cnt) {
                    print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                      . "multi_gene_splice\tmulti_gene_splice\t"
                      . "$identity\t$o_id\t$r->{count}\n";
                    $stats_href->{multi_gene_splice}{multi_gene_splice}
                      {clusters}++;
                    $stats_href->{multi_gene_splice}{multi_gene_splice}{reads}
                      += $r->{count};
                }
                delete $multi_info{$identity}{$o_id};
            }
        }
        return;
    }
    else {
        #Set up $cur_identity as the set of genes identified by the first
        #region and $o_id as the set of genes identified by any other region
        #that does not contain any of the ids in the first region. We ignore
        #the possibility of more than two sets of gene identifications.
        my $cur_identity = $id_lref->[0];
        my %cur_id_set;
        @cur_id_set{ split(/;/, $cur_identity) } = ();
        my $o_id;
        foreach my $i (1 .. $#$id_lref) {
            my $got_one = 0;
            foreach my $id (split(/;/, $id_lref->[$i])) {
                if (exists $cur_id_set{$id}) {
                    $got_one = 1;
                    last;
                }
            }
            if (!$got_one) {
                $o_id = $id_lref->[$i];
            }
        }
        if (!$o_id) {
            die "Got here in error. Only one id in @$id_lref. Stopped";
        }
        my $r = $multi_info{$cur_identity}{$o_id};
        if ($r) {

            #Update existing cluster with this read
            $r->{start} = min($r->{start}, $loc);
            $r->{stop} = max($r->{stop}, $loc);
            $r->{count}++;
            return;
        }
        else {
            #flush any existing distant clusters and create a new one for this
            #read.
            if (++$multi_flush_cnt > 100) {
                $multi_flush_cnt = 0;
                foreach my $identity (keys %multi_info) {
                    foreach my $o_id (keys %{ $multi_info{$identity} }) {
                        my $r = $multi_info{$identity}{$o_id};
                        if ($r->{chr} ne $chr
                            or abs($r->{start} - $loc) > $locality)
                        {
                            if ($r->{count} >= $min_cnt) {

                            #Record current cluster before we start a new one.
                                print {$ofh}
                                  "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                                  . "multi_gene_splice\tmulti_gene_splice\t"
                                  . "$identity\t$o_id\t$r->{count}\n";
                                $stats_href->{multi_gene_splice}
                                  {multi_gene_splice}{clusters}++;
                                $stats_href->{multi_gene_splice}
                                  {multi_gene_splice}{reads} += $r->{count};
                            }
                            delete $multi_info{$identity}{$o_id};
                        }
                    }
                }
            }

            #start a new cluster with this information
            $multi_info{$cur_identity}{$o_id} = {
                start => $loc,
                stop  => $loc,
                chr   => $chr,
                count => 1,
            };
        }
    }
}

#If we have an existing cluster with the same id and o_id, add to it.
#Otherwise, flush any clusters that are 'too far' away, and create a new
#cluster with this identity.
my %xt_info;    #record local xt pairing clusters.
my $xt_flush_cnt;

sub record_xt {
    my (
        $ofh, $stats_href, $tag,     $min_cnt, $locality,
        $chr, $loc,        $id_lref, $o_id
    ) = @_;

    if ($tag eq 'flush') {
        foreach my $identity (keys %xt_info) {
            foreach my $o_id (keys %{ $xt_info{$identity} }) {
                my $r = $xt_info{$identity}{$o_id};
                if ($r->{count} >= $min_cnt) {

                    #Record current cluster before we start a new one.
                    my $tag = join(';', sort keys %{ $r->{tag} });
                    print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                      . "xt_splice\t$tag\t$identity\t$o_id\t$r->{count}\n";
                    $stats_href->{xt_splice}{$tag}{clusters}++;
                    $stats_href->{xt_splice}{$tag}{reads} += $r->{count};
                }
                delete $xt_info{$identity}{$o_id};
            }
        }
        return;
    }
    else {
        my %uniq;
        @uniq{@$id_lref} = ();
        my $cur_identity = join(';', sort keys %uniq);
        my $r = $xt_info{$cur_identity}{$o_id};
        $tag ||= '';
        if ($r) {

            #Update existing cluster with this read
            $r->{start} = min($r->{start}, $loc);
            $r->{stop} = max($r->{stop}, $loc);
            $r->{count}++;
            $r->{tag}{$tag} = 1;
            return;
        }
        else {
            #flush any existing distant clusters and create a new one for this
            #read.
            if (++$xt_flush_cnt > 100) {
                $xt_flush_cnt = 0;
                foreach my $identity (keys %xt_info) {
                    foreach my $o_id (keys %{ $xt_info{$identity} }) {
                        my $r = $xt_info{$identity}{$o_id};
                        if ($r->{chr} ne $chr
                            or abs($r->{start} - $loc) > $locality)
                        {
                            if ($r->{count} >= $min_cnt) {

                            #Record current cluster before we start a new one.
                                my $tag = join(';', sort keys %{ $r->{tag} });
                                print {$ofh}
                                  "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                                  . "xt_splice\t$tag\t$identity\t$o_id\t$r->{count}\n";
                                $stats_href->{xt_splice}{$tag}{clusters}++;
                                $stats_href->{xt_splice}{$tag}{reads} +=
                                  $r->{count};
                            }
                            delete $xt_info{$identity}{$o_id};
                        }
                    }
                }
            }

            #start a new cluster with this information
            $xt_info{$cur_identity}{$o_id} = {
                start => $loc,
                stop  => $loc,
                chr   => $chr,
                count => 1,
                tag   => { $tag, 1 },
            };
        }
    }
}

#Add to the current intergenic cluster if we're within bounds. Otherwise, flush
#the current cluster and start a new one.
#We maintain different clusters for each 'class' (spliced/non and
#gene-inter/inter-inter).
#Note that our ability to recognize clusters isn't perfect here, We're doing
#it based strictly on the read starting location. Might be best to take all
#regions into account.
my %inter_info;    #record current intergenic cluster

sub record_intergenic {
    my (
        $ofh,  $stats_href, $class, $subtype, $min_cnt,
        $slop, $chr,        $loc,   $id_lref
    ) = @_;

    if ($class eq 'flush') {
        foreach my $class (keys %inter_info) {
            my $r = $inter_info{$class};
            if ($r->{count} >= $min_cnt) {
                my $identity = join(';', sort keys %{ $r->{identity} });
                my $subtype  = join(';', sort keys %{ $r->{subtype} });
                print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                  . "$class\t$subtype\t$identity\tNA\t$r->{count}\n";
                $stats_href->{$class}{$subtype}{clusters}++;
                $stats_href->{$class}{$subtype}{reads} += $r->{count};
            }
        }
        return;
    }
    else {
        my $r = $inter_info{$class};
        if ($r) {
            if (
                $chr eq $r->{chr}
                and (  abs($loc - $r->{start}) <= $slop
                    or abs($loc - $r->{stop}) <= $slop)
              )
            {
                #Update existing cluster with this read
                $r->{start} = min($r->{start}, $loc);
                $r->{stop} = max($r->{stop}, $loc);
                $r->{count}++;
                foreach my $id (@$id_lref) {
                    $r->{identity}{$id} = 1;
                }
                $r->{subtype}{$subtype} = 1;
                return;
            }
        }

        if ($r and $r->{count} >= $min_cnt) {

            #Report current cluster before we start a new one.
            my $identity = join(';', sort keys %{ $r->{identity} });
            my $subtype  = join(';', sort keys %{ $r->{subtype} });
            print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
              . "$class\t$subtype\t$identity\tNA\t$r->{count}\n";
            $stats_href->{$class}{$subtype}{clusters}++;
            $stats_href->{$class}{$subtype}{reads} += $r->{count};
        }

        #start a new cluster with this information
        $inter_info{$class} = {
            start   => $loc,
            stop    => $loc,
            chr     => $chr,
            count   => 1,
            subtype => { $subtype, 1 },
        };
        foreach my $id (@$id_lref) {
            $inter_info{$class}{identity}{$id} = 1;
        }
    }
}

my %local_info;
my %flush_counts;

sub flush_merged_clusters {
    my ($ofh, $parms_href) = @_;

    foreach my $event_type (keys %local_info) {
        my $parms        = $parms_href->{$event_type};
        my $clust_method = $parms->{cluster_method};
        my $min_cnt      = $parms->{min_cnt};
        if ($clust_method eq 'slop') {
            my $r = $local_info{$event_type};
            if ($r and $r->{count} >= $min_cnt) {
                my $identity = join(';', sort keys %{ $r->{identity} });
                my $other_identity =
                  join(';', sort keys %{ $r->{other_identity} });
                my $subtype = join(';', sort keys %{ $r->{subtype} });
                print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                  . "$event_type\t$subtype\t$identity\t$other_identity\t$r->{count}\n";
            }
        }
        else {
            foreach my $identity (keys %{ $local_info{$event_type} }) {
                foreach
                  my $o_id (keys %{ $local_info{$event_type}{$identity} })
                {
                    my $r = $local_info{$event_type}{$identity}{$o_id};
                    if ($r and $r->{count} >= $min_cnt) {
                        my $subtype = join(';', sort keys %{ $r->{subtype} });
                        print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                          . "$event_type\t$subtype\t$identity\t$o_id\t$r->{count}\n";
                    }
                }
            }
        }
    }
    undef %local_info;
}

#Merge clusters and print results when we're far enough away to be sure we
#won't get anything new for the same cluster.
sub merge_clusters {
    my ($ofh, $chr, $start, $stop, $event_type, $sub_type, $eg, $other_eg,
        $count, $clust_parms_href)
      = @_;

    my $clust_method   = $clust_parms_href->{cluster_method};
    my $slop           = $clust_parms_href->{slop};
    my $min_cnt        = $clust_parms_href->{min_cnt};
    my $clust_locality = $clust_parms_href->{locality};

    my $r = $local_info{$event_type};

    #For 'slop' based clustering, we cluster any incoming data that's within
    #our slop distance. If it isn't within the slop, print it out and start a
    #new cluster
    if ($clust_method eq 'slop') {
        if ($r) {
            if (
                $chr eq $r->{chr}
                and (  abs($stop - $r->{start}) <= $slop
                    or abs($start - $r->{stop}) <= $slop
                    or abs($start - $r->{start}) <= $slop)
              )
            {
                #Update existing cluster with this info
                $r->{start} = min($r->{start}, $start);
                $r->{stop} = max($r->{stop}, $stop);
                $r->{count} += $count;
                foreach my $id (split(/;/, $eg)) {
                    $r->{identity}{$id} = 1;
                }
                foreach my $id (split(/;/, $other_eg)) {
                    $r->{other_identity}{$id} = 1;
                }
                foreach my $id (split(/;/, $sub_type)) {
                    $r->{subtype}{$id} = 1;
                }
                return;
            }
        }

        #We've got data and it didn't overlap with current cluster, so flush
        #the current cluster
        if ($r and $r->{count} >= $min_cnt) {

            #Report current cluster before we start a new one.
            my $identity = join(';', sort keys %{ $r->{identity} });
            my $other_identity =
              join(';', sort keys %{ $r->{other_identity} });
            my $subtype = join(';', sort keys %{ $r->{subtype} });
            #If subtype is a min-max, re-write as global min-max
            if ($sub_type =~ m/\b\d+-\d+\b/) {
                my $min = 1_000_000;
                my $max = 0;
		foreach my $pair (keys %{ $r->{subtype} }) {
                    my ($b, $e) = split(/-/, $pair);
                    $min = $b if ($b < $min);
                    $max = $e if ($e > $max);
                }
                $subtype = "$min-$max";
            }

            print {$ofh} "$r->{chr}\t$r->{start}\t$r->{stop}\t"
              . "$event_type\t$subtype\t$identity\t$other_identity\t$r->{count}\n";
        }

        #start a new cluster with current data
        $local_info{$event_type} = {
            start => $start,
            stop  => $stop,
            chr   => $chr,
            count => $count,
        };
        foreach my $id (split(/;/, $eg)) {
            $local_info{$event_type}{identity}{$id} = 1;
        }
        foreach my $id (split(/;/, $other_eg)) {
            $local_info{$event_type}{other_identity}{$id} = 1;
        }
        foreach my $id (split(/;/, $sub_type)) {
            $local_info{$event_type}{subtype}{$id} = 1;
        }
        return;
    }    #clust_method eq slop
    elsif ($clust_method eq 'id_pair') {
        my $r = $local_info{$event_type}{$eg}{$other_eg};
        if ($r) {

            #Update existing cluster with this data
            $r->{start} = min($r->{start}, $start);
            $r->{stop} = max($r->{stop}, $stop);
            $r->{count} += $count;
            foreach my $id (split(/;/, $sub_type)) {
                $r->{subtype}{$id} = 1;
            }
            return;
        }
        else {
            if (++$flush_counts{$event_type} > 100) {
                $flush_counts{$event_type} = 0;
                foreach my $identity (keys %{ $local_info{$event_type} }) {
                    foreach
                      my $o_id (keys %{ $local_info{$event_type}{$identity} })
                    {
                        my $r = $local_info{$event_type}{$identity}{$o_id};
                        if ($r->{chr} ne $chr
                            or abs($r->{start} - $start) > $clust_locality)
                        {
                            if ($r->{count} >= $min_cnt) {

                            #Record current cluster before we start a new one.
                                my $subtype =
                                  join(';', sort keys %{ $r->{subtype} });
                                #If subtype is a min-max, re-write as global min-max
                                if ($sub_type =~ m/\b\d+-\d+\b/) {
                                    my $min = 1_000_000;
                                    my $max = 0;
                                    foreach my $pair (keys %{ $r->{subtype} }) {
                                        my ($b, $e) = split(/-/, $pair);
                                        $min = $b if ($b < $min);
                                        $max = $e if ($e > $max);
                                    }
                                    $subtype = "$min-$max";
                                }
                                print {$ofh}
                                  "$r->{chr}\t$r->{start}\t$r->{stop}\t"
                                  . "$event_type\t$subtype\t$identity\t$o_id\t$r->{count}\n";
                            }
                            delete $local_info{$event_type}{$identity}{$o_id};
                        }
                    }
                }
            }

            #start a new cluster with this information
            $local_info{$event_type}{$eg}{$other_eg} = {
                start => $start,
                stop  => $stop,
                chr   => $chr,
                count => $count,
            };
            foreach my $id (split(/;/, $sub_type)) {
                $local_info{$event_type}{$eg}{$other_eg}{subtype}{$id} = 1;
            }
        }
        return;
    }
    else {
        die
"Unknown cluster method $clust_method for class $event_type. Stopped";
    }
}

my %rgn2genes; #this has non-overlapping regions which contain one or more genes
my @gene_idx2info;  #This maps gene indices from rgn2genes into basic gene information
my %gene2cds;
my %gene2exons;
my $cur_gene_idx = -1;

sub read_gene_info {
    my ($gff_fn, $rgns_lref) = @_;


    my $read_cmd = "zcat $gff_fn";
    if ($rgns_lref) {
        warn "Not smart enough to read only relevant gene regions for the "
           . "moment. We have too many dependencies on things being in a reasonable "
           . " order. This is fixable eventually. For the moment we always read "
           . " all gene models.\n";
     }


    my %gene_regions;
    open my $fh, "$read_cmd | grep -E '\texon\t|\tgene\t|\tCDS\t'|"
          or die
          "Unable to open $gff_fn with zcat ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my (
            $chr,   $src,    $type,  $start, $stop,
            $score, $strand, $phase, $attr
        ) = split(/\t/, $line);
         
        my $name = 'unknown';
        my $gene_id = 'unknown';

        if ($attr =~ m/Name=([^,;]+)/ or $attr =~ m/gene=([^,;]+)/ ) {
            $name = $1;
        }

        if ($attr =~ m/GeneID:([^,;]+)/) {
            $gene_id = $1;
        }
        if (!defined $start) {
            die "undefined start for $line\n";
        }
        next if ($gene_id eq 'unknown');
        if ($type eq 'gene') {
            #Remember that the same gene_id can map to multiple locations so
            #we need a new id for a gene at a single location.
            $gene_idx2info[++$cur_gene_idx] = {
                chr     => $chr,
                start   => $start,
                stop    => $stop,
                strand  => $strand,
                name    => $name,
                id      => $gene_id,
            };
            if ($DEBUG) {
                warn "Gene $name global idx $cur_gene_idx\n";
            }
            push @{$gene_regions{$chr}}, {
                                start => $start,
                                stop  => $stop,
                                idx   => $cur_gene_idx,
                            };
        } elsif ($type eq 'exon') {
            #Remember that same gene id may exist on multiple chr (X/Y,
            #alternate contigs).
            $gene2exons{$gene_id} {"$chr:$start-$stop"} = {
                chr    => $chr,
                start  => $start,
                stop   => $stop,
                strand => $strand,
            };
        } elsif ($type eq 'CDS') {
            my $key = "$chr:$start-$stop";
            $gene2cds{$gene_id}{$key} = {
                chr    => $chr,
                start  => $start,
                stop   => $stop,
                strand => $strand,
            };
            #Remember possible to have same CDS coordinates with multiple phases
            $gene2cds{$gene_id}{$key}{phase}{$phase} = 1;
        }
    }
    close $fh;
    #we need to convert our gene coordinates, which may overlap, into
    #non-overlapping regions with indices into the genes in these regions.
    foreach my $chr (keys %gene_regions) {
        $rgn2genes{$chr} = make_gene_rgn_list($gene_regions{$chr});
    }


    #Delete all exon records that have identical coordinates to a CDS. they
    #add no value.
    while (my ($gene_id, $r) = each %gene2cds) {
        foreach my $key (keys %$r) {
            delete $gene2exons{$gene_id}{$key};
        }
    }
}

#Given a set of potentially overlapping regions, return a set of
#non-overlapping regions which contain the identities of overlapping regions.
#That is:
#  <-----A------>     <----B---->
#          <------C------>
#becomes:
#  <--A---><-AC-><-C-><CB><--B-->
#This facilitates identifying genes at a genomic location.

sub make_gene_rgn_list {
    my ($seg_lref) = @_;

    #Sort by start location, and then go through the regions keeping track
    #of who we overlap with at the moment
    my @gene_segments = sort {$a->{start} <=> $b->{start}} @$seg_lref;

    my %cur_set;   #set of indexes of genes that are 'active' for the current region
    my $cur_start; #start of the current region.

    my @final_regions;
    foreach my $i (0..$#gene_segments) {
        warn "seg #$i\n" if ($DEBUG);
        if (%cur_set) {
            warn "cur_set ", join(',', keys %cur_set), "\n" if ($DEBUG);
            #Identify any genes in the current set that stop before the new
            #segment and emit them. Remove these genes from the current set.
            my @new_segs = make_before_segments($cur_start,  \%cur_set, \@gene_segments,
                                                $gene_segments[$i]->{start});
            if (@new_segs) {
                #We'll start our next segment just after the end of the ones we
                #just created.
                $cur_start = $new_segs[$#new_segs]->{stop} + 1;
                push @final_regions, @new_segs;
            }
        }
        #If the current set is empty we want our next region to start with
        #the current gene. If it's not empty we already know where it
        #starts
        if (!%cur_set) {
            $cur_start = $gene_segments[$i]->{start};
        }
        #add current gene to the current set.
        if ($DEBUG) {
            warn "Adding gene $gene_idx2info[$gene_segments[$i]{idx}]{name} to current set\n";
        }
        $cur_set{$i} = 1;
    }
    #When we're done going through the list, we need to flush the curent
    #set to our region list
    if (%cur_set) {
        my @new_segs = make_before_segments($cur_start, \%cur_set, \@gene_segments,
                                            $gene_segments[$#gene_segments]->{stop} + 1);
        push @final_regions, @new_segs;
    }
    return (\@final_regions);
}

#Make and return any segments for genes it the current set that stop before
#the indicated point.
sub make_before_segments {
    my ($cur_start, $set_href, $segs_lref, $ends_before) = @_;

    warn "make_before $cur_start, $ends_before\n" if ($DEBUG);
    #order the current members of the set by their stops.
    #For any that stop before the end point, push
    #out a region containing the genes in the current set.
    my @by_stop = sort {$segs_lref->[$a]->{stop}
                            <=>
                        $segs_lref->[$b]->{stop}} keys %$set_href; 
    my $by_stop_idx = 0;
    my @regions;
    while ($by_stop_idx <= $#by_stop) {
        if ($segs_lref->[$by_stop[$by_stop_idx]]->{stop} < $ends_before) {
            #Gather all genes that end at this same point and push
            #a region with the current set of genes that ends here

            #by_stop_idx indexes into @by_stop which indexes into $seqs_lref,
            #the idx field of which indexes into $gene_idx2info. Lots of
            #indirection here.

            my @end_here = ($by_stop[$by_stop_idx]);
            warn "end here is $segs_lref->[$by_stop[$by_stop_idx]]->{stop}\n" if ($DEBUG);
            while (    $by_stop_idx < $#by_stop 
                   and $segs_lref->[$by_stop[$by_stop_idx+1]]->{stop} ==
                       $segs_lref->[$by_stop[$by_stop_idx]]->{stop}) {
                $by_stop_idx++;
                warn "pushing another with same stop.\n" if ($DEBUG);
                push @end_here, $by_stop[$by_stop_idx];
            }
            my $rgn_end = $segs_lref->[$by_stop[$by_stop_idx]]->{stop};
            my $rec = {
                start => $cur_start,
                stop  => $rgn_end,
            };
            foreach my $i (keys %$set_href) {
                #Need to use valid gene_idx2info indices
                push @{$rec->{members}}, $segs_lref->[$i]{idx};
            }
            push @regions, $rec;

            my @names = map {$gene_idx2info[$segs_lref->[$_]{idx}]->{name}} keys %$set_href;
            warn "Pushed $cur_start, $rgn_end @names\n" if ($DEBUG);
            $cur_start = $rgn_end + 1;
            #delete all genes that end here from the current set.
            foreach my $j (@end_here) {
                delete $set_href->{$j};
            }
            $by_stop_idx++;
        } else {
            #everything else ends after $ends_before (start of the next gene)
            last;
        }
    }

    #We may have things that start before $ends_before. If so, we need
    #to push out the region that includes only them. In this case,
    #however, we leave them in the current set since they continue
    #after the next item (which starts at $ends_before).
    my @starts_before;
    foreach my $i (keys %$set_href) {
        if ($DEBUG) {
            warn "checking $gene_idx2info[$segs_lref->[$i]{idx}]{name} start is $segs_lref->[$i]{start} ends_before=$ends_before\n";
        }
        if  ($segs_lref->[$i]{start} < $ends_before) {
            push @starts_before, $i;
        }
    }
    if (@starts_before) {
        my @names = map {$gene_idx2info[$segs_lref->[$_]{idx}]->{name}} @starts_before;
        warn "Pushed $cur_start, ends_before-1 @names\n" if ($DEBUG);
        my $rec = {
            start => $cur_start,
            stop  => $ends_before - 1,
        };
        foreach my $i (@starts_before) {
            #Need to use valid gene_idx2info indices
            push @{$rec->{members}}, $segs_lref->[$i]{idx};
        }
        push @regions, $rec;
    }
    return @regions;
}


#Lookup_region identities associates one or more genes with the set of regions
#passed in. If a region overlaps with a known gene or genes, it is given that
#identity. Otherwise it is given the identity of the nearest genes on both
#sides (and labelled intergenic)
###For now, always just returns 'unknown'
#If $other is 0, we're in the home area. We cache current identity for home
#and for $other = 1 separately.
#Note that this code is called a lot of times, so it's worth it to move tests
#out of the loop and duplicate the loop.
my @cur_rgn_cache;
my @other_rgn_cache;

sub lookup_rgn_identities {
    my ($rgns_lref, $other, $names) = @_;

    my @id_recs;
    if ($other) {
        foreach my $rgn (@$rgns_lref) {
            push @id_recs, identify_gene($rgn->[0], $rgn->[1], $rgn->[2], '', \@other_rgn_cache);
        }
    }
    else {
        foreach my $rgn (@$rgns_lref) {
            push @id_recs, identify_gene($rgn->[0], $rgn->[1], $rgn->[2], '', \@cur_rgn_cache);
        }
    }
    if ($names) {
        return map { $_->{name} } @id_recs;
    }
    else {
        return map { $_->{id} } @id_recs;
    }
}

#Identify_genes associates one or more genes with the set of regions
#passed in. If a region overlaps with a known gene or genes, it is given that
#identity. Otherwise it is given the identity of the nearest genes on both
#sides (and labelled intergenic)
#Set strand to false for unknown strand.
sub identify_gene {
    my ($chr, $start, $stop, $strand, $cache_lref) = @_;

    #my $DEBUG = ($start == 113720904);
    #my $DEBUG = 1;
    if ($DEBUG) {
        warn "Looking for rgn $chr $start $stop $strand\n";
    }
    #This code gets called a lot. I wondered if it would be faster to use an
    #array rather than a hash. Surprisingly, this was somewhat slower than
    #this code.
    if ($cache_lref) {
        #Return previous cached value
        #   If new location is completely contained in cached regions
        #   Note that we never cache regions with multiple ids, since sub
        #   regions might have different sets of identities.
        foreach my $cached_rgn (@$cache_lref) {
            if (    $start >= $cached_rgn->{start} 
                and $start <= $cached_rgn->{stop}
                and $stop >=  $cached_rgn->{start}
                and $stop <= $cached_rgn->{stop}
                and (!$strand or $strand eq $cached_rgn->{strand})
                and $chr eq $cached_rgn->{chr}) {
                $cache_hits++;
                return $cached_rgn;
            }
       }
   }


    #binary search to find all genes that end after or within our region and
    #start before or within our region or the genes that bracket it if none
    #overlap
    #First we do a binary search for a gene that contains our start location.
    #We move left from this to determine the left-most gene that contains the
    #start. Then we move right from here until we find the right most gene
    #that contains our stop location.  The set of genes between these are our
    #possible identities.
    my $i_min = 0;
    my $lref = $rgn2genes{$chr};
    #We may find things on chromosomes for which we have no gene information
    if ($#$lref == -1) {
        return {
            start => $start,
            stop  => $stop,
            id    => 'NON-GENIC CONTIG',
            name    => 'NON-GENIC CONTIG',
        }
    }
    my $i_max = $#$lref;
    #continue searching while [imin,imax] is not empty
    my $found = 0;
    my $i_mid;
    while ($i_max >= $i_min) {
        #calculate the midpoint for roughly equal partition
        $i_mid = int($i_min + ($i_max - $i_min) /2);
        if (!defined $lref->[$i_mid]{start}) {
            die "undefined start for index $i_mid (min,max)=$i_min,$i_max.  Total=$#$lref\n";
        }
        if ($DEBUG) {
            my @gene_idx = @{$lref->[$i_mid]{members}};
            my @names = map {$gene_idx2info[$_]{name}} @gene_idx;
            my $name_str = join(',', @names);
            warn "i_mid = $i_mid name is $name_str "
               . "start=$lref->[$i_mid]{start} stop=$lref->[$i_mid]{stop}\n";
        }
        if ($lref->[$i_mid]{start} > $stop) {
            #mid position starts after the end of our region.
            #Change max index to search lower subarray
            $i_max = $i_mid - 1;
        } elsif ($lref->[$i_mid]{stop} < $start) {
            #mid position ends before the start of our region
            #Change min index to search upper subarray
            $i_min = $i_mid + 1;
        } else {
            #mid position starts before our region start and ends after our
            #region start, so it must contain our start.
            $found = 1;
            last;
        }
    }
    warn "found is $found\n" if ($DEBUG);


    my $result;
    if ($found) {
        #We found a gene region containing our start. Look to the right to find the
        #rightmost gene region that contains our stop.
        my $leftmost_idx = $i_mid;
       my $rightmost_idx = $i_mid;
       while (    $rightmost_idx < $#$lref
              and $lref->[$rightmost_idx+1]{start} <= $stop
              and $lref->[$rightmost_idx+1]{stop} >= $stop) {
          $rightmost_idx++;
       }
       my %ids;
       my %names;
       #The bounds of this region are the smallest region which would overlap
       #with the same set of genes. The max start and the min stop
       my $lower_bound = $lref->[$leftmost_idx]{start};
       my $upper_bound = $lref->[$leftmost_idx]{stop};
       foreach my $idx (@{$lref->[$leftmost_idx]{members}}) {
           my $rec = $gene_idx2info[$idx];
           if (!$strand or $strand eq $rec->{strand}) {
               $ids{$rec->{id}} = 1;
               $names{$rec->{name}} = 1;
           }
       }
       foreach my $i ($leftmost_idx+1..$rightmost_idx) {
           if ($lref->[$i]{start} > $lower_bound) {
               $lower_bound = $lref->[$i]{start};
           }
           if ($lref->[$i]{stop} < $upper_bound) {
               $upper_bound = $lref->[$i]{stop};
           }
           foreach my $idx (@{$lref->[$i]{members}}) {
               my $rec = $gene_idx2info[$idx];
               if (!$strand or $strand eq $rec->{strand}) {
                   $ids{$rec->{id}} = 1;
                   $names{$rec->{name}} = 1;
               }
           }
       }

       #We may get here and have nothing, because the gene[s] we found were on
       #the wrong strand. In this case we need to fall back on reporting
       #intergenic.
       if (%ids) {
           warn "Recording found ", join(',', keys %names), "\n" if ($DEBUG);
           $result = {
               chr   => $chr,
               start => $lower_bound,
               stop  => $upper_bound,
               strand => $strand,
               id    => join(';', sort keys %ids),
               name  => join(';', sort keys %names),
           };
       } else {
           warn "No found IDs. Prob wrong strand." if ($DEBUG);
       }
   } 

   #Found nothing, or what we found was on the wrong strand
   if (!$result) {
    #If we did not find a gene containing our start, we must be in an
    #intergenic region close to $i_min/i_max/i_mid. Arbitrarly look up to ten
    #regions in each direction and take the bounds of this intergenic region to
    #be the gene on the left with the latest stop and the gene on the right
    #with the earliest start.
    #If strand is specified, we require the correct strand.
    my $rightmost_previous_id = 'undetermined';
    my $rightmost_previous_name = 'undetermined';
    my $rightmost_previous_stop;
    if ($i_mid == 0) {
        $rightmost_previous_id   = 'CHR_START';
        $rightmost_previous_name = 'CHR_START';
        $rightmost_previous_stop = 0;
    } else {
        if ($i_max > $#$lref) {
            #critical to avoid autovivification of phantom empty array entry
            #at end
            $i_max = $#$lref;
        } elsif ($i_mid < 0) {
            $i_max = 0;
        }
        my $lower_idx = $i_max;
        warn "Starting previous with index of $lower_idx\n" if ($DEBUG);
        while ($lower_idx > 0 and $lref->[$lower_idx]{stop}>$start) {
            $lower_idx--;
        }
        my %gene_cand_ids;
        foreach my $i (max(0, $lower_idx - 9) .. $lower_idx) {
            warn "Recording genes in $i\n" if ($DEBUG);
            @gene_cand_ids{@{$lref->[$i]{members}}} = ();
        }

        $rightmost_previous_stop = 0;
        foreach my $idx (sort keys %gene_cand_ids) {
            my $rec =  $gene_idx2info[$idx];
           warn "Checking gene $rec->{name} $rec->{stop} $rec->{strand}\n" if ($DEBUG);
            if (!$strand or $strand eq $rec->{strand}) {
                if ($rec->{stop} > $rightmost_previous_stop) {
                    warn "Keeping\n" if ($DEBUG);
                   $rightmost_previous_id = $rec->{id};
                   $rightmost_previous_name = $rec->{name};
                   $rightmost_previous_stop = $rec->{stop};
               }
           }
       }
    }

    my $leftmost_following_id = 'undetermined';
    my $leftmost_following_name = 'undetermined';
    my $leftmost_following_start;
    if ($i_mid == $#$lref) {
        $leftmost_following_id   = 'CHR_END';
        $leftmost_following_name = 'CHR_END';
        $leftmost_following_start = 1_000_000_000;
    } else {
        if ($i_min > $#$lref) {
            #critical to avoid autovivification of phantom empty array entry
            #at end
            $i_min = $#$lref;
        } elsif ($i_mid < 0) {
            $i_min = 0;
        }
        my $upper_idx = $i_min;
        warn "Starting following with index of $upper_idx\n" if ($DEBUG);
        while ($upper_idx < $#$lref and $lref->[$upper_idx]{start} < $stop) {
            $upper_idx++;
        }
        my %gene_cand_ids;
        foreach my $i ($upper_idx .. min($upper_idx + 9, $#$lref)) {
            warn "Recording genes in $i\n" if ($DEBUG);
            @gene_cand_ids{@{$lref->[$i]{members}}} = ();
        }

        $leftmost_following_start = 10_000_000_000;
        foreach my $idx (sort keys %gene_cand_ids) {
            my $rec =  $gene_idx2info[$idx];
           warn "Checking gene $rec->{name} $rec->{start} $rec->{strand}\n" if ($DEBUG);
            if (!$strand or $strand eq $rec->{strand}) {
                if ($rec->{start} < $leftmost_following_start) {
                    warn "Keeping\n" if ($DEBUG);
                   $leftmost_following_id = $rec->{id};
                   $leftmost_following_name = $rec->{name};
                   $leftmost_following_start = $rec->{start};
               }
           }
       }
    }
    warn "Result is $rightmost_previous_name, $leftmost_following_name\n" if ($DEBUG);
    $result = {
       chr   => $chr,
        start => $rightmost_previous_stop,
        stop  => $leftmost_following_start,
        strand => $strand,
        id    => "INTERGENIC($rightmost_previous_id, $leftmost_following_id)",
        name  => "INTERGENIC($rightmost_previous_name, $leftmost_following_name)",
    };
  }

  #Only cache something if it has only a single ID
  if ($cache_lref and $result->{id} !~ m/;/) {
      #If we overlap with an existing region which has the same ID, expand the
      #existing region, otherwise add a new region
      my $expanded = 0;
      foreach my $entry (@$cache_lref) {
          if (    $entry->{id} eq $result->{id}
              and not ($result->{start} > $entry->{stop})
              and not ($result->{stop} < $entry->{start})) {
              $entry->{start} = min($entry->{start}, $result->{start});
              $entry->{stop} = max($entry->{stop}, $result->{stop});
              $expanded = 1;
              warn "Expanded cache region for $entry->{name} to "
                 . "$entry->{start}-$entry->{stop}\n" if ($DEBUG);
          }
      }
      if (!$expanded) {
          push @$cache_lref, $result;
          warn "Pushed $result->{name} $result->{start}, $result->{stop} to "
             . "cache.\n" if ($DEBUG);
          if ($#$cache_lref > $cache_size) {
              #toss oldest cache entry
              shift @$cache_lref;
          }
      }
  }
  $cache_misses++;
  return $result;
}


