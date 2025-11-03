#!/bin/env perl
#===============================================================================
#
#         FILE:  run_bamtools.pl
#
#        USAGE:  ./run_bamtools.pl
#
#  DESCRIPTION: Run any of several simple BAM tools on all BAM files and
#  generate combined reports. At this writing the tools include:
#       flagstat
#       idxstats
#       tlen
#       dup_count
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  3/18/2013 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
#    0.22 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.21 John Calley 11/30/23
#      --Added ContigClass to idxstats results
#    0.20 John Calley 9/14/23
#      --Added checking move return value for success
#    0.19 John Calley 6/22/23
#      --Fixed a problem when the total number of CIGAR patterns is less than
#      the number we allow to be reported.
#    0.18 John Calley 6/4/23
#      --Fixed a warn usage
#    0.17 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.16 John Calley 8/16/22
#      --For the TLEN task, we were allowing the catchall bin (>=2000) to
#        be the most common bin, but this is silly since it isn't really a
#        bin. Fixed this.
#    0.15 John Calley 3/18/22
#      --Added the TopNPatterns count to the cig_patterns task
#    0.14 John Calley 11/5/21
#      --Removed the CWL task as we are no longer using CWL at all
#      --Added cig_patterns task
#    0.13 John Calley 3/11/21
#      --Fixed a problem in the gzipped output.
#    0.12 John Calley 3/8/21
#      --Added 'custom' task.
#      --improved some error messages
#      --made combine gzip if -o ends in .gz
#    0.11 John Calley 10/22/19
#      --Recent Dagman update made it illegal to have a '.' in a job name. 
#        We can have a . in a sample name that makes it into a job name. Fixed
#        this.
#    0.10 John Calley 3/29/19
#      --Several of these reports were pulling assay name out of the bam file
#      name. This fails for xenograft projects where the 'bam file' is
#      acatually a symlink to a file called 'native.bam' so all the assays
#      appear to be named 'native'. Fixed this by allowing a name to be passed
#      in directly (derived from sample2bam).
#    0.09 John Calley 9/27/18
#      --Now possible to get the various usage messages by leaving out all but
#      the -T argument.
#    0.08 John Calley 7/6/18
#      --Initial, partial and experimental implementation of CWL basing this
#      workflow. It works with the local, reference implementation (cwltool)
#      but has a lot of limitations:
#          -Config file relies on file system. Needs to be a CWL input
#          parameter.
#          -Only flagstat task is implemented
#          -output goes to CWD when the workflow is run.
#      See ToDo for more details.
#    0.07 John Calley 6/28/18
#      --First attempt to create a CWL workflow instead of a DAGMAN workflow.
#    0.06 John Calley 7/19/17
#      --Another rare case when the input bam is very small for dup_count
#      sometimes samtools sends nothing to stdout or stderr. We were dying in
#      this case, now we report 0 for everything (including the total number
#      of reads). This is not fully correct but I'm not sure what else to do.
#    0.05 John Calley 7/14/17
#      --tlen was messed up due to some last minte changes I had made in the
#      -r argument. Now fixed.
#    0.04 John Calley 7/7/17
#      --We weren't dealing correctly with the very rare case when rmdup finds
#      no duplicate reads. Now at least we don't die. We report 0 for the
#      number of dup reads and the proportion, which is correct. We also
#      report 0 for the total number of reads which is not correct but, given
#      the rarity of the occurrence I think this is OK.
#    0.03 John Calley 7/7/17
#      --Removed the -B bed file stuff that wasn't being used.
#      --Fixed some documentation.
#      --Added -s to support dup_counting for SE bam files.
#    0.02 John Calley 7/6/17
#      --Minor doc fix.
#    0.01 John Calley 7/5/17
#      --Hacked out of run_fqtools.pl v0.11, run_flagstat.pl v.0.10,
#      simple_tlen.pl v0.06, and dup scripts simple_dup.pl v0.01, make_disp.pl v0.01 and
#      make_dup_report.pl v0.01.
#      --The idea is that we have a bunch of simple reports that just operate
#      on all BAM files and then generate simple composite reports. Keeping
#      them separate leads to a lot of duplicate code so let's put them
#      together.
#      --Kept output file formats identical except that the title lines now
#      say Assay instead of Sample. Removed the 'project number' column from
#      dups output since this was only done for one comparison a long time
#      ago and would be easy to add after the fact and we have nothing
#      downstream that depends on this.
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
use JSON;
use FindBin;
use lib "$FindBin::Bin/../lib";
use transport qw(general_copy);

###ToDo
#    -Allow for sample level reports
#    -Allow for multiple report types in one run. This is particularly
#     important as we move to the cloud and the latency involved in retrieving
#     a BAM file increases.
#     To do this requires:
#         Combine the config files 
#         Somehow make one -o argument specify multiple output files (one for
#         each task).
#  - Add dagman config file to this workflow and source it from the config

my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my $num_s3_tries = 3;

our (
    $opt_o, $opt_T, $opt_l, $opt_K, $opt_r, $opt_e, $opt_n, $opt_d,
    $opt_u, $opt_m, $opt_P, $opt_c, $opt_b, $opt_f, $opt_N,
    $opt_w, $opt_i, $opt_t, $opt_x, $opt_s, $opt_g, $opt_q,
    $opt_S,
);

my $DEBUG = 0;

my %legal_tasks = (
    flagstat  => 1,
    idxstats  => 1,
    tlen      => 1,
    dup_count => 1,
    cig_patterns => 1,
    'custom'  => 1,
);
my $legal_tasks_str = join(', ', sort keys %legal_tasks);
my $def_range = 'chr1';
my $def_num_reads = 100_000;

#Cig_patterns config
my $cig_pat_n_resolution = 1000;
my $cig_pat_m_resolution = 10;
my $cig_pat_sid_max = 100;
my $top_n_patterns = 50;     #Show just the most common N patterns
my $min_pattern_count = 100; #don't report patterns with fewer occurrences

#NOTE: Intent is to add an argument that lets us pass a config in that allows
#for much more flexibly getting options down to the individual tools.
#Not sure if we should use -c for this? Or a separate argument?
my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o fn -c cfg -N dn -S tsk -f fn  [-b path] [-s] [-r rng] [-n #] [-w dn] [-l dn] [-P #] [-K #]
-o fn      Output file for final report.
           Will be gzipped if it ends in '.gz'.
-c cfg     Required HPC environment config file. Customized for Amazon
             cloud or brainiac, etc.
-f fn      File mapping assay names to bam files. Required.
-N dn      Path to location where dagman/condor files will be placed. End
           path is a name that will be used to identify the dag jobs. This
           will also be a directory at the indicated location which
           contains all the submit scripts and accessory files. Temporary
           files created as the job runs will also live here.
           Currently this must be file system addressable. It cannot be S3
           based.
-S tsk     Which analysis should be done. Required.
           Possible values are:
              $legal_tasks_str
           Currently, only one analysis can be specified at a time. It would be nice to 
           relax this.
           For 'custom' -b must be specified.
[-b path]  Path to the executable that should be used for a 'custom' analysis. Must
           take -o, -N, and bam arguments as per the other tasks.
[-s]       BAM file is single ended. This is required for dup_count on SE BAM files.
[-r rng]   A range of the BAM file to interogate.
           Default value is $def_range.
           Use ANY to just start at the beginning of the BAM file.
           NOTE: Currently only valid for the tlen task. We could expand this if needed.
[-n #]     Number of reads to look at. Default is $def_num_reads. Use -n 0 to count all reads.
           NOTE: Currently only valid for the tlen task.
[-q]       Suppress printing the condor_submit_dag message.
[-w dn]    Working directory where temporary results will be placed. If
            not specified the directory referenced by -N will be used.
            In the cloud this should be an S3 bucket. Locally this will
            usually just be the same as the -N directory (where the dag is
            stored).
[-l dn]    If specified, this will be the directory where the condor logs
            are stored. It is required by condor that this be local to
            the submit host (no NFS or S3). It defaults to [Global]log_dn in
            the config file.

[-P #]     Priority for the job, bigger is better.
[-K #]     Set -K 1 for basic cleanup. Delete all intermediate result files 
              when the job completes.
	        Set -K2 for complete cleanup, delete all intermediate results (as above)
	         but also delete all the stderr stdout and sub-task logs files. Note that
	         we cannot delete the overall dagman log file since (I presume) this would 
	         confuse dagman. We (almost) always delete empty stderr and stdout files.
            Set -K -1 for do no cleanup at all (including no cleanup of empty
             files and directories. This is necessary when executed as a spliced
             in DAG.
END_USAGE

my $flagstat_usage = <<"END_USAGE";
$0  -T flagstat -o fn [-N nm] in_fn
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous (doesn't work for xenograft projects).

in_fn is a bam file
END_USAGE

my $cig_patterns_usage = <<"END_USAGE";
$0  -T cig_patterns -o fn [-N nm] in_fn
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous (doesn't work for xenograft projects).

in_fn is a bam file

Report on the lengths of CIGAR ops
    M will be binned by 10
    N will be binned by 1000
    SID will max out at 100
Report on the number of each CIGAR op in a CIGAR
   How many DSINM are seen in a single CIGAR
Report on the top 100 full cigar patterns
END_USAGE

my $idxstats_usage = <<"END_USAGE";
$0  -T idxstats -o fn [-N nm] in_fn
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous (doesn't work for xenograft projects).

in_fn is a bam file
END_USAGE

my $tlen_usage = <<"END_USAGE";
$0  -T tlen [-r rng] [-n #] [-N nm] -o fn in_fn
[-r rng]   --Only assess tlen in the indicated range. Default is $def_range.
[-n #]     --Only assess tlen based on the first N aligned reads. Default is $def_num_reads.
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous (doesn't work for xenograft projects).

in_fn is a bam file
END_USAGE

my $dup_count_usage = <<"END_USAGE";
$0  -T dup_count [-s] [-N nm] -o fn in_fn
[-s]       BAM file is single ended. This is required for SE BAM files.
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous (doesn't work for xenograft projects).

in_fn is a bam file
END_USAGE

my $custom_usage = <<"END_USAGE";
$0  -T custom [-N nm] -o fn in_fn
[-N nm]    --Assay name to be reported. If not given will be derived from the
             input filename which is dangerous.

in_fn is a bam file
END_USAGE


my $combine_usage = <<"END_USAGE";
$0  -T combine -S task -c cfg  -o fn in_fn

in_fn is a file containing pathnames of all result files.
The format of in_file may simply be one pathname per line or, if its extension is
'.json' it is assumed to be a JSON array object where each array element is a hash with the
'location' key being a URI referencing the files to be combined. For the moment we only accept 
a File// URI but the intention would be to broaden this in the future to include S3 and other
remote URIs.

Results may be any of the legal tasks (flagstat, idxstats, etc), but they must
all be of the same type and the type must be given by -S.

END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman workflow to accomplish the indicated tasks.
    flagstat         --Run flagstat on a single bam file.
    cig_patterns     --Run cig_patterns on a single bam file.
    idxstats         --Run idxstats report on a single bam file.
    tlen             --Run tlen (fragment length) report on a single bam file.
    dup_count        --Run duplicate read report on a single bam file.
    combine          --Combine all the individual flagstat/tlen/dup_count/etc 
                       results into a final report.

For detail on an individual subtask: 
 $0 -T <task>

END_USAGE

if (!getopts('c:o:T:l:K:f:P:N:w:R:qn:S:sr:b:')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}


$opt_r //= $def_range;
if ($opt_r eq 'ANY') {
    $opt_r = '';
}
$opt_n //= $def_num_reads;

my %config;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
}
my $local_dn = $config{Global}{local_dn} || Cwd::getcwd();

#my $local_dn  = $config{Global}{local_dn} || '';
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR} || '';
$opt_l ||= $config{Global}{log_dn} || '';
my $sam_bin     = $config{Global}{sam_bin}     || '';
$sam_bin = abs_path($sam_bin);
my $sandbox_bin = $config{Global}{sandbox_bin} || '';
my $s3cmd_bin   = $config{Global}{s3cmd_bin}   || '';
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg}   || '';


if ($opt_T eq 'prep') {
    if (   !defined $opt_o
            or !defined $opt_N
            or !defined $opt_S
            or !defined $opt_f)
    {
        die "$prep_usage\n\nFor -T prep, -o, -N, -S, and -f are required.\n";
    }
}
elsif ($opt_T eq 'flagstat') {

    #$0  -T flagstat -o fn -c cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$flagstat_usage\n\nFor -T flagstat, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'cig_patterns') {

    #$0  -T cig_patterns -o fn -c cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$cig_patterns_usage\n\nFor -T cig_patterns, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'idxstats') {

    #$0  -T idxstats -o fn -c cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$idxstats_usage\n\nFor -T idxstats, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'tlen') {

    #$0  -T tlen -o fn [-N nm] [-r rng] -c cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$tlen_usage\n\nFor -T tlen, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'dup_count') {

    #$0  -T dup_count -o fn [-s] [-N nm] -c cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$dup_count_usage\n\nFor -T dup_count, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -S task -c cfg  in_fn

    if (!$opt_o or !$opt_S or $#ARGV != 0) {
        die
"$combine_usage\n\nFor -T combine, -o, -S, and one filename are required.\n";
    }
}
else {
    die "$usage\n\nExpected -T to be one of: prep, fastx, kmer, length, or combine. "
      . "Got $opt_T\n";
}


my $cur_priority = $opt_P || 0;

if (!$opt_c) {
    die "$usage\n\n-c is always required.\n";
}

if ($opt_T eq 'prep') {

#$0 -T prep  -o dn -c cfg  -N dn -S tsk [-w dn] [-l dn] -f fn [-P #] [-K #]

    my $bam_fn = $opt_f;

    my $local_bam_fn;
    if ($bam_fn =~ m/^S3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
        close $tmp_fh;
        general_copy($bam_fn, $tmp_fn);
        $local_bam_fn = $tmp_fn;
    }
    else {
        $local_bam_fn = abs_path($bam_fn);
    }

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

    #   Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!). Stopped";

    my $rep_list_fn;
    my %smpl2info;

    if ($opt_S eq 'flagstat') {
       #Set up individual flagstat jobs
        my $data_flagstat_dn = "$data_work_dn/flagstat";
        $to_clean{clean}{$data_flagstat_dn} = 1;
        mkpath($data_flagstat_dn) unless $s3_data_work_dn;
        my $io_flagstat_dn = "$work_dn/flagstat.dir";
        $to_clean{clean_if_empty}{$io_flagstat_dn} = 1;
        mkpath($io_flagstat_dn);
        my $log_flagstat_dn = "$work_dn/flagstat.dir";
        mkpath($log_flagstat_dn);
        my $flagstat_sub_fn = "$work_dn/flagstat.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of flagstat report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/flagstat_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, $fn) = split(/\t/, $line);
            my $flagstat_out = "$data_flagstat_dn/${smpl}";
            my $job_nm    = "flagstat_${smpl}";
            $job_nm =~ s/\./_/g;
            push @{ $smpl2info{$smpl}{flagstat_jobs} }, $job_nm;
            print {$rfh} "$flagstat_out\n";

            print {$dfh} "JOB $job_nm $flagstat_sub_fn DIR $io_flagstat_dn\n";
            print {$dfh} "VARS $job_nm out=\"$flagstat_out\" job_name=\"$job_nm\" "
                . "in=\"$fn\" name=\"$smpl\"\n";
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $flagstat_sub_fn
          or die "Unable to open file $flagstat_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_flagstat_dn/error.\$(job_name)
output    =  $io_flagstat_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{flagstat_submit}
arguments = -T flagstat -o \$(out) -c $opt_c -N \$(name)  \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end flagstat

    if ($opt_S eq 'cig_patterns') {
       #Set up individual cig_patterns jobs
        my $data_cig_patterns_dn = "$data_work_dn/cig_patterns";
        $to_clean{clean}{$data_cig_patterns_dn} = 1;
        mkpath($data_cig_patterns_dn) unless $s3_data_work_dn;
        my $io_cig_patterns_dn = "$work_dn/cig_patterns.dir";
        $to_clean{clean_if_empty}{$io_cig_patterns_dn} = 1;
        mkpath($io_cig_patterns_dn);
        my $log_cig_patterns_dn = "$work_dn/cig_patterns.dir";
        mkpath($log_cig_patterns_dn);
        my $cig_patterns_sub_fn = "$work_dn/cig_patterns.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of cig_patterns report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/cig_patterns_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, $fn) = split(/\t/, $line);
            my $cig_patterns_out = "$data_cig_patterns_dn/${smpl}";
            my $job_nm    = "cig_patterns_${smpl}";
            $job_nm =~ s/\./_/g;
            push @{ $smpl2info{$smpl}{cig_patterns_jobs} }, $job_nm;
            print {$rfh} "$cig_patterns_out\n";

            print {$dfh} "JOB $job_nm $cig_patterns_sub_fn DIR $io_cig_patterns_dn\n";
            print {$dfh} "VARS $job_nm out=\"$cig_patterns_out\" job_name=\"$job_nm\" "
                . "in=\"$fn\" name=\"$smpl\"\n";
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $cig_patterns_sub_fn
          or die "Unable to open file $cig_patterns_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_cig_patterns_dn/error.\$(job_name)
output    =  $io_cig_patterns_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{cig_patterns_submit}
arguments = -T cig_patterns -o \$(out) -c $opt_c -N \$(name)  \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end cig_patterns


    if ($opt_S eq 'idxstats') {
       #Set up individual idxstats jobs
        my $data_idxstats_dn = "$data_work_dn/idxstats";
        $to_clean{clean}{$data_idxstats_dn} = 1;
        mkpath($data_idxstats_dn) unless $s3_data_work_dn;
        my $io_idxstats_dn = "$work_dn/idxstats.dir";
        $to_clean{clean_if_empty}{$io_idxstats_dn} = 1;
        mkpath($io_idxstats_dn);
        my $log_idxstats_dn = "$work_dn/idxstats.dir";
        mkpath($log_idxstats_dn);
        my $idxstats_sub_fn = "$work_dn/idxstats.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of idxstats report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/idxstats_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $idxstats_out = "$data_idxstats_dn/${smpl}-$i";
                my $job_nm    = "idxstats_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{idxstats_jobs} }, $job_nm;
                print {$rfh} "$idxstats_out\n";

                print {$dfh} "JOB $job_nm $idxstats_sub_fn DIR $io_idxstats_dn\n";
                print {$dfh} "VARS $job_nm out=\"$idxstats_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" name=\"$smpl\"\n";
            }
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $idxstats_sub_fn
          or die "Unable to open file $idxstats_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_idxstats_dn/error.\$(job_name)
output    =  $io_idxstats_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{idxstats_submit}
arguments = -T idxstats -o \$(out) -c $opt_c  -N \$(name) \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end idxstats

    if ($opt_S eq 'tlen') {
       #Set up individual tlen jobs
        my $data_tlen_dn = "$data_work_dn/tlen";
        $to_clean{clean}{$data_tlen_dn} = 1;
        mkpath($data_tlen_dn) unless $s3_data_work_dn;
        my $io_tlen_dn = "$work_dn/tlen.dir";
        $to_clean{clean_if_empty}{$io_tlen_dn} = 1;
        mkpath($io_tlen_dn);
        my $log_tlen_dn = "$work_dn/tlen.dir";
        mkpath($log_tlen_dn);
        my $tlen_sub_fn = "$work_dn/tlen.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of tlen report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/tlen_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $tlen_out = "$data_tlen_dn/${smpl}-$i";
                my $job_nm    = "tlen_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{tlen_jobs} }, $job_nm;
                print {$rfh} "$tlen_out\n";

                print {$dfh} "JOB $job_nm $tlen_sub_fn DIR $io_tlen_dn\n";
                print {$dfh} "VARS $job_nm out=\"$tlen_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" name=\"$smpl\"\n";
            }
        }
        close $fh;
        close $rfh;

        my $opt_args = '';
        if ($opt_r) {
            $opt_args = "-r $opt_r";
        }
        open my $gsfh, '>', $tlen_sub_fn
          or die "Unable to open file $tlen_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_tlen_dn/error.\$(job_name)
output    =  $io_tlen_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{tlen_submit}
arguments = -T tlen -o \$(out) -c $opt_c -N \$(name) $opt_args \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end tlen

    if ($opt_S eq 'dup_count') {
       #Set up individual dup_count jobs
        my $data_dup_count_dn = "$data_work_dn/dup_count";
        $to_clean{clean}{$data_dup_count_dn} = 1;
        mkpath($data_dup_count_dn) unless $s3_data_work_dn;
        my $io_dup_count_dn = "$work_dn/dup_count.dir";
        $to_clean{clean_if_empty}{$io_dup_count_dn} = 1;
        mkpath($io_dup_count_dn);
        my $log_dup_count_dn = "$work_dn/dup_count.dir";
        mkpath($log_dup_count_dn);
        my $dup_count_sub_fn = "$work_dn/dup_count.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of dup_count report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/dup_count_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $dup_count_out = "$data_dup_count_dn/${smpl}-$i";
                my $job_nm    = "dup_count_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{dup_count_jobs} }, $job_nm;
                print {$rfh} "$dup_count_out\n";

                print {$dfh} "JOB $job_nm $dup_count_sub_fn DIR $io_dup_count_dn\n";
                print {$dfh} "VARS $job_nm out=\"$dup_count_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" name=\"$smpl\"\n";
            }
        }
        close $fh;
        close $rfh;
        my $opt_arg = '';
        if ($opt_s) {
            $opt_arg = '-s';
        }

        open my $gsfh, '>', $dup_count_sub_fn
          or die "Unable to open file $dup_count_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_dup_count_dn/error.\$(job_name)
output    =  $io_dup_count_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{dup_count_submit}
arguments = -T dup_count -o \$(out) -c $opt_c  -N \$(name)$opt_arg \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end dup_count


    if ($opt_S eq 'custom') {
        if (!$opt_b or !-s $opt_b) {
            die "$usage\n-b must be provided for a custom analysis. Stopped";
        }
        $opt_b = abs_path($opt_b);
       #Set up individual custom jobs
        my $data_custom_dn = "$data_work_dn/custom";
        $to_clean{clean}{$data_custom_dn} = 1;
        mkpath($data_custom_dn) unless $s3_data_work_dn;
        my $io_custom_dn = "$work_dn/custom.dir";
        $to_clean{clean_if_empty}{$io_custom_dn} = 1;
        mkpath($io_custom_dn);
        my $log_custom_dn = "$work_dn/custom.dir";
        mkpath($log_custom_dn);
        my $custom_sub_fn = "$work_dn/custom.submit";

        $rep_list_fn = "$work_dn/custom_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_bam_fn
          or die
          "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $custom_out = "$data_custom_dn/${smpl}-$i";
                my $job_nm    = "custom_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{custom_jobs} }, $job_nm;
                print {$rfh} "$custom_out\n";

                print {$dfh} "JOB $job_nm $custom_sub_fn DIR $io_custom_dn\n";
                print {$dfh} "VARS $job_nm out=\"$custom_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" name=\"$smpl\"\n";
            }
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $custom_sub_fn
          or die "Unable to open file $custom_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_custom_dn/error.\$(job_name)
output    =  $io_custom_dn/out.\$(job_name)
executable = $opt_b
priority = $cur_priority
notification = never

$config{condor}{custom_submit}
arguments = -o \$(out) -c $opt_c  -N \$(name) \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end custom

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

#Note: log file must be non-NFS local to submit host.
#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_combine_dn/error
output    =  $io_combine_dn/out
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{combine_submit}
arguments = -T combine -S $opt_S -o \$(out_fn) -c $opt_c $rep_list_fn
queue
END_SUBMIT
    close $bsfh;

    my $combine_job = "combine_$opt_S";
    print {$dfh} "JOB $combine_job $combine_sub_fn DIR $io_combine_dn\n";
    print {$dfh} "VARS $combine_job out_fn=\"$opt_o\" job_name=\"$combine_job\"\n";
    foreach my $smpl (keys %smpl2info) {
        foreach my $job (@{ $smpl2info{$smpl}{flagstat_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
        foreach my $job (@{ $smpl2info{$smpl}{cig_patterns_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
        foreach my $job (@{ $smpl2info{$smpl}{idxstats_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
        foreach my $job (@{ $smpl2info{$smpl}{tlen_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
        foreach my $job (@{ $smpl2info{$smpl}{dup_count_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
        foreach my $job (@{ $smpl2info{$smpl}{custom_jobs} }) {
            print {$dfh} "Parent $job Child $combine_job\n";
        }
    }

    #Set up cleanup, if requested
    my $log_clean_dn = "$work_dn/clean.dir";
    mkpath($log_clean_dn);
    if (!$opt_K or $opt_K != -1) {

        #Set up cleanup, if requested

        my @fs_to_delete_if_empty;
        foreach my $fn (keys %{ $to_clean{clean_if_empty} }) {
            push @fs_to_delete_if_empty, $fn;
        }
        if (@fs_to_delete_if_empty) {
            my $clean_jn     = 'fsclean_empty';
            my $clean_sub_fn = "$work_dn/fsclean_empty.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            print {$dfh} "Parent $combine_job Child $clean_jn\n";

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

    if ($opt_K) {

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

        if (@s3_to_delete) {
            my $clean_jn     = 's3clean';
            my $clean_sub_fn = "$work_dn/s3clean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            print {$dfh} "Parent $combine_job Child $clean_jn\n";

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
            print {$dfh} "Parent $combine_job Child $clean_jn\n";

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
            . "$bin_root/../util/condor/sub_edit.py -c $ENV{AWS_COSTCENTER} -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n"
          . "condor_submit_dag -notification never $dag_fn\n";
    }
    exit;
}
elsif ($opt_T eq 'flagstat') {

    # -T flagstat  -c cfg -n # -o fn fn

    my $in_fn   = shift;
    my $nm = $opt_N;
    if (!$nm) {
        ($nm = $in_fn) =~ s/.*\///;
        $nm =~ s/\.bam//;
    }
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $s3_out    = 0;
    my $local_out = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_out = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }
    #this is the line that causes an error
    my ($tmp_ofh, $tmp_ofn) = tempfile(UNLINK => 1, DIR => $local_dn);
    close $tmp_ofh;

    my $cmd = "samtools flagstat $in_fn >$tmp_ofn";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";

   open my $ofh, '>', $local_out
      or die "Unable to open file $local_out for writing ($!). Stopped";

    my @titles = qw(TotalReads DuplicateReads MappedReads PairedInputReads TotalRead1 TotalRead2
                    ProperlyPaired BothEndsMapped Singletons
                    MappedToDiffChromosomes MappedToDiffChromosomes(MapQ>=5));
    print {$ofh} join("\t", 'Assay', @titles), "\n";

    open my $fh, '<', $tmp_ofn
        or die "Unable to open file $tmp_ofn for reading ($!). Stopped";
    my %info;
    while (my $line = <$fh>) {
        if ($line =~ m/^(\d+).*\sin total/) {
            $info{TotalReads} = $1;
        } elsif ($line =~ m/^(\d+).*with mate mapped to a diff/) {
            my $val = $1;
            if ($line =~ m/mapq/i) {
                $info{'MappedToDiffChromosomes(MapQ>=5)'} = $val;
            } else {
                $info{MappedToDiffChromosomes} = $val;
            }
        } elsif ($line =~ m/^(\d+).*with itself and mate/) {
            $info{BothEndsMapped} = $1;
        } elsif ($line =~ m/^(\d+).*mapped/) {
            $info{MappedReads} = $1;
        } elsif ($line =~ m/^(\d+).*properly paired/) {
            $info{ProperlyPaired} = $1;
        } elsif ($line =~ m/^(\d+).*duplicates/) {
            $info{DuplicateReads} = $1;
        } elsif ($line =~ m/^(\d+).*read1/) {
            $info{TotalRead1} = $1;
        } elsif ($line =~ m/^(\d+).*read2/) {
            $info{TotalRead2} = $1;
        } elsif ($line =~ m/^(\d+).*paired in sequencing/) {
            $info{PairedInputReads} = $1;
        }
    }
    print {$ofh} join("\t", $nm, map {$info{$_}||0} @titles), "\n";
    close $ofh;


    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'cig_patterns') {

    # -T cig_patterns  -c cfg -n # -o fn fn

    my $in_fn   = shift;
    my $nm = $opt_N;
    if (!$nm) {
        ($nm = $in_fn) =~ s/.*\///;
        $nm =~ s/\.bam//;
    }
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $s3_out    = 0;
    my $local_out = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_out = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    my ($tmp_ofh, $tmp_ofn) = tempfile(UNLINK => 1, DIR => $local_dn);
    close $tmp_ofh;

    do_cig_patterns( $in_fn, $nm, $local_out);

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'idxstats') {

    # -T idxstats  -c cfg -n # -o fn fn

    my $in_fn   = shift;
    my $nm = $opt_N;
    if (!$nm) {
        ($nm = $in_fn) =~ s/.*\///;
        $nm =~ s/\.bam//;
    }
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $s3_out    = 0;
    my $local_out = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_out = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    my ($tmp_ofh, $tmp_ofn) = tempfile(UNLINK => 1, DIR => $local_dn);
    close $tmp_ofh;
    my $cmd = "$sam_bin idxstats $in_fn >$tmp_ofn";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";

    open my $ofh, '>', $local_out
      or die "Unable to open file $local_out for writing ($!). Stopped";

    my @titles = qw(Contig ContigClass ContigLength NumAlignments);
    open my $fh, '<', $tmp_ofn
      or die "Unable to open file $tmp_ofn for reading ($!). Stopped";
    print {$ofh} join("\t", 'Assay', @titles), "\n";
    while (my $line = <$fh>) {
        chomp $line;
        my ($ctg, $ctg_len, $num_aln, $num_unm) = split(/\t/, $line);
        my $class = 'other';
        if ($ctg =~ m/^chr\d+/ or $ctg =~ m/^\d+$/) {
            $class = 'autosomal';
        } elsif ($ctg eq 'chrM' or $ctg eq 'MT') {
            $class = 'mitochondrial';
        } elsif ($ctg eq 'chrX' or $ctg eq 'X' or $ctg eq 'chrY' or $ctg eq 'Y') {
            $class = 'sex';
        }
        if ($num_aln) {
            print {$ofh} join("\t", $nm, $ctg, $class, $ctg_len, $num_aln), "\n";
        }
    }

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'tlen') {

    # -T tlen  -c cfg -r rng -n # -o fn fn

    my $in_fn   = shift;
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $nm = $opt_N;
    if (!$nm) {
        ($nm = $in_fn) =~ s/.*\///;
        $nm =~ s/\.bam//;
    }

    my $s3_out    = 0;
    my $local_out = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_out = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }
    open my $ofh, '>', $local_out
        or die "Unable to open file $local_out for writing ($!). Stopped";
    print {$ofh} "Assay\tMaxBin\tCount\tProperlyPaired\tIsLargest\n";
    my $cmd = "samtools view $in_fn $opt_r|cut -f2,9,12-";
    my %counts;
    my $bin_size = 25;
    my $max_bin = 2000;
    my %max_count;
    my $rd_cnt = 0;
    open my $fh, "$cmd|"
       or die "Unable to open cmd $cmd ($!). Stopped";
   my $tot_cnt = 0;
   LINE:
    while (my $line = <$fh>) {
        chomp $line;
        my ($flags, $tlen, @tags) = split(/\t/, $line);
        next LINE if ($tlen < 0);
        next LINE if ($flags & 0x100); #secondary alignment
        next LINE if ($flags & 0x80);  #just look at read #1 from a fragment
        next LINE if ($flags & 0x8);   #Skip if only one read is mapped
        #Skip reads with more than one alignment.
        TAG:
        foreach my $tag (@tags) {
            if ($tag =~ m/NH:i:([0-9]+)/) {
                next LINE if ($1 > 1);
                last TAG;
            }
        }
             
        my $pp = 'True';
        if (!($flags & 0x2)) {
            $pp = 'False';
        }
        my $bin = int($tlen/$bin_size)  * $bin_size;
        if ($bin >= $max_bin) {
            $bin = $max_bin;
        }
        $counts{$bin}{$pp}++;
        if ($bin != $max_bin and $counts{$bin}{$pp} > ($max_count{$pp}||0)) {
            $max_count{$pp} = $counts{$bin}{$pp};
        }
        $tot_cnt++;
        last if ($opt_n and ++$rd_cnt > $opt_n);
    }
    close $fh;
    #warn "TotCnt=$tot_cnt\n";

    foreach my $bin (sort {$a<=>$b} keys %counts) {
        foreach my $pp (keys %{$counts{$bin}}) {
            my $is_max = 'False';
            my $count = $counts{$bin}{$pp} || 0;
            if ($count == $max_count{$pp}) {
                $is_max = 'True';
            }
            print {$ofh} "$nm\t$bin\t$count\t$pp\t$is_max\n";
        }
    }
    close $ofh;


    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'dup_count') {

    # -T dup_count  -c cfg [-s] -o fn fn

    my $in_fn   = shift;
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn = abs_path($in_fn);
    }

    my $nm = $opt_N;
    if (!$nm) {
        ($nm = $in_fn) =~ s/.*\///;
        $nm =~ s/\.bam//;
    }

    my $s3_out    = 0;
    my $local_out = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp_fh;
        $local_out = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    my ($tmp_bfh, $tmp_bfn) = tempfile(DIR => '.', UNLINK => !$DEBUG);
    close $tmp_bfh;

    my ($tmp_ofh, $tmp_ofn) = tempfile(DIR => '.', UNLINK => !$DEBUG);
    close $tmp_ofh;

    #This is an awful hack. Run rmdup, keep the final counts that it prints
    #to stderr and toss the output BAM file
    my $opt_arg = '';
    if ($opt_s) {
        $opt_arg = '-s';
    }
    my $cmd = "samtools rmdup $opt_arg $in_fn $tmp_bfn >$tmp_ofn 2>&1";
    if ($DEBUG) {
        warn "executing CMD = $cmd\n";
    }
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";

    $cmd = "tail -1 $tmp_ofn>$local_out";
    if ($DEBUG) {
        warn "executing CMD = $cmd\n";
    }
    (system($cmd) == 0)
       or die "Unable to execute cmd $cmd ($!). Stopped";

   open my $ofh, '>', $local_out
       or die "Unable to open file $local_out for writing ($!). Stopped";

    print {$ofh} "Assay\tDuplicates\tReads\tPropDuplicate\n";
    my $result_ln =  `tail -1 $tmp_ofn`;
    if ($result_ln =~ m/\s(\d+)\s\/\s(\d+)\s=\s([0-9.]+) in library/) {
        my ($dup, $tot, $prop) = ($1, $2, $3);
        print {$ofh} "$nm\t$dup\t$tot\t$prop\n";
    } elsif ($result_ln =~ m/processing reference/ or !$result_ln) {
        #Very occasionally we have no duplicates at all and samtools doesn't
        #report anything in these cases. We don't know the total number of
        #reads but we'll just report 0 for everything.
        print {$ofh} "$nm\t0\t0\t0\n";
    } else {
        die "Unexpected rmdup results: $result_ln. Stopped";
    }

    

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}






elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -S task -c cfg -n # in_fn
    #This input file is never on S3, though the component
    #files may be.
    #
    #All input files are presumed to have complete title lines. We just
    #concatenate with only a single title line.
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
    if ($in_fn =~ m/\.json$/) {
        #Our input is a file of JSON
        my $json_str = `cat $in_fn`;
        $json_str =~ s/^json=//;
        my $jref = decode_json($json_str);
        foreach my $href (@$jref) {
            my $path = $href->{path};
            push @in_fns, $path;
        }
    } else {
        #Our input is a simple test file of pathnames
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
    }


    my $heads = 0;
    my $ofh;
    if ($opt_o =~ m/\.gz$/) {
        open $ofh, "|gzip -c >$local_ofn"
          or die "Unable to open file $local_ofn for writing with gzip ($!). Stopped";
    } else {
        open $ofh, '>', $local_ofn
          or die "Unable to open file $local_ofn for writing ($!). Stopped";
    }
    foreach my $fn (@in_fns) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!). Stopped";
        my $title_str = <$fh>;
        if (!$heads) {
            print {$ofh} $title_str;
            $heads = 1;
        }
        while (my $line = <$fh>) {
            print {$ofh} "$line";
        }
    }
    close $ofh;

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
else {
    die "Impossible to get here. Stopped";
}
exit;

sub do_cig_patterns {
    my ($in_bam, $asy_name, $ofn) = @_;

    my %counts;
    my %patterns;
    open my $fh, "$sam_bin view -F 0x4 $in_bam|cut -f6|"
       or die "Unable to open $in_bam for reading with $sam_bin ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        foreach my $sub ($line =~ m/(\d+[SMIDN])/g)  {
            if ($sub =~ m/(\d+)([SMIDN])/) {
                my ($cnt, $action) = ($1, $2);
                my $bin = $cnt;
                if ($action eq 'M') {
                    $bin = int($1/$cig_pat_m_resolution) * $cig_pat_m_resolution;
                } elsif ($action eq 'N') {
                    $bin = int($1/$cig_pat_n_resolution) * $cig_pat_n_resolution;
                } else {
                    #S, I, D
                    if ($cnt > $cig_pat_sid_max) {
                        $bin = $cig_pat_sid_max;
                    }
                }
                $counts{Length}{$action}{$bin}++;
            }
        }
        #Larger patterns, total number of each action in a cigar
        (my $act_only = $line) =~ s/\d+//g;
        $patterns{$act_only}++;
        foreach my $act ('I', 'D', 'S', 'N', 'M') {
            my $cnt = ($act_only =~ s/$act//g)||0;
            $counts{Count}{$act}{$cnt}++;
        }
    }
    

    open my $ofh, '>', $ofn
        or die "Unable to open file $ofn for writing ($!). Stopped";
    print {$ofh} "assay.id\tClass\tCigarCode\tBin\tCount\n";
    foreach my $class (sort keys %counts) {
        foreach my $code (sort keys %{$counts{$class}}) {
            foreach my $bin (sort {$a<=>$b} keys %{$counts{$class}{$code}}) {
                print {$ofh} join("\t", $asy_name, $class, $code, $bin, $counts{$class}{$code}{$bin}), "\n";
            }
        }
    }
    #We only keep info on the to 50 most common patterns
    my @sorted_patterns = sort {$patterns{$b}<=>$patterns{$a}} keys %patterns;
    my $other = 0;
    if (scalar @sorted_patterns > $top_n_patterns) {
        $other = sum(map {$patterns{$_}} @sorted_patterns[$top_n_patterns..$#sorted_patterns]);
    }
    my $class = "Top${top_n_patterns}Patterns"; 
    my $max_pat_idx = min($top_n_patterns-1,$#sorted_patterns);
    foreach my $i (0..$max_pat_idx) {
        my $pat = $sorted_patterns[$i];
        my $cnt = $patterns{$pat};
        if ($cnt >= $min_pattern_count) {
            print {$ofh} join("\t", $asy_name, $class, $sorted_patterns[$i],
                                    '', $patterns{$sorted_patterns[$i]} ), "\n";
        } else {
            $other += $cnt;
        }
    }
    if ($other) {
        print {$ofh} join("\t", $asy_name, $class, 'Other', '', $other), "\n";
    }
    close $ofh;
}
    

