#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  run_fqtools.pl
#
#        USAGE:  ./run_fqtools.pl
#
#  DESCRIPTION: Run the fastx base quality analysis tool on a set of fastq
#  files and generate a combined report.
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
#    0.28 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.27 John Calley 9/14/23
#      --Added checking move return value for success.
#    0.26 John Calley 6/4/23
#      --Fixed a warn usage
#    0.25 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.24 John Calley 12/12/22
#      --Noted that -O is an Input file to the merge process in the usage
#      notes. Not sure why I chose -O which sounds like an output...
#    0.23 John Calley 11/30/21
#      --Added default base quality of 33, default kmer length of 6.
#    0.22 John Calley 11/10/21
#      --Added getting -F from prep into the call to length
#    0.21 John Calley 10/28/21
#      --Added -F to operate on fasta files instead of FQ files (when
#      appropriate!)
#      --Currently only legal with length
#    0.20 John Calley 8/5/21
#      --Another hack to avoid a fastx segmentation fault if input sequences
#      are longer than 2K
#    0.19 John Calley 2/25/21
#      --Hack to avoid a buffer over-flow in fastx. Ideally we'd move to a
#      newer tool, but that means updating downstream stuff at the same time.
#      For the moment just limiting the number of reads processed to 2^31.
#      Also have requested that latest version of fastx be installed as it
#      appears this bug may have been fixed.
#    0.18 John Calley 11/18/19
#      -- -R has been deprecated and ignored for a long time. Made it illegal.
#    0.17 John Calley 10/22/19
#      --Recent Dagman update made it illegal to have a '.' in a job name. 
#        We can have a . in a sample name that makes it into a job name. Fixed
#        this.
#    0.16 John Calley 2/20/19
#      -Removed some redundant job_name definitions
#    0.15 John Calley 4/5/18
#      --Found that fqtools is silently failing sometimes when you give it an
#      uncompressed fastq file. Adding an explicit format flag seems to fix
#      the problem.
#    0.14 John Calley 1/2/18
#      --Changed kmer final report headers to 'Kmer\tCount instead of
#      'frequency'. Not sure why frequency is in the original.
#    0.13 John Calley 10/27/17
#      --Added -fastq_qmax to usearch call so that it doesn't choke on newer
#      Illumina fastq files.
#    0.12 John Calley 10/9/17
#      --Added merge_fq task
#    0.11 John Calley 10/21/16
#      --We need simple wrappers for a couple of other basic tools that
#      operate on fastq files so I'm going to put them here. kmer and length
#      reports. Change the name of the script from run_fastx to run_fqtools to
#      indicate the increased generality.
#      --Removed docs for -R and added a warning if it is used since it's been
#      gone for a long time.
#    0.10 John Calley 6/13/16
#      --Continued getting rid of log_dn (it caused the problem I was
#      attempting to fix below).
#    0.09 John Calley 6/11/16
#      --It was possible for log_clean_dn to not exist. I think I fixed this.
#    0.08 John Calley 6/8/16
#      --Added DIR to clean jobs as we were running into problems with the
#      condor-SGE bridge writing to random directories (and sometimes
#      failing).
#      --Also, added job_name to tasks that didn't have it defined, since this
#      is used by the condor-sge bridge to put human readable job names on the
#      SGE jobs.
#      --Removed log files from submit files since these are no longer
#      --Added reminder to run sub_edit.py if appropriate.
#      required by condor.
#    0.07 John Calley 6/29/15
#      --Switched to using standard dagman variable JOB in submit files.
#      Needed by SGE bridge.
#    0.06 John Calley 3/17/15
#      --Switched to using $fastx_qual_bin instead of depending on path
#    0.05 John Calley 2/19/15
#      --Moved transport.pm to ../lib
#    0.04 John Calley 12/28/14
#      --Switched to using transport.pm instead of local copies.
#    0.03 John Calley 4/25/13
#      --made use of reserve_copy be fatal
#      --Added missing 'notification = never' to clean submit files.
#    0.02 John Calley 4/15/13
#      --Somehow had missed implementing 'clean_if_empty' here. Did this, with
#      the -1 over-ride.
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

my $DEBUG = 0;

our (
    $opt_o, $opt_T, $opt_l, $opt_K, $opt_r, $opt_e, $opt_n, $opt_d,
    $opt_u, $opt_m, $opt_C, $opt_P, $opt_c, $opt_b, $opt_f, $opt_N,
    $opt_w, $opt_i, $opt_t, $opt_x, $opt_s,  $opt_g, $opt_q,
    $opt_S, $opt_p, $opt_O, $opt_F,
);

my %legal_tasks = (
    fastx  => 1,
    kmer   => 1,
    length => 1,
    merge_fq => 1,
);

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o fn -c cfg -C cfg [-F] -N dn  [-n #] [-w dn] [-l dn] -f fn [-P #] [-K #]
-o fn      Output file for final report.
[-O fn]    For merge_fq, in addition to the report, we generate a merged fq file for each 
           input pair of files. This file is a tab-delimited text file with two columns. The 
           first column is a sample id that much match the sample ids in the -f file. The second
           column is the path to the merged result file for that sample. It will always be 
           a gzipped fq file so the file name should reflect this. Note that this is an input
           to the merge process.
[-F]       Input is fastA, not fastQ (with a single line of sequence)
           Currently only legal for the length task
-c cfg     Required HPC environment config file. Customized for Amazon
             cloud or brainiac, etc.
-C cfg     Required config file.
            Contains settings that specify how to do the requested tasks.
-f fn      File mapping sample names to fastq files. Required.
-N dn      Path to location where dagman/condor files will be placed. End
            path is a name that will be used to identify the dag jobs. This
            will also be a directory at the indicated location which
            contains all the submit scripts and accessory files. Temporary
            files created as the job runs will also live here.
            Currently this must be file system addressable. It cannot be S3
            based.
[-S lst]   Which analysis should be done.
           The default is -S fastx
           Other alternatives are -S kmer, -S merge_fq and -S length.
           Only one analysis can be specified at a time.
[-q]       Suppress printing the condor_submit_dag message.
[-n #]     For fastx and merge_fq,this is the base quality offset (64 for illumina, 33 for sanger).
           Default is 33
           For kmer, this is the kmer length (default is 6).
           Both may be set in the -C config file.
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

my $fastx_usage = <<"END_USAGE";
$0  -T fastx -c cfg  -n # -C Cfg -o fn in_fn
-n #   --This is the base quality offset (64 for illumina, 33 for sanger).
         Default is 33.

in_fn is a fastq file (gzipped or not)
END_USAGE

my $merge_fq_usage = <<"END_USAGE";
$0  -T merge_fq -c cfg  -n # -C Cfg -o fn in_fq1 in_fq2
-n #   --This is the base quality offset (64 for illumina, 33 for sanger).
         Default is 33.
-o fn  --This is the location of output FQ file that will contain the successfully 
         merged reads.
-p fn  --This is the final report that will contain stats on all of the merges.

in_fq1,2 are fastq files (gzipped or not)
END_USAGE

my $kmer_usage = <<"END_USAGE";
$0  -T kmer -c cfg  -n # -C Cfg -o fn in_fn
-n #   --This is the kmer length. Default is 6. Max is 16.

in_fn is a fastq file (gzipped or not)
END_USAGE

my $length_usage = <<"END_USAGE";
$0  -T length [-F] -c cfg  -C Cfg -o fn in_fn
[-F]       Input is fastA, not fastQ (with a single line of sequence)

in_fn is a fastq file (gzipped or not)
END_USAGE

my $combine_usage = <<"END_USAGE";
$0  -T combine -S task -c cfg  -C Cfg -o fn in_fn

in_fn is a file containing pathnames of all result files.
Results may be length, kmer, merge_fq, or fastx, but they must all be of the same type
and the type must be given by -S.

For merge_fq this will combine the reports. The merged FQ files themselves are not combined.

We will infer the sample name from the file name.

END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman task to accomplish the entire workflow.
    fastx            --Run fastx_quality_stats on a single fastq file.
    kmer             --Run kmer report on a single fastq file.
    length           --Run read length report on a single fastq file.
    merge_fq         --Attempt to assemble overlapping reads from paired FQ files and generate an 
                       FQ file with the assembled contigs. Also produce a report on the merging process.
    combine          --Combine all the individual fastx/kmer/length/etc results into a final report.

For detail on an individual subtask: 
 $0 -T <task>

END_USAGE

if (!getopts('c:o:T:l:K:f:C:P:N:w:qn:S:p:O:F')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}

$opt_S ||= 'fastx';
if (!$legal_tasks{$opt_S}) {
    die "$usage\n-S $opt_S is not currently a legal task.\n";
}

my %config;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
}

my $local_dn  = $config{Global}{local_dn} || '';
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR} || '';
$opt_l ||= $config{Global}{log_dn} || '';
#my $sam_bin     = $config{Global}{sam_bin}     || '';
my $fastx_qual_bin     = $config{Global}{fastx_qual_bin}     || '';
my $kmer_bin     = $config{Global}{fq_kmers_bin}     || '';
my $fqtools_bin     = $config{Global}{fq_tools_bin}     || '';
my $usearch_bin     = $config{Global}{usearch_bin}     || '';
#my $sandbox_bin = $config{Global}{sandbox_bin} || '';
my $s3cmd_bin   = $config{Global}{s3cmd_bin}   || '';
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg}   || '';

my $fq_cfg_fn;
if ($opt_C and $opt_C =~ m/^S3:/i) {
    my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG);
    close $tmp_fh;
    general_copy($opt_C, $tmp_fn);
    $fq_cfg_fn = $tmp_fn;
}
elsif ($opt_C) {
    $opt_C           = abs_path($opt_C);
    $fq_cfg_fn = $opt_C;
}
my %c_config;
if ($fq_cfg_fn) {
    read_config($fq_cfg_fn, %c_config);
}

if ($opt_T eq 'prep') {
    if (   !defined $opt_o
        or !defined $opt_f)
    {
        die "$prep_usage\n\nFor -T prep, -o, and -f are required.\n";
    }
    if ($opt_S eq 'merge_fq' and !$opt_O) {
        die "$prep_usage\n\nFor -T prep -S merge_fq -O is required.\n";
    }
    if ($opt_F and $opt_S ne 'length') {
        die "Currently only length can operate of fasta files.\n";
    }
}
elsif ($opt_T eq 'merge_fq') {

    #$0  -T merge_fq -o fn -p fn [-n #] -c cfg -C cfg in_fn

    if (!$opt_o or !$opt_p or $#ARGV != 1) {
        die "$merge_fq_usage\n\nFor -T merge_fq, -o, -p, and two filenames are required.\n";
    }
}
elsif ($opt_T eq 'fastx') {

    #$0  -T fastx -o fn [-n #] -c cfg -C cfg in_fn

    if (!$opt_o  or $#ARGV != 0) {
        die "$fastx_usage\n\nFor -T fastx, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'kmer') {

    #$0  -T kmer -o fn [-n #] -c cfg -C cfg in_fn

    if (!$opt_o or $#ARGV != 0) {
        die "$kmer_usage\n\nFor -T kmer, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'length') {

    #$0  -T length -o fn -c cfg -C cfg in_fn

    if (!$opt_o or $#ARGV != 0) {
        die
"$length_usage\n\nFor -T length, -o and one filename are required.\n";
    }
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -S task -c cfg -C cfg in_fn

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
if (!$opt_C) {
    die "$usage\n\n-C is always required.\n";
}

if ($opt_T eq 'prep') {

#$0 -T prep  -o dn -c cfg -C cfg -N dn [-w dn] [-l dn] -f fn [-P #] [-K #]

    my $fq_fn = $opt_f;

    my $local_fq_fn;
    if ($fq_fn =~ m/^S3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG);
        close $tmp_fh;
        general_copy($fq_fn, $tmp_fn);
        $local_fq_fn = $tmp_fn;
    }
    else {
        $local_fq_fn = abs_path($fq_fn);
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

    if ($opt_S eq 'fastx') {
       #Set up individual fastx jobs
        my $data_fastx_dn = "$data_work_dn/fastx";
        $to_clean{clean}{$data_fastx_dn} = 1;
        mkpath($data_fastx_dn) unless $s3_data_work_dn;
        my $io_fastx_dn = "$work_dn/fastx.dir";
        $to_clean{clean_if_empty}{$io_fastx_dn} = 1;
        mkpath($io_fastx_dn);
        my $log_fastx_dn = "$work_dn/fastx.dir";
        mkpath($log_fastx_dn);
        my $fastx_sub_fn = "$work_dn/fastx.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of fastx report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/fastx_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";
        my $bq_offset = $opt_n || $c_config{General}{base_quality_offset} || 33;

        open my $fh, '<', $local_fq_fn
          or die
          "Unable to open file $local_fq_fn (fq_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $fastx_out = "$data_fastx_dn/${smpl}-$i";
                my $job_nm    = "fastx_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{fastx_jobs} }, $job_nm;
                print {$rfh} "$fastx_out\n";

                print {$dfh} "JOB $job_nm $fastx_sub_fn DIR $io_fastx_dn\n";
                print {$dfh} "VARS $job_nm out=\"$fastx_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" \n";
            }
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $fastx_sub_fn
          or die "Unable to open file $fastx_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_fastx_dn/error.\$(job_name)
output    =  $io_fastx_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{fastx_submit}
arguments = -T fastx -o \$(out) -c $opt_c -C $opt_C -n $bq_offset \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end fastx

    if ($opt_S eq 'kmer') {
       #Set up individual kmer jobs
        my $data_kmer_dn = "$data_work_dn/kmer";
        $to_clean{clean}{$data_kmer_dn} = 1;
        mkpath($data_kmer_dn) unless $s3_data_work_dn;
        my $io_kmer_dn = "$work_dn/kmer.dir";
        $to_clean{clean_if_empty}{$io_kmer_dn} = 1;
        mkpath($io_kmer_dn);
        my $log_kmer_dn = "$work_dn/kmer.dir";
        mkpath($log_kmer_dn);
        my $kmer_sub_fn = "$work_dn/kmer.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of kmer report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/kmer_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";
        my $kmer_size = $opt_n || $c_config{General}{kmer_size} || 6;

        open my $fh, '<', $local_fq_fn
          or die
          "Unable to open file $local_fq_fn (fq_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $kmer_out = "$data_kmer_dn/${smpl}-$i";
                my $job_nm    = "kmer_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{kmer_jobs} }, $job_nm;
                print {$rfh} "$kmer_out\n";

                print {$dfh} "JOB $job_nm $kmer_sub_fn DIR $io_kmer_dn\n";
                print {$dfh} "VARS $job_nm out=\"$kmer_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" \n";
            }
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $kmer_sub_fn
          or die "Unable to open file $kmer_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_kmer_dn/error.\$(job_name)
output    =  $io_kmer_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{kmer_submit}
arguments = -T kmer -o \$(out) -c $opt_c -C $opt_C -n $kmer_size \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end kmer


    if ($opt_S eq 'length') {
       #Set up individual length jobs
        my $data_length_dn = "$data_work_dn/length";
        $to_clean{clean}{$data_length_dn} = 1;
        mkpath($data_length_dn) unless $s3_data_work_dn;
        my $io_length_dn = "$work_dn/length.dir";
        $to_clean{clean_if_empty}{$io_length_dn} = 1;
        mkpath($io_length_dn);
        my $log_length_dn = "$work_dn/length.dir";
        mkpath($log_length_dn);
        my $length_sub_fn = "$work_dn/length.submit";

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of length report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/length_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_fq_fn
          or die
          "Unable to open file $local_fq_fn (fq_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            foreach my $i (1 .. (scalar @fn)) {
                my $length_out = "$data_length_dn/${smpl}-$i";
                my $job_nm    = "length_${smpl}-$i";
                $job_nm =~ s/\./_/g;
                push @{ $smpl2info{$smpl}{length_jobs} }, $job_nm;
                print {$rfh} "$length_out\n";

                print {$dfh} "JOB $job_nm $length_sub_fn DIR $io_length_dn\n";
                print {$dfh} "VARS $job_nm out=\"$length_out\" job_name=\"$job_nm\" "
                . "in=\"$fn[$i-1]\" \n";
            }
        }
        close $fh;
        close $rfh;
        my $opts = '';
        if ($opt_F) {
            $opts = '-F';
        }

        open my $gsfh, '>', $length_sub_fn
          or die "Unable to open file $length_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_length_dn/error.\$(job_name)
output    =  $io_length_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{length_submit}
arguments = -T length $opts -o \$(out) -c $opt_c -C $opt_C  \$(in)
queue
END_SUBMIT
        close $gsfh;
    }#end length

    if ($opt_S eq 'merge_fq') {
       #Set up individual merge_fq jobs
        my $data_merge_fq_dn = "$data_work_dn/merge_fq";
        $to_clean{clean}{$data_merge_fq_dn} = 1;
        mkpath($data_merge_fq_dn) unless $s3_data_work_dn;
        my $io_merge_fq_dn = "$work_dn/merge_fq.dir";
        $to_clean{clean_if_empty}{$io_merge_fq_dn} = 1;
        mkpath($io_merge_fq_dn);
        my $log_merge_fq_dn = "$work_dn/merge_fq.dir";
        mkpath($log_merge_fq_dn);
        my $merge_fq_sub_fn = "$work_dn/merge_fq.submit";

        #Read the -O file to figure out where our merged fq files are
        #supposed to go.
        my %smpl2ofn;
        open my $ofh, '<', $opt_O
            or die "Unable to open file $opt_O for reading ($!). Stopped";
        while (my $line = <$ofh>) {
            $line =~ s/\R$//;
            my ($smpl, $ofn) = split(/\t/, $line);
            $smpl2ofn{$smpl} = $ofn;
        }
        close $ofh;

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of merge_fq report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        $rep_list_fn = "$work_dn/merge_fq_reports.txt";
        open my $rfh, '>', $rep_list_fn
          or die "Unable to open file $rep_list_fn for writing ($!). Stopped";

        open my $fh, '<', $local_fq_fn
          or die
          "Unable to open file $local_fq_fn (fq_fn) for reading ($!). Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @fn) = split(/\t/, $line);
            my $merge_fq_report = "$data_merge_fq_dn/${smpl}";
            my $merge_fq_out = $smpl2ofn{$smpl}||'';
            if (!$merge_fq_out) {
                die "No output file in $opt_O for sample $smpl. Stopped";
            }
            my $job_nm    = "merge_fq_${smpl}";
            $job_nm =~ s/\./_/g;
            push @{ $smpl2info{$smpl}{merge_fq_jobs} }, $job_nm;
            print {$rfh} "$merge_fq_report\n";

            print {$dfh} "JOB $job_nm $merge_fq_sub_fn DIR $io_merge_fq_dn\n";
            print {$dfh} "VARS $job_nm report=\"$merge_fq_report\" out=\"$merge_fq_out\" job_name=\"$job_nm\" "
              . "in1=\"$fn[0]\" in2=\"$fn[1]\"\n";
        }
        close $fh;
        close $rfh;

        open my $gsfh, '>', $merge_fq_sub_fn
          or die "Unable to open file $merge_fq_sub_fn for writing ($!). Stopped";

        print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_merge_fq_dn/error.\$(job_name)
output    =  $io_merge_fq_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority
notification = never

$config{condor}{merge_fq_submit}
arguments = -T merge_fq -o \$(out) -p \$(report) -c $opt_c -C $opt_C  \$(in1) \$(in2)
queue
END_SUBMIT
        close $gsfh;
    }#end merge_fq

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
arguments = -T combine -S $opt_S -o \$(out_fn) -c $opt_c -C $opt_C $rep_list_fn
queue
END_SUBMIT
    close $bsfh;

    my $combine_job = "combine_$opt_S";
    print {$dfh} "JOB $combine_job $combine_sub_fn DIR $io_combine_dn\n";
    print {$dfh} "VARS $combine_job out_fn=\"$opt_o\" job_name=\"$combine_job\"\n";
    foreach my $smpl (keys %smpl2info) {
        foreach my $fastx_job (@{ $smpl2info{$smpl}{fastx_jobs} }) {
            print {$dfh} "Parent $fastx_job Child $combine_job\n";
        }
        foreach my $kmer_job (@{ $smpl2info{$smpl}{kmer_jobs} }) {
            print {$dfh} "Parent $kmer_job Child $combine_job\n";
        }
        foreach my $length_job (@{ $smpl2info{$smpl}{length_jobs} }) {
            print {$dfh} "Parent $length_job Child $combine_job\n";
        }
        foreach my $merge_fq_job (@{ $smpl2info{$smpl}{merge_fq_jobs} }) {
            print {$dfh} "Parent $merge_fq_job Child $combine_job\n";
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
            . "$bin_root/../util/condor/sub_edit.py -c 'aws_costcenter' -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n"
          . "condor_submit_dag -notification never $dag_fn\n";
    }
    exit;
}
elsif ($opt_T eq 'fastx') {

    # -T fastx  -c cfg -C cfg -n # -o fn fn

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
    $opt_n ||= 33;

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

    my $hack_limit = 2_147_483_000;
    #Just discovered that fastx can't handle sequences longer than 2K, so
    #another hack is to trim all sequences to 1900
    my $cmd =
      "$cat_cmd $in_fn|cut -c 1-1900|head -$hack_limit|$fastx_qual_bin -N -Q $opt_n -o $local_out";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'merge_fq') {

    # -T merge_fq  -c cfg -C cfg -n # -o fn -p fn fq1 fq2
    my $in_fn1   = shift;
    my $in_fn2   = shift;
    my $s3_in   = 0;
    #If one file is compressed they both must be
    my $compressed = 0;
    my $cat_cmd = 'cat';
    if ($in_fn1 =~ m/\.gz/) {
        $cat_cmd = 'zcat';
        $compressed = 1;
    }
    elsif ($in_fn1 =~ m/\.bz2/) {
        $cat_cmd = 'bzcat';
        $compressed = 1;
    }
    if ($in_fn1 =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_fn1 = abs_path($in_fn1);
        $in_fn2 = abs_path($in_fn2);
    }
    $opt_n ||= 33;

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
        my ($tmp_fh1, $tmp_fn1) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp_fh1;
        general_copy($in_fn1, $tmp_fn1);
        $in_fn1 = $tmp_fn1;
        my ($tmp_fh2, $tmp_fn2) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp_fh2;
        general_copy($in_fn2, $tmp_fn2);
        $in_fn1 = $tmp_fn2;
    }
    #usearch won't work on gzipped FQ, so we need to unzip first
    if ($compressed) {
        my ($tmp_fqfh1, $tmp_fqfn1) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn, SUFFIX => '.fq'); 
        close $tmp_fqfh1;
        my $cmd = "$cat_cmd $in_fn1>$tmp_fqfn1";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";

        my ($tmp_fqfh2, $tmp_fqfn2) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn, SUFFIX => '.fq'); 
        close $tmp_fqfh2;
        $cmd = "$cat_cmd $in_fn2>$tmp_fqfn2";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";
      $in_fn1 = $tmp_fqfn1;
      $in_fn2 = $tmp_fqfn2;
  }

    #The free version of usearch we are using will choke on input FQ files that
    #are 4G or bigger in size. If we're bigger we need to split them up.
    #8M 100bp reads is about 4G in size (unzipped), so we'll try to be safe by
    #splitting to 6M reads (24M lines). Of course this will fail if we get
    #much longer reads... I'm trying to avoid the overhead of counting. This
    #is probably silly and I should just do it.
    my @fn1_set;
    my @fn2_set;
    my $split_dir = tempdir( DIR => $local_dn, CLEANUP => !$DEBUG);
    if (-s $in_fn1 >= 4_000_000_000 or -s $in_fn2 >= 4_000_000_000) {
        my $cmd = "split -a4 -l 24000000 $in_fn1 $split_dir/read1_";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";
        $cmd = "split -a4 -l 24000000 $in_fn2 $split_dir/read2_";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";
        @fn1_set = glob("$split_dir/read1_*");
        @fn2_set = glob("$split_dir/read2_*");
    } else {
        push @fn1_set, $in_fn1;
        push @fn2_set, $in_fn2;
    }

    #Now run usearch fastq_merge on each of our input file sets.
    my $tmp_out_dir = tempdir(DIR => $local_dn, CLEANUP=>!$DEBUG);
    my $bq_offset = $c_config{General}{base_quality_offset}//33;
    foreach my $i (0..$#fn1_set) {
        my $cmd = "$usearch_bin  -fastq_qmax 42 -fastq_ascii $bq_offset -fastq_mergepairs $fn1_set[$i] "
                . "-reverse $fn2_set[$i] -fastqout $tmp_out_dir/merge_${i}.fq 2>$tmp_out_dir/report.${i}";
         warn "CMD=$cmd\n";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";
    }
    
    #Now concatenate all merged FQ files and gzip them into the output.
    my @merged_fq = glob("$tmp_out_dir/merge_*.fq");
    my $cmd = "cat @merged_fq |gzip -c > $local_out";
    warn "CMD=$cmd\n";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";
    
    #parse all reports and generate a merged result.
    my %counts;
    foreach my $fn (glob("$tmp_out_dir/report.*")) {
        get_counts_from_merge_fq_report($fn, \%counts);
    }
    open my $ofh, '>', $opt_p
        or die "Unable to open file $opt_p for writing ($!). Stopped";
    my @heads = sort keys %counts;
    print {$ofh} join("\t", @heads), "\n";
    print {$ofh} join("\t", map {$counts{$_}||0} @heads), "\n";
    close $ofh;


    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'kmer') {

    # -T kmer  -c cfg -C cfg -n # -o fn fn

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
    $opt_n ||= 6;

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

    my $cmd = "$cat_cmd $in_fn|$kmer_bin -k $opt_n > $local_out";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd ($!). Stopped";

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'length') {

    # -T length  -c cfg -C cfg -n # -o fn fn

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

    if ($opt_F) {
        #use a simple implementation here. Would be good to find something
        #faster
        count_fa_lengths ($in_fn, $local_out);
    } else {
        #FastQ, use fqtools
        #fqtools is supposed to be smart and guess whether the file is gzipped or
        #not but sometimes this doesn't seem to work so we check and set it
        my $opt = '-f F';
        if ($in_fn =~ m/\.gz$/) {
            $opt = '-f f';
        }

        my $cmd = "$fqtools_bin $opt lengthtab $in_fn> $local_out";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd ($!). Stopped";
     }

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_out, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn -S task -c cfg -C cfg -n # in_fn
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
            UNLINK => !$DEBUG,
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
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmp_fh;
            general_copy($line, $tmp_fn);
            push @in_fns, $tmp_fn;
        }
        else {
            push @in_fns, $line;
        }
    }
    close $fh;

    my $heads = 0;
    open my $ofh, '>', $local_ofn
      or die "Unable to open file $local_ofn for writing ($!). Stopped";
    foreach my $fn (@in_fns) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!). Stopped";
        my $title_str;
        if ($opt_S eq 'length') {
            $title_str = "Length\tCount\n";
        } elsif ($opt_S eq 'kmer') {
            $title_str = "Kmer\tCount\n";
        } else {
            $title_str = <$fh>;
        }
        if (!$heads) {
            print {$ofh} "Sample\t$title_str";
            $heads = 1;
        }
        (my $id = $fn) =~ s/^.*\///;
        while (my $line = <$fh>) {
            print {$ofh} "$id\t$line";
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

sub get_counts_from_merge_fq_report {
    my ($fn, $cnts_href) = @_;

    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        if ($line =~ m/^\s+(\d+)\s+(Pairs|Converted|Exact overlaps|Not aligned|Too many gaps|Gaps|Mismatches|Fwd errs|Rev errs|Staggered)/) {
            $cnts_href->{$2} += $1;
        } else {
            warn "No match here: $line\n";
        }
    }
    close $fh;
}



#Read a fasta file with a single line of sequence per entry and count the
#lengths
sub count_fa_lengths {
    my ($fn, $ofn) = @_;

    my $cat_cmd = 'cat';
    if ($fn =~ m/\.gz/) {
        $cat_cmd = 'zcat';
    }
    my %lengths;
    open my $fh, "$cat_cmd  $fn|"
        or die "Unable to open file $fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        my $seq_ln = <$fh>;
        $lengths{length($seq_ln)-1}++;
    }
    close $fh;
    open my $ofh, '>', $ofn
        or die "Unable to open file $ofn for writing ($!). Stopped";
    foreach my $len (sort {$a<=>$b} keys %lengths) {
        print {$ofh} "$len\t$lengths{$len}\n";
    }
    close $ofh;
}

