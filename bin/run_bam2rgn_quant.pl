#!/bin/env perl
#===============================================================================
#
#         FILE:  run_bam2rgn_quant.pl
#
#        USAGE:  ./run_bam2rgn_quant.pl
#
#  DESCRIPTION: Generate quant files for a set of regions (probably hapmap
#  regions) from a set of bam files.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  3/29/2013 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
#    0.27 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.26 John Calley 9/14/23
#      --Now checking that a move is successful
#    0.25 John Calley 9/8/23
#      --Better testing for missing region file so we die with a better error
#      message.
#    0.24 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.23 John Calley 11/18/19
#      --Removed some very old info about -R which we used to use for assay
#      level info.
#    0.22 John Calley 10/22/19
#      --Recent Dagman update made it illegal to have a '.' in a job name. 
#        We can have a . in a sample name that makes it into a job name. Fixed
#        this.
#    0.21 John Calley 5/24/19
#      --Added a check that bam and bai exist before attempting to run.
#    0.20 John Calley 10/17/16
#      --Removed never completely implemented PipeRun mechanism in favor of
#      bash pipefail.
#    0.19 John Calley 6/13/16
#      --Continued removing log_dn which was causing problems under SGE.
#    0.18 John Calley 6/10/16
#      --Fixed a typo.
#    0.17 John Calley 6/8/16
#      --Changes to help the SGE bridge:
#          Make sure every JOB has a DIR
#          Add job_name to every JOB
#      --Remove no longer needed log files
#      --Add reminder to execute sub_edit if appropriate.
#    0.16 John Calley 11/5/15
#      --Made -K -1 (no cleanup) the default and did a little work to ensure
#      that we don't do any clean up when this is -1.
#    0.15 John Calley 6/29/15
#      --Switched to using standard dagman JOB variable in submit files to
#      avoid problems with SGE bridge.
#    0.14 John Calley 4/11/15
#      --Still trying to fix this quoting problem.
#    0.13 John Calley 4/9/15
#      --Suddenly a quoting problem developed around the passing down of
#      filter parameters to helper (added in v 0.09). I'm not sure why this is
#      a problem now and wasn't before.
#    0.12 John Calley 2/19/15
#      --Moved transport.pm to ../lib.
#    0.11 John Calley 2/5/15
#      --Gave -m a default value.
#    0.10 John Calley 12/28/14
#      --Removed local copies of general_copy routines in favor of using
#      transport.pm.
#    0.09 John Calley 12/16/14
#      --Added -F to allow passing custom filter params down to helper.
#      --added abs_path to $opt_r.
#    0.08 John Calley 11/3/14
#      --Added hostname of some error messages
#    0.07 John Calley 9/10/14
#      --Moved Yuhao's config code around slightly so as not to interfere with
#      usage.
#    0.06 Yuhao Lin 8/20/14
#      --Added RunPipe
#    0.05 John Calley 8/19/14
#      --Added passing $sam_bin into the helper script. I thought I already
#      did this...
#    0.04 John Calley 4/25/13
#      --Added fatal error to reserve_copy
#    0.03 John Calley 4/15/13
#      --It turns out that 'clean_if_empty' causes problems when this script
#      is executed as part of a larger dag (via SPLICE). The problem is that
#      even though this DAG has finished correctly, dagman checks to see that
#      all of its log dirs are not on NFS if we need to re-execute ANY part of
#      the rest of the super-dag. Since we;ve finished this dag and done our
#      cleanup, these tests fail. I'd call this a dagman bug, but to
#      accomodate it, we add -K -1 to mean don't do any cleanup at all. This
#      will be the responsibility of the super-dag.
# 0.02 John Calley 4/5/13
#   --Added clean_if_empty mechanism to clear out empty stdout/err files on
#   completion.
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

my $host = `hostname`; chomp $host;

my $num_s3_tries = 3;
my $split_places = 4;

our (
    $opt_o, $opt_T, $opt_l, $opt_K, $opt_r,
    $opt_m, $opt_P, $opt_c, $opt_b,
    $opt_N, $opt_w, $opt_i, $opt_v,
    $opt_q, $opt_F,
);

my $def_filt = 'BQ=20;MQ=20;NR=5';

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o fn -c cfg -m # -r fn [-v] -N dn [-R #] [-w dn] [-l dn] -b fn [-P #] [-K #]
     -o dn    Output directory for final quant files.
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc. Also contains helper script location and
              (optionally) variant file location (otherwise set by -r).
     -b fn    File mapping sample names to bam files. Required.
     -N dn    Path to location where dagman/condor files will be placed. End
              of path is a name that will be used to identify the dag jobs.
              This will also be a directory at the indicated location which
              contains all the submit scripts and accessory files. Temporary
              files created as the job runs will also live here.  Currently
              this must be file system addressable. It cannot be S3 based.
     -m #     Number of jobs per sample. That is, -m 1 will be one job
              per sample. -m 100 will be 100 parallel jobs per sample. We
              always have a single resulting quant file per sample.
              Default value is 5.
     -r fn    File of locations to report on
              MUST be ordered by position within chr.
              File format is one of the following:
               Chr\tPos         #-R must be used to add reference base information.
               Chr\tPos\tRef    #
               Chr\tPos\tIGNORE\tRef  #Must use -v to specify 'vcf' like input
              Additional columns are ignored.
              Header line, if any, must start with '#'.
              Must be ordered by position within chromosome. Positions is 1
              based (like VCF, SAM, and GFF, but unlike BED).
              May be set in config file.
    [-v]      Reference base is in column 4 instead of column 3.
              Allows use of a VCF file as a region file.
              May be set in config file.
    -F filt  --Report only on positions that meet the following criteria.
             --Read selection
               BQ=#    --use only reads with base quality at this position
                         >= #. 
               MQ=#     --use only reads with mapping quality 
               NR=#     --report only on positions with >=# reads
                         (meeting the other criteria). This is reads with a
                         base at this position, does not include reads that
                         span the region (splice or deletion).
              Default is $def_filt.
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

my $split_usage = <<"END_USAGE";
$0  -T split  -o dn -m # fn
-o dn     Output directory (may be S3 based).
-m #      Number of hunks to split into
fn        Input file. May be S3 based.

Split the indicated input file into the requested number of equal sized hunks.
Files will be named '0', '1', ... in numerical order.
END_USAGE

my $bam2quant_usage = <<"END_USAGE";
$0  -T bam2quant  -r fn [-v] -o fn bam_fn
   -o fn    Output quant path name. May be S3 based.
   -F filt  Filter criteria
   -r fn    File of locations to report on
            MUST be ordered by position within chr.
            File format is one of the following:
             Chr\tPos         #-R must be used to add reference base information.
             Chr\tPos\tRef    #
             Chr\tPos\tIGNORE\tRef  #Must use -v to specify 'vcf' like input
            Additional columns are ignored.
            Header line, if any, must start with '#'.
            Must be ordered by position within chromosome. Positions is 1
            based (like VCF, SAM, and GFF, but unlike BED).
  [-v]      Reference base is in column 4 instead of column 3.
            Allows use of a VCF file as a region file.

in_fn is a bam file.
END_USAGE

my $combine_usage = <<"END_USAGE";
$0  -T combine -o fn in_dn
    -o fn  Output file for combined results for quant file for a single
           sample.

in_dn is a directory containing a set of quant files for a single
sample.

Combine all the input quant files into the indicated single result file.
Ordering will be determined by the numeric file name extension.
END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman task to accomplish the entire workflow.
    split            --Split up the region file into equal sized hunks.
    bam2quant        --Run bam2quant for region file and a single bam file.
    combine          --Combine a set of quant files into a single quant file.

For detail on an individual subtask:
 $0 -T <task>

END_USAGE

if (!getopts('c:o:T:l:K:b:P:N:w:qm:r:vF:')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}
$opt_K ||= -1;
$opt_F ||= $def_filt;
$opt_m ||= 5;

my %config;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
}

my $local_dn  = $config{Global}{local_dn}||'';
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR}||'';
$opt_l ||= $config{Global}{log_dn}||'';
my $sam_bin     = $config{Global}{sam_bin}||'';
my $s3cmd_bin   = $config{Global}{s3cmd_bin}||'';
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg}||'';
my $helper_script = $config{quant}{helper_script};
if ($helper_script !~ m{^/}) {
    $helper_script = "$bin_root/$helper_script";
}



if ($opt_T eq 'prep') {
    if (!$opt_r) {
        $opt_r = $config{quant}{rgn_fn};
        $opt_v = $config{quant}{vcf_format}||0;
    }
    if (!$opt_r or !-s $opt_r) {
        die "No region file specified on command line or in config file\nStopped";
    }
    $opt_r = abs_path($opt_r);
#$0 -T prep  -o fn -c cfg -m # -r fn [-v] -N dn [-w dn] [-l dn] -b fn [-P #] [-K #]
    if (   !$opt_o
        or !$opt_r
        or !$opt_b) {
        die "$prep_usage\n\nFor -T prep, -o, -r, and -b are required.\n";
    }
}
elsif ($opt_T eq 'split') {
#$0  -T split  -o dn -m # fn
    if (!$opt_o or !$opt_m or $#ARGV != 0) {
        die "$split_usage\n\nFor -T split, -o, -m and one filename are required.\n";
    }
}
elsif ($opt_T eq 'bam2quant') {
#$0  -T bam2quant -F filt  -r fn [-v] -o fn bam_fn
    if (!$opt_o or !$opt_r or $#ARGV != 0) {
        die
"$bam2quant_usage\n\nFor -T bam2quant, -o, -r and one filename are required.\n";
    }
}
elsif ($opt_T eq 'combine') {

#$0  -T combine -o fn in_dn
    if (!$opt_o or $#ARGV != 0) {
        die "$combine_usage\n\nFor -T combine, -o, and one directory name are required.\n";
    }
}
else {
    die
      "$usage\n\nExpected -T to be one of: prep, fastx, or combine. "
      . "Got $opt_T\n";
}

if (!$opt_c) {
    die "-c argument is always required.\n";
}
my $cur_priority = $opt_P || 0;

if (!$opt_c) {
    die "$usage\n\n-c is always required.\n";
}

my $pr_out_char_limit = $config{piperun}{pr_out_char_limit} or die "Error: PR_OUT_CHAR_LIMIT not defined";
my $pr_out_too_big = $config{piperun}{pr_out_too_big} or die "Error: PR_OUT_TOO_BIG not defined.";


if ($opt_T eq 'prep') {

#$0 -T prep  -o dn -c cfg -C cfg -N dn [-w dn] [-l dn] -f fn [-P #] [-K #]

    my $bam_fn = $opt_b;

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

    #First set up a single job to split the input locations file (-r) into the
    #required number of hunks (set by -m).

    my $data_split_dn = "$data_work_dn/split";
    $to_clean{clean}{$data_split_dn} = 1;
    mkpath($data_split_dn) unless $s3_data_work_dn;
    my $io_split_dn = "$work_dn/split.dir";
    $to_clean{clean_if_empty}{$io_split_dn} = 1;
    mkpath($io_split_dn);
    my $log_split_dn = "$work_dn/split.dir";
    mkpath($log_split_dn);
    my $split_sub_fn = "$work_dn/split.submit";

    my $split_job_nm = "split";
    print {$dfh} "JOB $split_job_nm $split_sub_fn DIR $io_split_dn\n";
    print {$dfh} "VARS $split_job_nm out=\"$data_split_dn\" "
               . "job_name=\"$split_job_nm\" in=\"$opt_r\" num=\"$opt_m\"\n";


    open my $ssfh, '>', $split_sub_fn
      or die "Unable to open file $split_sub_fn for writing ($!). Stopped";

    print {$ssfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_split_dn/error
output    =  $io_split_dn/out
executable = $abs_bin
priority = $cur_priority

$config{condor}{split_submit}
arguments = -T split -o \$(out) -c $opt_c -m \$(num) \$(in)
queue
END_SUBMIT
    close $ssfh;


    #Set up individual bam2quant jobs. One per input hunk per bam file.

    my $data_b2q_dn = "$data_work_dn/b2q";
    $to_clean{clean}{$data_b2q_dn} = 1;
    mkpath($data_b2q_dn) unless $s3_data_work_dn;
    my $io_b2q_dn = "$work_dn/b2q.dir";
    mkpath($io_b2q_dn);
    my $log_b2q_dn = "$work_dn/b2q.dir";
    $to_clean{clean_if_empty}{$io_b2q_dn} = 1;
    mkpath($log_b2q_dn);
    my $b2q_sub_fn = "$work_dn/b2q.submit";

    my %smpl2info;
    open my $fh, '<', $local_bam_fn
          or die "Unable to open file $local_bam_fn (bam_fn) for reading ($!). Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        my ($smpl, $bam_fn) = split(/\t/, $line);
        foreach my $i (0..$opt_m-1) {
            my $split_text = sprintf("%0${split_places}u", $i);
            my $in_fn   = "$data_split_dn/$split_text";
            my $b2q_out = "$data_b2q_dn/${smpl}/$i";
            my $job_nm = "b2q_${smpl}-$i";
            $job_nm =~ s/\./_/g;
            push @{$smpl2info{$smpl}{b2q_jobs}}, $job_nm;

            print {$dfh} "JOB $job_nm $b2q_sub_fn DIR $io_b2q_dn\n";
            print {$dfh} "VARS $job_nm out=\"$b2q_out\" in=\"$bam_fn\" "
                       . "job_name=\"$job_nm\" locs=\"$in_fn\" \n";
            print {$dfh} "Parent $split_job_nm Child $job_nm\n";
         }
      }
      close $fh;


    open my $gsfh, '>', $b2q_sub_fn
      or die "Unable to open file $b2q_sub_fn for writing ($!). Stopped";

    print {$gsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_b2q_dn/error.\$(job_name)
output    =  $io_b2q_dn/out.\$(job_name)
executable = $abs_bin
priority = $cur_priority

$config{condor}{bam2quant_submit}
arguments = -T bam2quant -F '$opt_F' -c $opt_c -o \$(out) -r \$(locs) \$(in)
queue
END_SUBMIT
    close $gsfh;


    #Set up a combine job for each sample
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
arguments = -T combine -c $opt_c -o \$(out_fn) \$(in_dn)
queue
END_SUBMIT
    close $bsfh;

    my @final_jobs;
    foreach my $smpl (keys %smpl2info) {
        my $ofn = "$opt_o/${smpl}_quant.txt";
        my $b2q_in = "$data_b2q_dn/${smpl}";
        my $job_nm = "combine_$smpl";
        $job_nm =~ s/\./_/g;
        push @final_jobs, $job_nm;
        print {$dfh} "JOB $job_nm $combine_sub_fn DIR $io_combine_dn\n";
        print {$dfh} "VARS $job_nm job_name=\"$job_nm\" out_fn=\"$ofn\" in_dn=\"$b2q_in\"\n";
        foreach my $b2q_job (@{ $smpl2info{$smpl}{b2q_jobs} }) {
            print {$dfh} "Parent $b2q_job Child $job_nm\n";
        }
    }

    #Set up cleanup, if requested
    if ($opt_K and $opt_K != -1) {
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


    if ($opt_K and$opt_K != -1) {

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
            . "$bin_root/../util/condor/sub_edit.py -c $ENV{AWS_COSTCENTER} -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n"
          . "condor_submit_dag -notification never $dag_fn\n";
      }
    exit;
}
elsif ($opt_T eq 'split') {

#$0  -T split  -o dn -n # fn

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
    my $local_odn = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out         = 1;
        $local_odn   = tempdir(DIR => $local_dn, CLEANUP => 1);
    }
    elsif ($opt_o =~ m{/}) {
        mkpath($opt_o);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    #Count the number of lines first
    my $nl_cmd = "/bin/bash -c \"set -o pipefail; $cat_cmd $in_fn|wc -l\"";
    my $num_lines = `$nl_cmd`;
    chomp $num_lines;
    my $split_lines = int(($num_lines/$opt_m) + .999);
    my $split_cmd = "$cat_cmd $in_fn|split -a $split_places -d -l $split_lines - $local_odn/";
    $split_cmd = "/bin/bash -c \"set -o pipefail;$split_cmd\"";
    (system ($split_cmd) == 0)
       or die "Uable to execute $split_cmd ($!). Stopped";

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy("$local_odn/", $opt_o, 1);
    }

    exit;
}
elsif ($opt_T eq 'bam2quant') {
#$0  -T bam2quant  -r fn [-v] -o fn bam_fn

    my $in_fn   = shift;
    my $s3_in   = 0;
    if ($in_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
         $in_fn = abs_path($in_fn);
    }
    if (!-s $in_fn or !-s "$in_fn.bai") {
        die "Bam file or .bai index is missing at $in_fn. Stopped";
    }


    my $s3_out         = 0;
    my $local_ofn = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out         = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_ofn = $tmp_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    #call the helper script
    my $opt_str = '';
    if ($opt_v) {
        $opt_str = '-v';
    }
    $opt_F =~ s/'//g;
    my $cmd = "$helper_script '-F $opt_F' -r $opt_r $opt_str -S $sam_bin -o $local_ofn $in_fn";
    (system($cmd) == 0)
       or die "Unable to run cmd $cmd ($!) on host $host. Stopped";


    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_ofn, $opt_o);
    }

    exit;
}
elsif ($opt_T eq 'combine') {
    #$0  -T combine -o fn in_dn

    my $in_dn = shift;
    my $s3_in = 0;
    my $local_in_dn = $in_dn;
    if ($in_dn =~ m/S3:/i) {
        $s3_in = 1;
        $local_in_dn   = tempdir(DIR => $local_dn, CLEANUP => 1);
        general_copy("$in_dn/", $local_in_dn, 1);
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

    #collect all the input files in numeric order
    my %fn2i;
    foreach my $fn (glob("$local_in_dn/*")) {
        (my $i = $fn) =~ s{.*(\d+)$}{$1};
        $fn2i{$fn} = $i;
    }
    my @in_fns = sort {$fn2i{$a} <=> $fn2i{$b}} keys %fn2i;

    my $heads = 0;
    open my $ofh, '>', $local_ofn
      or die "Unable to open file $local_ofn for writing ($!) on host $host. Stopped";
    foreach my $fn (@in_fns) {
       open my $fh, '<', $fn
           or die "Unable to open file $fn for reading ($!) on host $host. Stopped";
       my $title_str = <$fh>;
       if (!$heads) {
           print {$ofh} $title_str;
           $heads = 1;
       }
       while (my $line = <$fh>) {
           print {$ofh} $line;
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

