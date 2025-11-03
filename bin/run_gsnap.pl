#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  run_gsnap.pl
#
#        USAGE:  ./run_gsnap.pl
#
#  DESCRIPTION: run gsnap NGS aligner
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  03/9/2011 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
#     0.73 James Scherschel 2024-02-01
#        --Added requirement for AWS_COSTCENTER env var
#     0.72 John Calley 10/10/23
#        --Added explicit colse so we can check for failure. probably other
#        places this should be done.
#     0.71 John Calley 9/13/23
#        --Added explicit checks for failure on file move and copy as this has
#        been a recent pain point on AWS
#     0.70 John Calley 6/4/23
#        --Fixed a warn usage
#     0.69 John Calley 1/27/23
#       --Moved sub_edit to util/condor
#     0.68 John Calley 10/26/21
#       --Added -F to allow us to process fastA reads (instead of fastq).
#       --Fixed a problem that was causing us to ignore -Q 0 (for no trimming)
#     0.67 John Calley 5/13/21
#       --cutadapt versions before 3.0 require -f fastq, versions after that
#       don't allow it. So, we now query the cutadapt version before deciding
#       how to run it.
#    0.66 Corey James 11/21/18
#      --Added two additional backslashes to pipefail command to properly
#      escape awk command
#    0.65 John Calley 10/17/18
#      --Removed the never completely implemented PipeRun mechanism in favor
#      of bash pipefail.
#    0.64 John Calley 6/17/16
#      --Backed out the previous change because it caused problems. This will
#      require more careful thought.
#    0.63 John Calley 6/17/16
#      --Attempted to set up a special case when we're asking for no splitting
#      (-m 1), to not bother counting the input FQ.
#    0.62 John Calley 6/15/16
#      --Added sanity check that aln_parms is defined in the config file.
#    0.61 John Calley 6/13/16
#      --Continued removing log_dn as it was causing problems under SGE.
#    0.60 John Calley 6/11/16
#      --Fixed another place where we hadn't changed from 4 to 5 digits for
#      splitting.
#    0.59 John Calley 6/8/16
#      --To support SGE bridge, add DIR to every JOB and define job_name
#      --Add reminder to run sub_edit if appropriate
#    0.58 John Calley 6/7/16
#      --We were splitting with 5 digits but still looking for 4 digits to
#      align, so things weren't working.
#    0.57 John Calley 6/3/16
#      --For these hugely split files, we need to do the merging in steps.
#      When we try to merge all 15K in a single piece we overflow the unix
#      line buffer. I believe I have this fixed.
#    0.56 John Calley 6/3/16
#      --Changed -a in split command to 5 from 4. I am trying to split a
#      project up into 15K parts and that fails with 4. Who knew this would
#      ever make sense?
#    0.55 John Calley 5/26/16
#      --Removed the log files from all submit files. These have not been
#      necessary since condor 7.9.
#    0.54 John Calley 5/25/16
#      --We were getting bad alignment stats with PE projects. The underlying
#      cause was that the former doubling of the reported input reads for
#      cutadapt was no longer being doubled. I'm guessing this changed due to
#      the removal of pair-filter=both (in the config file) which happend on
#      4/11. I did not verify this hypothesis.
#    0.53 John Calley 4/18/16
#      Fixed a problem in calculating the input number of reads when we do two
#      rounds of cutadapt trimming (introduced on 12/2/15). We ended up with
#      too many recorded input reads which artifically reduced our alignment
#      rate.
#    0.52 John Calley 2/23/16
#      --added collect_trimmed task.
#      --Fixed a problem where trimming statistics for different sub-tasks
#      were being written to the same file so could stomp on each other.
#    0.51 John Calley 2/22/16
#      --Added output directory creation for -T trim
#      --made tempfile UNLINK dependent on $DEBUG
#      --Changed interpretation or 'Total reads processed' from cutadapt for
#      SE reads. I'm a little worried that this changes for reasons that are
#      not clear.
#      --Added -O argument to prep and aln to allow us to recover the trimmed
#      FQ file for further analysis if needed. At some point need to surface
#      this to setup_rnaseq_analysis. NOTE: Have not yet added the task to
#      stitch these together into final trimmed FQ files.
#      --Fiddled with -K to make this script be parallel to others with the
#      default being not to do any cleaning.
#    0.50 John Calley 12/11/15
#      --And fixed -Q again.
#      --Removed some debug warnings and tmp files.
#    0.49 John Calley 12/5/15
#     --Fixed up passing -Q into prep.
#    0.48 John Calley 12/2/15
#      --Updated to allow trimming with cutadapt instead of sickle. This gives
#      us a lot more flexibility and allows us to deal with NextSeq terminal
#      polyG, adaptor, and poly-A/T trimming in addition to the base quality
#      trimming that sickle allows.
#      Note that -Q now takes an argument to specify the trimming algorithm.
#    0.47 John Calley 7/15/15
#      --Attempted to fix a $JOB/$job_name issue that was causing severe
#      condor issues.
#    0.46 John Calley 7/3/15
#      --Increased sandbox memory limit for merge from 1G to 4G.
#    0.45 John Calley 6/29/15
#      --Changed to using dagman std variable JOB for submit files. Needed by
#      SGE bridge.
#    0.44 John Calley 6/27/15
#      --Cleaned up or removed some ancient comments.
#    0.43 John Calley 5/30/15
#      --New support for multiple genome builds make it more likely the user
#      will specify something that does not exist. Added some better error
#      checking for this.
#    0.42 John Calley 4/17/15
#      --Yet again believe I've fixed the ref_data permissions issue. This
#      time I saw that the permission fix was AFTER the rsync call. This
#      appears to have been correct in run_contam_testing but wrong here.
#    0.41 John Calley 2/19/15
#      --Moved transport.pm to ../lib.
#    0.40 John Calley 12/28/14
#     --Changed local_reference copy timeout to 40 minutes (from 10)
#     --Removed local copies of general_copy/shared_copy/file_size and
#     imported from transport.pm
#     --Switched the meaning of -L so the default is now to localize the
#     reference.
#    0.39 John Calley 8/29/14
#     --A direct samtools call crept back in. Replaced with $sam_bin.
#    0.38 Yuhao Lin 8/13/14
#      --Added PipeRun to applicable commands.
#    0.37 John Calley 7/1/14
#      --Minor changes due to changing config to add a [sickle] section and
#      remove sickle stuff from [Global].
#    0.36 John Calley 5/22/14
#      --Changed tag file time out to 6 hours from 1 day in reserve_copy.
#    0.35 John Calley 5/9/14
#      --Added ability to change requested memory on the command line to help
#      with xenograft alignments.
#    0.34 John Calley 3/1/14
#      --Fixed a problem caused by using abs_path when the file does not yet
#      exist. We call this for mirSeq on the non-mir sequences which do not
#      yet exist when we call the script. I'm beginning to think that
#      abs_path should never be used.
#    0.33 John Calley 12/10/13
#      --Realized in a different dag context that the 'final_jobs' mechanism
#      that I was using for cleaning was causing problems. Much better to just
#      make this depend on all jobs running to completion. Made this fix here.
#    0.32 John Calley 12/3/13
#      --Weren't correctly dealing with relative pathnames for -c. Fixed this.
#    0.31 John Calley 5/6/13
#      --Adding host name to more and more die messages.
#      --Print out gsnap stderr out iff we can't understand its results.
#    0.30 John Calley 5/3/13
#      --rsync in general_shared_copy was creating directories with only owner
#      write access which caused problems with other users.
#    0.29 John Calley 4/26/13
#      --added gsnap prefix to split job names so we can differentiate them
#      from bwa_mem split jobs.
#    0.28 John Calley 4/24/13
#      --We had left over 'lock' files (see reserve_copy) from ancient
#      problems and were never deleting them. Fixed this.
#      --Added default_prep_args mechanism to config file processing.
#      --Changed aln_pe and aln_se job names to include gsnap_ so as to
#      differentiate them from alignments from other aligners for timing
#      report
#    0.27 John Calley 4/15/13
#      --It turns out that 'clean_if_empty' causes problems when this script
#      is executed as part of a larger dag (via SPLICE). The problem is that
#      even though this DAG has finished correctly, dagman checks to see that
#      all of its log dirs are not on NFS if we need to re-execute ANY part of
#      the rest of the super-dag. Since we;ve finished this dag and done our
#      cleanup, these tests fail. I'd call this a dagman bug, but to
#      accomodate it, we add -K -1 to mean don't do any cleanup at all. This
#      will be the responsibility of the super-dag.
#    0.26 John Calley 4/13/13
#      --There is clearly a problem with the local database copy. This has
#      been recently made much more problematic because of the new enforcement
#      of /node/scratch deletion policies which are causing the ref_data
#      databases to be frequently deleted. Added --no-t to the rsync command
#      to NOT preserve original time stamps to make these deletions happen
#      less frequently.
#      --Realized that ref_data directory was being created with only owner
#      write permissions, which caused conflicts with multiple users.
#      Attempted to fix this.
#    0.25 John Calley and Adam West 4/11/13
#      --Fixed (we hope) problem with shared ref_data mechanism in a
#      multi-user environment. Previously if created by one user it was
#      accessible only by that user. Used sysopen with explicit permissions
#      to avoid this.
#    0.24 John Calley 4/9/13
#     --Changed names of 'clean' jobs to include 'gsnap' so we can tell them
#     apart for timings
#    0.23 John Calley 4/8/13
#     --Fixed a minor screwup in the empty file deletion.
#    0.22 John Calley 4/5/13
#     --Added automatic deletion of empty stderr and stdout files on
#     completion.
#    0.21 John Calley 4/4/13
#     --Moved around checking for -c so that we get the usage lines as
#     expected.
#     --Changed name of 'merge' to gsnap_merge to make timing info easier to
#     process.
#    0.20 John Calley 4/3/13
#     --Changed old -C (clean) option to -K for consistency with other
#     scripts. Also changed split's -C to -N to clear the way in case we later
#     want to use the -C config option with this script.
#    0.19 John Calley 3/26/13
#     --We were failing with -m 1 because we were trying to merge a single
#     file with samtools merge, which it doesn't like. Checked for this and
#     changed to a move if we've only got one file. Also, made attempts to get
#     more useful errors and make sure the merge task fails when samtools
#     doesn't do as expected. This may be because the exit status of samtools
#     is masked by sandbox?
#     --We weren't copying the bam index file to the output location. Fixed
#     this.
#    0.18 John Calley 3/18/13
#     --Added -q argument to make this cooperate a bit better with the overall
#       RNASeq pipeline.
#    0.17 John Calley 3/15/13
#     --Added ability to set ref_genome (-R) in the config
#       file rather than just on the command line. This supports the
#       rnaseq_setup script.
#     --Added new form of -m argument specifying breaking up the task based on
#     fq file size.
#    0.16 John Calley 2/26/13
#     --Fixed a problem in the automatic allocation of tasks between PE and SE
#     when both are specified. When the SE file size was larger than the PE
#     file size we could end up with a negative number of reads to split into.
#     A very bad thing.
#    0.15 John Calley 2/21/13
#     --Removed some ancient debugging code that was obscuring a new problem.
#    0.14 John Calley 1/9/13
#     --Added a RETRY 2 to all jobs since I've been running into
#     problems with them dying due to transient problems with brainiac access
#     to isilon.
#    0.13 John Calley 12/7/12
#     --Fixed a problem that resulted in the input number of sequences before
#     sickle trimming of SE sequences to be divided by 2 (failed to remove
#     necessary correction for PE sequences).
#    0.12 John Calley 11/5/12
#     --Made the -p output argument for stats a required parameter. I forget
#     this too often and there is no downside to requesting it.
#    0.11 John Calley 10/17/12
#     --was generating errors with missing -p. Fixed this.
#     --I was prefixing the database with cwd inappropriately.
#     --Problem with the stats_fn variable in dag for SE reads.
#    0.10 John Calley 10/10/12
#     --Fixed a number of S3 based issues.
#     --Added cleanup task
#    0.09 John Calley 10/9/12
#     --Fixed some issues with localizing the reference genome.
#    0.08 John Calley 9/11-18/12
#     --For Cycle GSNAP optimization project:
#        Added optional split step and optional localization of input files.
#        Added ability to reference input reads and output bam through an S3
#        address.
#        Added -A.
#        Added optional localization of reference sequence
#     --Implemented -u option.
#     --Modified -m so that if we have PE and SE reads we apportion them by
#     relative file size to add up to a total of -m jobs. Previously we were
#     doing -M PE jobs and -M SE jobs which was clearly non-optimal
#     --Added aln checking step that records the input number of reads and the
#     total number of aligned reads from each alignment. These are then
#     combined into a final overall mapping rate report.
#     --Added -Q for optional sickle quality trimming (and reporting of
#     trimmed and counted reads).
#     --Modified usage statement to separate into pieces by -T argument.
#     --Got rid of 'final' task and added its jobs to 'merge' task. This
#     allows us to use an S3 address for the output file.
#    0.07 John Calley 9/8/12
#     --Doubled sandbox output size limit as we were having occasional
#     failures.
#    0.06 John Calley 8/23/12
#     --Fixed an idiotic bug. SE and PE alignments were being generated with
#       the same bloody name!
#    0.05 John Calley 8/20/12
#     --Added notification never to the condor_submit_dag command.
#    0.04 John Calley 8/8/12
#     --updated usage message
#     --Added ability to add a 3rd input file for single ended reads which can
#     result from A) trimming of paired ends (where one end of pair is trimmed
#     away), or B) aligning a set of 'unaligned reads' from a previous
#     experiment (ala, the Lieber Institute collaboration).
#     --Got rid of unused -f argument. Removed -1 in favor of determination by
#     the number of read files given.
#    0.02 John Calley 7/12/12
#     --Increased sandbox memory limit to 40G as at least some jobs were dying
#     from this. Need to understand more about memory usage. Generally gsnap
#     will run fine with 4G but clearly not always.
#    0.01 John Calley 7/5/12
#     --First version, hacked out of run_bwa.pl v.0.34
#     --For now, for simplicity, I've removed the amazon cloud S3 stuff.
#     --Also removed the vestigial 'exec' mode.
#     --For the moment, using the same sandbox parameters we used for bwa.
#     Really should check these...

#   TODO:
#        --Need some mechanism to deal with the occasional job that blows up
#          ImageSize greater than RequestMemory. Can we recognize the idle
#          state, query the image size and increase the RequestMemory size
#          automatically?
#        --Need a better way to deal with the initial counting of reads to
#          decide how to split up the job. Current idea is the following:
#            1) Generate a 'super-dag' that just has two nodes. First node is a count
#               and split node if we are doing real splitting. If we are doing virtual
#               splitting it's a no-op. Second node generates a sub-dag with the
#               knowledge of the number of reads that exist in the input fastq files.
#               Third node is the generated sub-dag.
#            The big advantage of this process over the current is that under S3 we
#            only have to retrieve the full fastq files once for both counting and
#            splitting. Under the current scheme we retrieve them once for counting and
#            a second time for splitting. Is it worth parallelizing the split once we
#            know the number of reads for a PE job? My guess is that the additional
#            complexity is not worth it.
#
#       --Optimization questions:
#         -How much do we gain from the various memory mapping options?
#          (-B2,3,4,5) If it is worth doing how can we do the RequestMemory
#          set up so as to run as fast as possible on machines that are big
#          enough but still run more machines with smaller memory for
#          ultimately greater throughput??
#         --Similar issue with number of threads (-t). How much does it help?
#           Is it worth requesting more CPUs? Can we be flexible about
#           RequestCPUs?
#         --What is an optimal subdivision of incoming sequences?
#         What's the best way to decide this?
#         ---Note that what we really need is a DAG that runs through a bunch
#         of these sorts of tests because we expect these tradeoffs to be
#         different with
#            -Different infrastructure (i.e., cloud vs brainiac, changing brainiac, etc)
#            -Different gsnap versions
#            -Different input (SE is much faster than PE and is presumably a
#             quite different algorithm). Different options may exercise
#             things in quite different ways (use of splicesites, snp aware
#             alignment, etc).
use strict;
use warnings FATAL => 'all';
use File::Copy;
use File::Temp qw(tempfile tempdir);
use File::Path qw(mkpath rmtree);
use File::Spec;
use Fcntl;

use Getopt::Std;
use Cwd qw(abs_path cwd);
use List::Util qw(min max);
use Config::Std;
use FindBin;
use lib "$FindBin::Bin/../lib";
use transport qw(general_copy general_shared_copy general_file_size);

my $abs_bin      = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my $DEBUG = 0;
our (
    $opt_o, $opt_R, $opt_m, $opt_T, $opt_N, $opt_s, $opt_r,
    $opt_l, $opt_P, $opt_w, $opt_c, $opt_S, $opt_A, $opt_Q,
    $opt_p, $opt_K, $opt_L, $opt_u, $opt_t, $opt_q, $opt_M,
    $opt_O, $opt_F,
);

if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
    die
      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep -R fn -o fn -p fn [-O fq_fn] -m #[,#,#] -c cfg [-K #] -N nm [-w dn] [-u] [-l dn] read1_fn [read2_fn [read3_fn]]
     -o fn    Path to final BAM file resulting from the entire process
              May be an S3 path.
     -p fn    File for alignment statistics. Input reads, trimmed reads, and
              aligned reads. May be S3 based. Required.
    [-O fn]   Normally the reads are trimmed before aligning and then
              discarded. If this argument is provided the trimmed reads will
              be saved with this prefix. A suffix will be added to
              differentiate PE1, PE2 and SE (as needed). These will always be
              gzipped, so the full suffix is '_PE1.fq.gz', etc.
     -R fn    Path to GSNAP indexed reference sequence that we will align to.
              May be an S3 path.
              May be specified in the config file. Command line argument takes
              precedence over the config file.
     -F       Input reads are fasta, not fastq 
              Must be a single line of sequence!
     -L       Do not localize the reference data to local scratch before running.
              By default it is localized. If an address is S3 based this is ignored.

              NOTE: Exercise caution when localizing reference data to ensure
              that the name or a particular reference sequence is unique. That
              is, if you use 'ref_genome' as the name it will be stored in
              local scratch as 'ref_data/ref_genome'. This might mean that
              another alignment against another genome would 'fight' over
              which got this reference genome. Much better to call it
              'ref_genome_human' to largely avoid these issues. You may wish
              to use symlinks to give alternate names for reference genomes to
              assist with this.
     -c cfg   File containing localization information for internal Lilly
              environment, Amazon EC2 environment, etc. Required.
              Note: This is also where condor requirements go and where gsnap
              alignment options are placed. ALso sickle/cutadapt options and
              locations of various binaries.
              May not be S3 addressed (since it contains the s3 credentials).
     [-M #]   Optionally may change the memory request for alignment made in
              the config file. Most jobs will be fine with the default, but
              some (like xenograft) take a lot more. Currently 30G seems to be
              necessary for Xenograft alignments, where 8G is fine for others.
     [-u]     Retain unmapped reads. Default is to only keep mapped reads.
     [-q]     Be quiet. Don't generate the final_condor_submit_dagman message.
     [-m #]   This can take several different forms:
                1) Single Integer: Number of tasks
                2) Comma delimited integer list: See below
                3) Number (could be real) followed by 'mb': Target # of megabytes
                   of compressed fq file to analyze per task (see below).
              1) Number of individual alignment tasks to split into. Default is
                 100.
                 When there are three input files (2 pairs and one SE) the total
                 number of jobs will be this. So, if the PE files are 10X the
                 size of the SE file the PE files will be split proportionately
                 into 10X the number of hunks.
                 Note that if we are going to do a physical split (-S) we need to
                 count the actual number of reads in each file in order to figure
                 out how to do the split. This means that prep will take some
                 time to run. If you already know the number of reads they can be
                 specified via option 2.
               2) Number of tasks and number of sequences in each fq file.
                 -m #,#    --first number is number of tasks. Second number is
                             number of reads in single (SE) or pair (PE) or
                             fastq files.
                 -m #,#,#  --As above but second number is number of reads in
                             first pair of FQ files. Third number is number of
                             reads in third (SE) FQ file.
               3) Target number of megabytes of gzipped sequence per task. For
                  example:
                    -m 100mb
                  Means, use as many tasks as are required to divide each
                  fq.gz file into chunks of approximately 100 megabytes. 100
                  megabytes of compressed fastq is very roughly about 1
                  million reads (for 100bp reads).
     [-Q select]
              -Q 0        --no read trimming is done before alignment
              -Q sickle   --All reads are quality trimmed with sickle before
                            alignment. Sickle parameters are in the config
                            file.
              -Q cutadapt --All reads are trimmed of adaptor sequence, polyG
                            polyA, polyT, etc and quality trimmed by cutadapt.
                            cutadapt parameters are in the config file.
              At this writing, the default is -Q cutadapt (this is set in
              the config file).
     [-S]     Split the input files up before alignment. This adds overhead at
              the beginning of the process, but means that each execute node
              does not need to read the entire input file and throw away much
              of it (as required by the -q flag). If not specified we will use
              gsnap's native -q mechanism to for parallelization.
         NOTE: There is an interaction between -S and -Q. If we do a virtual
         split (no -S, use gsnap's -q) then the trim step must be done
         monolithically before the alignments. If we do a physical split then
         it makes sense to trim the split sequences in parallel as part of the
         alignment step.
     [-A]     Suppress the merging, indexing and final move steps. Used for
              optimization testing.
     -N nm    Path to location where dagman/condor files will be placed. End
              path is a name that will be used to identify the dag jobs. This
              will also be a directory at the indicated location which
              contains all the submit scripts and accessory files. Temporary
              files created as the job runs will also live here.
              Currently this must be file system addressable. It cannot be S3
              based.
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
              in DAG. This is the default.

     read1_fn
     read2_fn Input paired-end reads. May be gzip compressed. If only one is
              specified these are single ended reads.
     read3_fn If three are specified, the first two are paired end and the last
              one is single ended.
     Files may be addressed via S3. If one is S3 all must be S3.

 NOTE: At the moment all S3 addresses must use the same 'bucket'. This is
because the config file only contains credentials for a single bucket.
END_USAGE

my $aln_usage = <<"END_USAGE";
$0 -T aln -R fn -o bam [-u] [-L] [-p cnt_fn] [-O fn] [-Q] read1_fn [read2_fn]
   -c cfg     File containing localization information for internal Lilly
              environment, Amazon EC2 environment, etc. Required.
              Contains gsnap alignment parameters, binary locations.
   [-s set]   Subset of the reads to align in this task (will become the -q
              argument to gsnap). If omitted the entire set of reads will be
              aligned. Form is '0/100' (align 0th read of every 100 reads),
              etc. This is 'virtual' splitting. Do not use if -S is specified
              to prep.
   [-u]       Retain unmapped reads. Default is to only keep mapped reads.
   [-L]       Do not localize the requested data:
   [-p fn]    Put number of input PE and SE reads and number of aligned reads
              into this file (if specified).
   [-Q sel]   If non-zero, trim reads with sickle or cutadapt before alignment.
              See -T prep for more details.
              Input read counts will be before trimming. -p file will now have
              a second line which records trimming stats. First line, input
              reads will be input before trimming. Note that -Q cannot be
              used with -s. If virtual splitting is used quality trimming
              must be done with -T trim.

  [-p cnt_fn] Output file to record the input, trimmed, and aligned read
              stats. May be S3 based.
  [-O fn]     If trimming is done as part of alignment, the trimmed fq files
              may optionally be saved with this prefix.
   -o bam     Location and filename to be used for the resulting aligned
              bam file.  May be S3 based.

     Align reads to the indicated reference and produce the specified BAM
     file.

     Both in and out may be S3 addressed or may be local file system
     addresses. If one input is S3, all must be. If one output is S3, all must
     be.
END_USAGE

my $split_usage = <<"END_USAGE";
$0 -T split [-F] -o out_dn -p prefix -N # fq_fn
   -o out_dn   Output directory which will contain all the split fastq files.
               May be addressed via S3.
   -c cfg      File containing localization information for internal Lilly
               environment, Amazon EC2 environment, etc. Required.
               Contains binary locations, etc.
   -p pref     Prefix that will be used for the split file names.
   -N #        Number of reads to include in each split file (1/4 of the
               number of lines).
    -F         Input files are FastA (not FastQ). Must be one line of sequence!

     fq_fn     Optionally gzipped fastq files to be split.
END_USAGE

my $trim_usage = <<"END_USAGE";
$0 -T trim -o out_pref -Q sel [-p cnt_fn] -c cfg in_lst
   -o out_pref Output file prefix. If we have 2 or 3 input files we will have
               3 output files <pref>PE1,<pref>PE2, and <pref>SE, since the trimming will
               likely result in some SE reads.
               If the input is a single file (hence only SE reads) the output
               will be a single file named <pref>SE.
               File may be addressed via S3.
   -Q sel      <sel> is either sickle or cutadapt. Required.
  [-p cnt_fn]  Output file to record the trimming stats.
   -c cfg      File containing localization information for internal Lilly
               environment, Amazon EC2 environment, etc. Required.
               Contains cutadapt/sickle trimming parameters, binary locations, etc.

     read1_fn
     read2_fn Input paired-end reads. May be gzip compressed. If only one is
              specified these are single ended reads.
     read3_fn If three are specified, the first two are paired end and the last
              one is single ended.
     Files may be addressed via S3. If one is S3 all must be S3.

     Note that trimming is (optionally) done during the alignment step if the
     input is physically split. With a virtual split (gsnap -q) the trimming
     is done before alignments start.

     Note that when sickle is used PE reads will generate SE reads when one
     read is trimmed to nothing. When cutadapt is used we will just get the PE
     files but one read will be empty. Most(?) downstream tools appear to be
     able to handle this.
END_USAGE

my $collect_trimmed_usage = <<"END_USAGE";
$0 -T collect_trimmed -o fn dn
     -o pref  Output prefix for trimmed FQ files. _SE.fq.gz, _PE1.fq.gz,
              _PE2.fq.gz will be added as appropriate.
     dn       Directory containing trimmed fq files to be merged.

     Concatenate the indicated trimmed FQ files and gzip them into the
     location indicated by -o.
END_USAGE

my $merge_usage = <<"END_USAGE";
$0 -T merge -o fn [-p fn] [-t fn] -c cfg dn
     -o fn    Output BAM file. May be an S3 based address.
    [-p fn]   File for alignment statistics. Input reads, trimmed reads, and
              aligned reads. May be S3 based.
    [-t fn]   If there was a quality trim step done before splitting (with -T
              split) this is the file with the trimming stats. If trimming was
              done after splitting (or not done) this is not needed.
     -c cfg   File containing localization information for internal Lilly
              environment, Amazon EC2 environment, etc. Required.
     dn       Directory containing bam files to be merged.
              If -p is specified this directory is also assumed to contain
              *.stats files giving alignment statistics.

     Use samtools to merge the indicated bam files into the indicated output
     bam fn. Also will indexes the bam file.
END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep     --Create an dagman task to accomplish the entire workflow.
    split    --Physically split input FastQ files into smaller files for
               parallel alignment.
    trim     --Quality trim input reads with sickle or cutadapt.
    aln      --Align reads to reference, optionally quality trimming and
               recording alignment stats.
    merge    --Merge parallel alignment BAMs and (optionally) alignment stats
               files into a single result.
    collect_trimmed  --If we've been asked to save the trimmed fq this is the
               task that collects all the parts and puts them where they belong.

For detail on an individual subtask:
 $0 -T <task>

END_USAGE

if (!getopts('o:T:R:m:N:s:rl:w:uc:P:Q:p:ALSt:qK:M:O:F')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}
$opt_K //= -1;
my $read_format = 'fastq';
if ($opt_F) {
    $read_format = 'fasta';
}

my $num_read_fn = scalar @ARGV;

my $cur_priority = $opt_P || 0;


$opt_m ||= 100;

my %config;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
    $opt_R ||= $config{run_gsnap}{ref_genome};
    if (!$opt_R) {
        die "No ref_genome defined in config file or on command line. Likely used illegal organism/genome?. Stopped";
    }
}

if ($opt_T eq 'prep') {
    if (   !defined $opt_o
        or !defined $opt_p
        or !defined $opt_R
        or !defined $opt_m
        or !defined $opt_N)
    {
        die
"$prep_usage\n\nFor -T prep, -o, -R, -m, -p, and -N are required.\n";
    }
    elsif ($num_read_fn < 1 or $num_read_fn > 3) {
        die "$prep_usage\n\nFor -T prep, Must specify 1, 2 or 3 read files\n";
    }
    if ($opt_N =~ m/^S3:/i) {
        die "$prep_usage\n\n-N may not be S3 based.\n";
    }
    if ($config{run_gsnap}{default_prep_args}) {
        my $args = $config{run_gsnap}{default_prep_args};
        if ($args =~ m/-u/) {
            $opt_u = 1;
        }
        if ($args =~ m/-L/) {
            $opt_L = 1;
        }
        if ($args =~ m/-S/) {
            $opt_S = 1;
        }
        if (!defined $opt_Q and $args =~ m/-Q([^-]+)/) {
            $opt_Q = $1;
        }
    }
}
elsif ($opt_T eq 'trim') {
    if (!defined $opt_o or !$opt_Q) {
        #warn "$opt_Q $opt_o\n";
        die "$trim_usage\n\nFor -T trim, -o and -Q are required.\n";
    }
    elsif ($num_read_fn < 1 or $num_read_fn > 3) {
        die "$trim_usage\n\nFor -T trim, Must specify 1, 2 or 3 read files\n";
    }
}
elsif ($opt_T eq 'split') {
    if (!$opt_o or !$opt_p or !$opt_N) {
        die
          "$split_usage\n\nFor -T split, -o, -p, and -N are all required.\n";
    }
    elsif ($num_read_fn != 1) {
        die
"$split_usage\n\nFor -T split, Must specify exactly one read file\n";
    }
}
elsif ($opt_T eq 'aln') {
    if (!defined $opt_o or !defined $opt_R) {
        die "$aln_usage\n\nFor -T aln, -o, and -R are required.\n";
    }
    elsif ($num_read_fn < 1 or $num_read_fn > 2) {
        die "$aln_usage\n\nFor -T aln, Must specify 1 or 2 read files\n";
    }
}
elsif ($opt_T eq 'merge') {
    if (!defined $opt_o or $#ARGV != 0) {
        die
"$merge_usage\n\nFor -T merge, -o, and a directory containing a set of "
          . "bam files is required.\n";
    }
}
elsif ($opt_T eq 'collect_trimmed') {
    if (!defined $opt_o or $#ARGV != 0) {
        die
"$collect_trimmed_usage\n\nFor -T collect_trimmed, -o, and a directory containing a set of "
          . "fq files is required.\n";
    }
}
else {
    die "$usage\n\nExpected -T to be one of: prep, trim, split, aln, or "
      . "merge. Got $opt_T\n";
}

if (!$opt_c) {
    die "$usage\n\n-c is always required.\n";
}
my $local_dn  = $config{Global}{local_dn};
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR};
$opt_l ||= $config{Global}{log_dn};
my $sam_bin      = $config{Global}{sam_bin};
my $sandbox_bin  = $config{Global}{sandbox_bin} || '';
my $gsnap_bin    = $config{run_gsnap}{gsnap_bin};
if (!$gsnap_bin) {
    die "No gsnap bin defined in config file. Likely used illegal organism/genome?. Stopped";
}
my $aln_parms    = $config{run_gsnap}{aln_parms};
if (!$aln_parms) {
    die "[run_gsnap]aln_parms not defined in config file $opt_c. Stopped";
}
my $s3cmd_bin    = $config{Global}{s3cmd_bin} || '';
my $s3cmd_cfg    = $config{Global}{s3cmd_cfg} || '';


my $pr_out_char_limit = $config{piperun}{pr_out_char_limit} or die "Error: PR_OUT_CHAR_LIMIT not defined";
my $pr_out_too_big = $config{piperun}{pr_out_too_big} or die "Error: PR_OUT_TOO_BIG not defined.";

if ($opt_T eq 'prep') {

    # prep -R fn -o fn -m # -N nm read1_fn read2_fn

    my ($pe_read1_fn, $pe_read2_fn, $se_read_fn) = ('', '', '');
    my $s3_in = 0;
    ####NOTE: Do not use abs_path in the following. It returns undef if the
    #file does not exist and we DO call this in some cases before the input
    #files exist.
    if (@ARGV == 1) {
        $se_read_fn = shift;
        if ($se_read_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
        elsif ($se_read_fn !~ m{^/}) {
            $se_read_fn = cwd() . '/' . $se_read_fn;
        }
    }
    elsif (@ARGV == 2) {
        $pe_read1_fn = shift;
        $pe_read2_fn = shift;
        if ($pe_read1_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
        else {
            if ($pe_read1_fn !~ m{^/}) {
                $pe_read1_fn = cwd() . '/' . $pe_read1_fn;
            }
            if ($pe_read2_fn !~ m{^/}) {
                $pe_read2_fn = cwd() . '/' . $pe_read2_fn;
            }
        }
    }
    elsif (@ARGV == 3) {
        $pe_read1_fn = shift;
        $pe_read2_fn = shift;
        $se_read_fn  = shift;

        if ($pe_read1_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
        else {
            if ($pe_read1_fn !~ m{^/}) {
                $pe_read1_fn = cwd() . '/' . $pe_read1_fn;
            }
            if ($pe_read2_fn !~ m{^/}) {
                $pe_read2_fn = cwd() . '/' . $pe_read2_fn;
            }
            if ($se_read_fn !~ m{^/}) {
                $se_read_fn = cwd() . '/' . $se_read_fn;
            }
        }
    }
    else {
        die "Expected 1, 2, or 3 read files. Got @ARGV.\n";
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }
    elsif ($opt_o !~ m{^/}) {
        $opt_o = cwd() . "/$opt_o";
    }

    if ($opt_p and $opt_p !~ m/^S3:/i and $opt_p !~ m{^/}) {
        $opt_p = cwd() . "/$opt_p";
    }

    my $s3_ref = 0;
    if ($opt_R =~ m/^S3:/i) {
        $s3_ref = 1;
    }
    elsif ($opt_R !~ m/^\//) {

        #Note: Don't use abs_path as that will remove symlinks that we may
        #want to preserve for naming purposes. That is, we use symlinks to
        #disambiguate mouse_ref_genome and human_ref_genome for example.
        $opt_R = cwd() . "/$opt_R";
    }

    if ($opt_l) {
        mkpath($opt_l);
        if ($opt_l !~ m{^/}) {
            $opt_l = cwd() . "/$opt_l";
        }
    }

#We keep track of two kinds of intermediate files that we may want to cleanup on
#successfull completion. Intermediate data files (interim alignments, etc) that
#we will clean at level 1, and error and log files that we will clean at level 2.
#Note that we can't just delete all of data_work_dn at level 1 and all of work_dn
#at level 2 because these may be the same directory.
#NOTE: clean is assumed to be a subset of pristine.
    my %to_clean;

    #data_work_dn is where partial computation results are put (sub
    #alignments, etc). This is set by -w or by -N and may be S3 based.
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
        $log_dn = $opt_l;
    }
    else {
        $log_dn = $work_dn;
    }
    mkpath($log_dn);

#For pristine we can just delete both of these directories (which may be identical)
    $to_clean{pristine}{$work_dn}      = 1;
    $to_clean{pristine}{$data_work_dn} = 1;

    #If we are doing physical splitting we need to actually count how many
    #reads are in our input files (or trust what we've been told with
    #additional -m data). This is time consuming, but I think there's no help
    #for it. Note that we can run preps in parallel...
    my ($num_tasks, $pe_read_cnt, $se_read_cnt) = (0, 0, 0);

    #If we have the -m #mb form we need to get the file sizes of input fastq
    #files and reset -m to a simple number based on this.
    if ($opt_m =~ m/([0-9.]+)MB/i) {
        my $target   = $1;
        my $total_fs = 0;
        if ($pe_read1_fn) {
            $total_fs += general_file_size($pe_read1_fn);
        }
        if ($se_read_fn) {
            $total_fs += general_file_size($se_read_fn);
        }

        #-m is in MB, fs is in bytes
        $opt_m = int(($total_fs / 1_000_000) / $target) || 1;
    }
    if ($opt_S) {

        #First hope that we've got the information in -m
        my ($read_cnt1, $read_cnt2);
        ($num_tasks, $read_cnt1, $read_cnt2) = split(/,\s*/, $opt_m);
        if ($read_cnt1) {
            if ($pe_read1_fn and !$se_read_fn) {
                $pe_read_cnt = $read_cnt1;
            }
            elsif ($se_read_fn and !$pe_read1_fn) {
                $se_read_cnt = $read_cnt1;
            }
            elsif ($read_cnt2 and $pe_read1_fn and $se_read_fn) {
                $pe_read_cnt = $read_cnt1;
                $se_read_cnt = $read_cnt2;
            }
            else {
                die "Read cnts specified in -m $opt_m do not match with "
                  . "provided fq files (i.e. 1 for 1 or 2 fq or 2 for 3 fq\n";
            }
        }
        else {
            if ($pe_read1_fn) {
                $pe_read_cnt = count_reads($pe_read1_fn, $read_format);
            }
            if ($se_read_fn) {
                $se_read_cnt = count_reads($se_read_fn, $read_format);
            }
        }
    }
    else {
        $num_tasks = $opt_m;
        $num_tasks =~ s/,.*//;
    }

#warn "num_tasks=$num_tasks pe_read_cnt =$pe_read_cnt se_read_cnt=$se_read_cnt";

    #   Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!). Stopped";

    #If required (-Q and virtual split (no -S) generate a trim task
    #We do a single trimming job, even if we have both PE and SE input files.
    #This is so we can guarantee that we have combined all the SE files
    #properly. That is, a PE trim will usually produce SE reads. If we also
    #have SE reads coming in, we need to combine these into a single SE
    #trimmed file.
    my $pre_trim_job;
    my $data_trim_dn = "$data_work_dn/trimmed";

    my @all_jobs;
    if ($opt_Q and !$opt_S) {
        if ($opt_O) {
            die "Currently have not implemented -O with separate trimming.  Shouldn't be too hard to do this. Stopped";
        }

        $to_clean{clean}{$data_trim_dn} = 1;
        mkpath($data_trim_dn) unless $s3_data_work_dn;
        my $io_trim_dn = "$work_dn/trim.dir";
        $to_clean{clean_if_empty}{$io_trim_dn} = 1;
        mkpath($io_trim_dn);
        my $log_trim_dn = "$work_dn/trim.dir";
        mkpath($log_trim_dn);
        my $trim_sub_fn = "$work_dn/trim.submit";

        $pre_trim_job = 'pre_trim_job';
        print {$dfh} "JOB $pre_trim_job $trim_sub_fn DIR $io_trim_dn\n";
        print {$dfh} "VARS $pre_trim_job job_name=\"$pre_trim_job\"\n";
        print {$dfh} "RETRY $pre_trim_job 2\n";
        push @all_jobs, $pre_trim_job;

        my $trim_out = "$data_trim_dn/trimmed";
        my $trim_in;
        if ($pe_read1_fn) {
            $trim_in = "$pe_read1_fn $pe_read2_fn";
            if ($se_read_fn) {
                $trim_in .= " $se_read_fn";
            }
        }
        else {
            $trim_in = $se_read_fn;
        }

        open my $tsfh, '>', $trim_sub_fn
          or die "Unable to open file $trim_sub_fn for writing ($!). Stopped";

        my $opt_arg = '';
        print {$tsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

error     =  $io_trim_dn/error
output    =  $io_trim_dn/out
executable = $abs_bin
priority = $cur_priority

$config{run_gsnap}{trim_submit}
arguments = -T trim -Q $opt_Q -o $trim_out -p $data_trim_dn/trim_stats.txt -c $opt_c $trim_in
queue
END_SUBMIT
        close $tsfh;
    }    #generate pre-trim job

    #Figure out how many SE and PE tasks we should do given num_tasks total
    #tasks.
    #For the purposes of allocating tasks between SE and PE, we're just going
    #to go with file size ratios. SE tasks are a lot faster. Not sure about
    #the ratio so for right now, we'll just make them twice as big.
    my $se_tasks = 0;
    my $pe_tasks = 0;
#    warn "pe1_fn=$pe_read1_fn pe2_fn=$pe_read2_fn se_fn=$se_read_fn\n";
    if ($se_read_fn) {
        if ($pe_read1_fn) {
            my $se_fs = general_file_size($se_read_fn);
            my $pe_fs = general_file_size($pe_read1_fn);
            $se_tasks = int(2 * $num_tasks * ($se_fs / ($se_fs + $pe_fs)));

            #warn "initial se_tasks = $se_tasks se_fs=$se_fs pe_fs=$pe_fs\n";
            if ($se_tasks == 0) {
                $se_tasks = 1;
            }
            elsif ($se_tasks >= $num_tasks) {
                $se_tasks = max(1, $num_tasks - 1);
            }
            $pe_tasks = max($num_tasks - $se_tasks, 1);

            #warn "final se_tasks=$se_tasks pe_tasks = $pe_tasks\n";
        }
        else {
            $se_tasks = $num_tasks;
        }
    }
    else {
        $pe_tasks = $num_tasks;
    }
#    warn "pe_tasks=$pe_tasks se_tasks=$se_tasks\n";

    #If requested, set up a physical split
    #Remember, we do not do this if we've already quality trimmed, so the
    #counts we have are accurate.
    my @split_pe_job_nms;
    my $split_se_job_nm;
    my $se_split_prefix  = 'read_se_';
    my $pe1_split_prefix = 'read_pe1_';
    my $pe2_split_prefix = 'read_pe2_';

    my $data_split_dn;
    if ($opt_S) {
        $data_split_dn = "$data_work_dn/split";
        $to_clean{clean}{$data_split_dn} = 1;
        mkpath($data_split_dn) unless $s3_data_work_dn;
        my $io_split_dn = "$work_dn/split.dir";
        $to_clean{clean_if_empty}{$io_split_dn} = 1;
        mkpath($io_split_dn);
        my $log_split_dn = "$work_dn/split.dir";
        mkpath($log_split_dn);
        my $sp_sub_fn = "$work_dn/split.submit";

        if ($pe_read1_fn) {
            my $pe_split_reads = int(($pe_read_cnt / $pe_tasks) + 1);
            my $job_nm = 'gsnap_split_pe1';
            print {$dfh} "JOB $job_nm $sp_sub_fn DIR $io_split_dn\n"
              . "VARS $job_nm in_fn=\"$pe_read1_fn\" prefix=\"$pe1_split_prefix\" "
              . "job_name=\"$job_nm\" num_reads=\"$pe_split_reads\"\n";
            print {$dfh} "RETRY $job_nm 2\n";
            push @split_pe_job_nms, $job_nm;
            push @all_jobs,$job_nm;
            $job_nm = 'gsnap_split_pe2';
            print {$dfh} "JOB $job_nm $sp_sub_fn DIR $io_split_dn\n"
              . "VARS $job_nm in_fn=\"$pe_read2_fn\" prefix=\"$pe2_split_prefix\" "
              . "job_name=\"$job_nm\" num_reads=\"$pe_split_reads\"\n";
            print {$dfh} "RETRY $job_nm 2\n";
            push @split_pe_job_nms, $job_nm;
            push @all_jobs,$job_nm;
        }

        if ($se_read_fn) {
            my $se_split_reads = int(($se_read_cnt / $se_tasks) + 1);
            my $job_nm = 'gsnap_split_se';
            print {$dfh} "JOB $job_nm $sp_sub_fn DIR $io_split_dn\n"
              . "VARS $job_nm in_fn=\"$se_read_fn\" prefix=\"$se_split_prefix\" "
              . "job_name=\"$job_nm\" num_reads=\"$se_split_reads\"\n";
            print {$dfh} "RETRY $job_nm 2\n";
            $split_se_job_nm = $job_nm;
            push @all_jobs,$job_nm;
        }

        my $opt_args = '';
        if ($opt_F) {
            $opt_args = '-F';
        }
        #Create the submit file for splitting
        open my $sp_fh, '>', $sp_sub_fn
          or die "Unable to open file $sp_sub_fn for writing ($!). Stopped";

        print {$sp_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
error     =  $io_split_dn/error.\$(job_name)
output    =  $io_split_dn/out.\$(job_name)
executable = $abs_bin
$config{run_gsnap}{split_submit}
priority = $cur_priority

arguments = -T split $opt_args -o $data_split_dn -p \$(prefix) -c $opt_c -N \$(num_reads) \$(in_fn)
queue
END_SUBMIT
        close $sp_fh;
        chmod 0755, $sp_sub_fn;

    }

    #Set up the alignment jobs
    my $data_aln_dn       = "$data_work_dn/alignments";
    $to_clean{clean}{$data_aln_dn} = 1;
    mkpath($data_aln_dn) unless $s3_data_work_dn;
    my $io_aln_dn = "$work_dn/aln.dir";
    $to_clean{clean_if_empty}{$io_aln_dn} = 1;
    mkpath($io_aln_dn);
    my $log_aln_dn = "$work_dn/aln.dir";
    mkpath($log_aln_dn);
    my $aln_sub_fn = "$work_dn/aln.submit";

    my @aln_jobs;

    foreach my $task_num (0 .. $se_tasks - 1) {

        if ($se_read_fn) {
            my $job_name = "gsnap_aln_se_${task_num}";
            my $in_se_fn;
            my $set      = '';
            my $bam_fn   = "$data_aln_dn/aln_se_${task_num}.bam";
            my $stats_fn = "$data_aln_dn/aln_se_${task_num}.stats";
            my $trim_out_arg = '';
            if ($opt_O) {
                $trim_out_arg = "-O $data_trim_dn/SE_trimmed_${task_num}";
            }
            if ($opt_S) {
                my $split_suffix = sprintf "%05u", $task_num;
                $in_se_fn = "$data_split_dn/$se_split_prefix$split_suffix";
            }
            else {
                $in_se_fn = $se_read_fn;
                $set      = "$task_num/$num_tasks";
            }
            push @aln_jobs, $job_name;
            print {$dfh} "JOB $job_name $aln_sub_fn DIR $io_aln_dn\n";
            print {$dfh}
              "VARS $job_name  bam_fn=\"$bam_fn\" job_name=\"$job_name\" trim_fq=\"$trim_out_arg\" "
              . "set=\"$set\" stats_fn=\"$stats_fn\" in1=\"$in_se_fn\" in2=\"\" \n";
            print {$dfh} "RETRY $job_name 2\n";
            push @all_jobs,$job_name;
            if ($pre_trim_job) {
                print {$dfh} "Parent $pre_trim_job Child $job_name\n";
            }
            elsif ($split_se_job_nm) {
                print {$dfh} "Parent $split_se_job_nm Child $job_name\n";
            }
        }
    }
    foreach my $task_num (0 .. $pe_tasks - 1) {
        if ($pe_read1_fn) {
            my $job_name = "gsnap_aln_pe_${task_num}";
            my $bam_fn   = "$data_aln_dn/aln_pe_${task_num}.bam";
            my $stats_fn = "$data_aln_dn/aln_pe_${task_num}.stats";
            my $trim_out_arg = '';
            if ($opt_O) {
                $trim_out_arg = "-O $data_trim_dn/PE_trimmed_${task_num}";
            }
            my $in_pe1_fn;
            my $in_pe2_fn;
            my $set = '';
            if ($opt_S) {
                my $split_suffix = sprintf "%05u", $task_num;
                $in_pe1_fn = "$data_split_dn/$pe1_split_prefix$split_suffix";
                $in_pe2_fn = "$data_split_dn/$pe2_split_prefix$split_suffix";
            }
            else {
                $in_pe1_fn = $pe_read1_fn;
                $in_pe2_fn = $pe_read2_fn;
                $set       = "$task_num/$num_tasks";
            }
            push @aln_jobs, $job_name;
            print {$dfh} "JOB $job_name $aln_sub_fn DIR $io_aln_dn\n";
            print {$dfh}
              "VARS $job_name  bam_fn=\"$bam_fn\" job_name=\"$job_name\" trim_fq=\"$trim_out_arg\" "
              . "set=\"$set\" stats_fn=\"$stats_fn\" in1=\"$in_pe1_fn\" in2=\"$in_pe2_fn\"\n";
            print {$dfh} "RETRY $job_name 2\n";
            push @all_jobs,$job_name;
            if ($pre_trim_job) {
                print {$dfh} "Parent $pre_trim_job Child $job_name\n";
            }
            else {
                foreach my $split_nm (@split_pe_job_nms) {
                    print {$dfh} "Parent $split_nm Child $job_name\n";
                }
            }
        }
    }

    open my $asfh, '>', $aln_sub_fn
      or die "Unable to open file $aln_sub_fn for writing ($!). Stopped";

    my $opt_arg = '';
    if ($opt_L) {
        $opt_arg .= " -L";
    }
    if ($opt_Q and $opt_S) {

        #Don't pass on -Q if we've already done it. If -S is not specified
        #then we trimmed everything in one hunk in a previous step.
        $opt_arg .= " -Q $opt_Q";
    }
    if ($opt_u) {
        $opt_arg .= " -u";
    }
    if (!$opt_S) {

        #virtual split
        $opt_arg .= " -s \\\$(set)";
    }

    my $submit_requirements = $config{run_gsnap}{aln_submit};
    if ($opt_M) {
        my $request_kb = $opt_M * 1_000_000;
        $submit_requirements =~ s/Image_Size = \d+/Image_Size = $request_kb/;
    }

    print {$asfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK)
error     =  $io_aln_dn/error.\$(job_name)
output    =  $io_aln_dn/out.\$(job_name)
executable = $abs_bin
priority = $cur_priority

$submit_requirements

arguments = -T aln $opt_arg -R $opt_R -o \$(bam_fn) -p \$(stats_fn) -c $opt_c \$(trim_fq) \$(in1) \$(in2)
queue
END_SUBMIT
    close $asfh;

    #Set up merging (includes indexing and final move to output)

    my $merge_jn;

    #merge -o fn dn
    my $io_merge_dn = "$work_dn/merge.dir";
    $to_clean{clean_if_empty}{$io_merge_dn} = 1;
    mkpath($io_merge_dn);
    my $log_merge_dn = "$work_dn/merge.dir";
    mkpath($log_merge_dn);
    my $merge_sub_fn = "$work_dn/merge.submit";

    $merge_jn = 'gsnap_merge';
    print {$dfh} "JOB $merge_jn $merge_sub_fn DIR $io_merge_dn\n";
    print {$dfh} "VARS $merge_jn job_name=\"$merge_jn\"\n";
    print {$dfh} "RETRY $merge_jn 2\n";
    push @all_jobs, $merge_jn;
    foreach my $par (@aln_jobs) {
        print {$dfh} "Parent $par Child $merge_jn\n";
    }

    $opt_arg = '';
    if ($opt_p) {
        $opt_arg .= "-p $opt_p ";
    }
    if ($pre_trim_job) {
        $opt_arg .= "-t $data_trim_dn/trim_stats.txt ";
    }
    open my $msfh, '>', $merge_sub_fn
      or die "Unable to open file $merge_sub_fn for writing ($!). Stopped";

    print {$msfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

$config{run_gsnap}{merge_submit}

error     =  $io_merge_dn/stderr
output    =  $io_merge_dn/stdout
executable = $abs_bin
arguments  = -T merge -c $opt_c -o $opt_o $opt_arg $data_aln_dn
priority = $cur_priority
END_SUBMIT

    print {$msfh} "queue\n";
    close $msfh;

    #Set up collecting trimmed FQ (if requested)

    my $collect_trimmed_jn;

    if ($opt_O) {
        #collect_trimmed -o fn dn
        my $io_collect_trimmed_dn = "$work_dn/collect_trimmed.dir";
        $to_clean{clean_if_empty}{$io_collect_trimmed_dn} = 1;
        mkpath($io_collect_trimmed_dn);
        my $log_collect_trimmed_dn = "$work_dn/collect_trimmed.dir";
        mkpath($log_collect_trimmed_dn);
        my $collect_trimmed_sub_fn = "$work_dn/collect_trimmed.submit";

        $collect_trimmed_jn = 'gsnap_collect_trimmed';
        print {$dfh} "JOB $collect_trimmed_jn $collect_trimmed_sub_fn DIR $io_collect_trimmed_dn\n";
        print {$dfh} "VARS $collect_trimmed_jn job_name=\"$collect_trimmed_jn\"\n";
        print {$dfh} "RETRY $collect_trimmed_jn 2\n";
        push @all_jobs, $collect_trimmed_jn;
        foreach my $par (@aln_jobs) {
            print {$dfh} "Parent $par Child $collect_trimmed_jn\n";
        }

        open my $msfh, '>', $collect_trimmed_sub_fn
          or die "Unable to open file $collect_trimmed_sub_fn for writing ($!). Stopped";

        print {$msfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

$config{run_gsnap}{collect_trimmed_submit}

error     =  $io_collect_trimmed_dn/stderr
output    =  $io_collect_trimmed_dn/stdout
executable = $abs_bin
arguments  = -T collect_trimmed -c $opt_c -o $opt_O $data_trim_dn
priority = $cur_priority
END_SUBMIT

        print {$msfh} "queue\n";
        close $msfh;
    }

    #Set up cleanup, if requested

    #Unfortunately, multiple executables is (according to the 7.6 condor manual)
    #not guaranteed to work. Therefore we can't just interleave an executable of
    #s3cmd (to delete s3 based files) with an executable of 'rm' for file system
    #based files. For this reason, we (possibly) create two different submit
    #files, one to delete s3 based files and another to delete filesystem based
    #files.

    my $log_clean_dn = "$work_dn/clean.dir";
    mkpath($log_clean_dn);
    if (!$opt_K or $opt_K != -1) {

        my @fs_to_delete_if_empty;
        foreach my $fn (keys %{ $to_clean{clean_if_empty} }) {
            push @fs_to_delete_if_empty, $fn;
        }
        if (@fs_to_delete_if_empty) {
            my $clean_jn     = 'gsnap_fsclean_empty';
            my $clean_sub_fn = "$work_dn/fsclean_empty.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $job (@all_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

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
            my $clean_jn     = 'gsnap_s3clean';
            my $clean_sub_fn = "$work_dn/s3clean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            print {$dfh} "RETRY $clean_jn 2\n";
            foreach my $job (@all_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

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
            my $clean_jn     = 'gsnap_fsclean';
            my $clean_sub_fn = "$work_dn/fsclean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            print {$dfh} "RETRY $clean_jn 2\n";
            foreach my $job (@all_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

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
elsif ($opt_T eq 'trim') {
    # -T trim -o out_lst -Q sel [-p cnt_fn] -c cfg in_lst
    my ($pe_read1_fn, $pe_read2_fn, $se_read_fn) = ('', '', '');
    my $s3_in = 0;
    if (@ARGV == 1) {
        $se_read_fn = shift;
        if ($se_read_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
        else {
            $se_read_fn = abs_path($se_read_fn);
        }
    }
    elsif (@ARGV == 2) {
        $pe_read1_fn = shift;
        $pe_read2_fn = shift;
        if ($pe_read1_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
    }
    elsif (@ARGV == 3) {
        $pe_read1_fn = shift;
        $pe_read2_fn = shift;
        $se_read_fn  = shift;

        if ($pe_read1_fn =~ m/^S3:/i) {
            $s3_in = 1;
        }
    }
    else {
        die "Expected 1, 2, or 3 read files. Got @ARGV.\n";
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    } else {
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
    }

    #If they're in S3, localize the input files first
    if ($s3_in and $pe_read1_fn) {
        my ($tmp1_fh, $tmp_pe1_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp1_fh;
        general_copy($pe_read1_fn, $tmp_pe1_fn);
        $pe_read1_fn = $tmp_pe1_fn;
    }
    if ($s3_in and $pe_read2_fn) {
        my ($tmp2_fh, $tmp_pe2_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp2_fh;
        general_copy($pe_read2_fn, $tmp_pe2_fn);
        $pe_read2_fn = $tmp_pe2_fn;
    }

    if ($s3_in and $se_read_fn) {
        my ($tmp3_fh, $tmp_se_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $tmp3_fh;
        general_copy($se_read_fn, $tmp_se_fn);
        $se_read_fn = $tmp_se_fn;
    }


    #Do the trimming, capturing the log information
    my %stats = (
        input_pairs       => 0,
        input_singles     => 0,
        pairs_discarded   => 0,
        singles_discarded => 0,
    );

    #We may end up with two SE output files. This happens when we have three
    #input files. The first two, paired end reads will end up with some SE
    #reads and then the SE file will also have SE reads. We'll concatenate
    #these before returning.
    my ($pe_1_out_fn, $pe_2_out_fn, $se_1_out_fn, $se_2_out_fn);

    #PE trimming
    if ($pe_read1_fn) {
        if ($s3_out) {
            my ($tmp1_fh, $tmp_pe1_fn) =
              tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmp1_fh;
            $pe_1_out_fn = $tmp_pe1_fn;
            my ($tmp2_fh, $tmp_pe2_fn) =
              tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmp2_fh;
            $pe_2_out_fn = $tmp_pe2_fn;
            my ($tmps_fh, $tmp_se_fn) =
              tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmps_fh;
            $se_1_out_fn = $tmp_se_fn;
        }
        else {
            $pe_1_out_fn = "${opt_o}_PE1";
            $pe_2_out_fn = "${opt_o}_PE2";
            $se_1_out_fn = "${opt_o}_SE";
        }

        if ($opt_Q eq 'sickle') {
            my $sickle_bin   = $config{sickle}{sickle_bin};
            my $sickle_parms = $config{sickle}{sickle_parms} || '';
            sickle_trim('pe', $sickle_bin, $sickle_parms, $pe_read1_fn, $pe_read2_fn,
                                       $pe_1_out_fn, $pe_2_out_fn, $se_1_out_fn, \%stats);
        } elsif ($opt_Q eq 'cutadapt') {
            my $cutadapt_bin   = $config{cutadapt}{cutadapt_bin};
            my $cutadapt_version = `$cutadapt_bin --version`;
            $cutadapt_version =~ s/\R$//;
            #For cutadapt we may want to do either 1 or 2 rounds of trimming.
            #If we're going to do 2 rounds, we need to create tmp files to
            #contain the intermediate results.
            my $parms1 =  $config{cutadapt}{pe1_parms};
            $parms1 =~ s/\s+/ /g;
            my $parms2 =  $config{cutadapt}{pe2_parms};
            if (!$parms2) {
                cutadapt_trim('pe', $cutadapt_version, $cutadapt_bin, $parms1, $pe_read1_fn, $pe_read2_fn,
                                              $pe_1_out_fn, $pe_2_out_fn, \%stats);
            } else {
                $parms2 =~ s/\s+/ /g;
                my ($tmp1_fh, $tmp_pe1_fn) =
                  tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
                close $tmp1_fh;
                my ($tmp2_fh, $tmp_pe2_fn) =
                  tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
                close $tmp2_fh;
                #When I call cutadapt trim twice, the stats get a bit
                #scrambled, because it adds the input pairs. We don't want to
                #do that twice, so we save the input from the first round and
                #then restore it.
                cutadapt_trim('pe', $cutadapt_version, $cutadapt_bin, $parms1, $pe_read1_fn, $pe_read2_fn,
                                              $tmp_pe1_fn, $tmp_pe2_fn, \%stats);
                my $input_singles = $stats{input_singles} || 0;
                my $input_pairs = $stats{input_pairs} || 0;
                cutadapt_trim('pe', $cutadapt_version, $cutadapt_bin, $parms2, $tmp_pe1_fn, $tmp_pe2_fn,
                                              $pe_1_out_fn, $pe_2_out_fn, \%stats);
                $stats{input_singles} = $input_singles;
                $stats{input_pairs}   = $input_pairs;
            }

        } else {
            die "Unexpected trim type $opt_Q. Stopped";
        }
    }

    #SE trimming
    #Note that if we also did PE trimming we will need to concatenate the SE
    #results.
    if ($se_read_fn) {
        if ($s3_out or $se_1_out_fn) {
            my ($tmps_fh, $tmp_se_fn) =
              tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmps_fh;
            $se_2_out_fn = $tmp_se_fn;
        }
        else {
            $se_2_out_fn = "${opt_o}_SE";
        }
        if ($opt_Q eq 'sickle') {
            my $sickle_bin   = $config{sickle}{sickle_bin};
            my $sickle_parms = $config{sickle}{sickle_parms} || '';
            sickle_trim('se', $sickle_bin, $sickle_parms, $se_read_fn, '',
                                       $se_2_out_fn, '', '', \%stats);
        } elsif ($opt_Q eq 'cutadapt') {
            my $cutadapt_bin   = $config{cutadapt}{cutadapt_bin};
            my $cutadapt_version = `$cutadapt_bin --version`;
            $cutadapt_version =~ s/\R$//;
            my $parms1 =  $config{cutadapt}{se1_parms};
            $parms1 =~ s/\s+/ /g;
            my $parms2 =  $config{cutadapt}{se2_parms};
            if (!$parms2) {
                cutadapt_trim('se', $cutadapt_version, $cutadapt_bin, $parms1, $se_read_fn, '',
                                           $se_2_out_fn, '', \%stats);
            } else {
                $parms2 =~ s/\s+/ /g;
                my ($tmp1_fh, $tmp_se1_fn) =
                  tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
                close $tmp1_fh;
                #When I call cutadapt trim twice, the stats get a bit
                #scrambled, because it adds the input pairs. We don't want to
                #do that twice, so we save the input from the first round and
                #then restore it.
                cutadapt_trim('se', $cutadapt_version, $cutadapt_bin, $parms1, $se_read_fn, '',
                                           $tmp_se1_fn, '', \%stats);
                my $input_singles = $stats{input_singles} || 0;
                cutadapt_trim('se', $cutadapt_version, $cutadapt_bin, $parms2, $tmp_se1_fn, '',
                                           $se_2_out_fn, '', \%stats);
                $stats{input_singles} = $input_singles;
            }
        } else {
            die "Unexpected trim type $opt_Q. Stopped";
        }

    }

    #If we have SE reads from both sources, concatenate them.
    #Either way, ensure that our results are in $se_1_out_fn.
    if ($se_1_out_fn and $se_2_out_fn) {
        my $cmd = "cat $se_2_out_fn>>$se_1_out_fn";
        (system($cmd) == 0)
          or die "Unable to $cmd ($!). Stopped";
        undef $se_2_out_fn;
    }
    elsif ($se_2_out_fn) {
        $se_1_out_fn = $se_2_out_fn;
        undef $se_2_out_fn;
    }

    #If our results should be on S3, copy them there.
    if ($s3_out) {
        if ($pe_1_out_fn) {
            general_copy($pe_1_out_fn, "${opt_o}_PE1");
            general_copy($pe_2_out_fn, "${opt_o}_PE2");
        }
        if ($se_1_out_fn) {
            general_copy($se_1_out_fn, "${opt_o}_SE");
        }
    }

    #If we've been asked for trimming stats take care of it
    if ($opt_p) {
        my $s3_stats = 0;
        my $ofn;
        if ($opt_p =~ m/^S3:/i) {
            $s3_stats = 1;
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmp_fh;
            $ofn = $tmp_fn;
        }
        else {
            $ofn = $opt_p;
        }
        open my $ofh, '>', $ofn
          or die "Unable to open file $ofn for writing ($!). Stopped";
        print {$ofh} "PairsIn=$stats{input_pairs} PairsDiscarded=$stats{pairs_discarded} "
          . "SingleIn=$stats{input_singles} SinglesDiscarded=$stats{singles_discarded}\n";
        close $ofh;

        if ($s3_stats) {
            general_copy($ofn, $opt_p);
        }
    }
    exit;
}
elsif ($opt_T eq 'split') {

    # split [-F] -o out_dn -p prefix -N # fq_fn
    my $read_fn = shift;
    my $s3_in   = 0;
    if ($read_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    my $s3_out       = 0;
    my $split_out_dn = $opt_o;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        $split_out_dn = tempdir(DIR => $local_dn, CLEANUP => !$DEBUG);
    }
    else {
        mkpath($opt_o);
    }

    #If in S3, localize the input file first
    if ($s3_in) {
        my $suffix = '';
        if ($read_fn =~ m/\.([^\/.]+)$/) {
            $suffix = ".$1";
        }
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => $suffix
        );
        close $tmp_fh;
        general_copy($read_fn, $tmp_fn);
        $read_fn = $tmp_fn;
    }

    my $cat_cmd = 'cat';
    if ($read_fn =~ m/\.gz$/) {
        $cat_cmd = 'zcat';
    }
    elsif ($read_fn =~ m/\.bz2$/) {
        $cat_cmd = 'bzcat';
    }
    my $split_lines = $opt_N * 4;
    if ($opt_F) {
        $split_lines = $opt_N * 2;
    }
    my $split_cmd   = "$cat_cmd $read_fn";
    $split_cmd .= "|split -l $split_lines -a 5 -d - $split_out_dn/$opt_p";
    $split_cmd = "/bin/bash -c \"set -o pipefail;$split_cmd\"";
    if (system($split_cmd) != 0) {
            my $host = `hostname`; chomp $host;
            die "Unable to run cmd $split_cmd ($!) (on $host). Stopped.\n";
    }

    if ($s3_out) {

        #Copy results up to S3
        general_copy("$split_out_dn/", "$opt_o/", 1);
    }
    exit;
}
elsif ($opt_T eq 'aln') {

    # aln -R fn -o bam [-O fn] [-u] [-L sel] [-p cnt_fn] [-Q] read1_fn [read2_fn]

    #We localise the reference data if it is an S3 address or if -L R
    #is specified. In either case, we do not re-copy the reference sequence if
    #it is already present on this node.
    my $ref_dn = $opt_R;
    if ($ref_dn !~ m/^S3:/i and $ref_dn !~ m{^/}) {

        #Note: Don't use abs_path as that will remove symlinks that we may
        #want to preserve for naming purposes. That is, we use symlinks to
        #disambiguate mouse_ref_genome and human_ref_genome for example.
        $ref_dn = cwd() . "/$ref_dn";
    }
    if ($ref_dn =~ m/^S3:/i or !$opt_L) {
        my $local_ref_dn = "$local_dn/ref_data";
        if (!-d $local_ref_dn) {
            #This may be used by other users, so make it fully open.
            my $old_mask = umask 0000;
            mkdir $local_ref_dn;
            umask $old_mask;
        }

        #The timeout here probably should be in the config file...
        general_shared_copy($opt_R, $local_ref_dn, 40);
        $ref_dn =~ s/.*\//$local_ref_dn\//;
    }

    #For gsnap, the db_name is the common prefix for the index files. We
    #promise never to have more than one per directory, so we grab the name
    #by looking for <db>.version.
    my $db_nm = (glob("$ref_dn/*.version"))[0];
    $db_nm =~ s/.*\///;
    $db_nm =~ s/\.version$//;

    my $read1_fn = shift;
    my $read2_fn = '';
    if (@ARGV) {
        $read2_fn = shift;
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }
    my $s3_in = 0;
    if ($read1_fn =~ m/^S3:/i) {
        $s3_in = 1;
    }

    #If in S3, localize the input files first
    if ($s3_in) {
        my $suffix = '';
        if ($read1_fn =~ m/\.([^\/.]+)$/) {
            $suffix = ".$1";
        }
        my ($tmp1_fh, $tmp1_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => $suffix
        );
        close $tmp1_fh;
        general_copy($read1_fn, $tmp1_fn);
        $read1_fn = $tmp1_fn;
        if ($read2_fn) {
            my ($tmp2_fh, $tmp2_fn) = tempfile(
                UNLINK => !$DEBUG,
                DIR    => $local_dn,
                SUFFIX => $suffix
            );
            close $tmp2_fh;
            general_copy($read2_fn, $tmp2_fn);
            $read2_fn = $tmp2_fn;
        }
    }

    my ($pe1_read_fn, $pe2_read_fn, $se_read_fn);
    if ($read2_fn) {
        $pe1_read_fn = $read1_fn;
        $pe2_read_fn = $read2_fn;
    }
    else {
        $se_read_fn = $read1_fn;
    }

    my %read_stats;
    #If we've been asked to quality trim we need to take care of that before
    #we align
    if ($opt_Q) {
        my $trim_out_dn;
        my $read_pref;
        if ($opt_O) {
            if ($opt_O =~ m/^(.*)\/([^\/]+)$/) {
                ($trim_out_dn, $read_pref) = ($1, $2);
            } else {
                die "$aln_usage\n-O must contain pathname and file prefix components. "
                  . "For example, '-O /.../my_results/read'.\n";
            }
            mkpath($trim_out_dn);
        } else {
            $trim_out_dn = tempdir(DIR => $local_dn, CLEANUP => !$DEBUG);
            $read_pref = 'read';
        }

        my ($stat_tmp_fh, $sfn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
        close $stat_tmp_fh;
        my $cmd = "$0 -T trim -Q $opt_Q -o $trim_out_dn/$read_pref -p $sfn -c $opt_c ";
        if ($pe1_read_fn) {
            $cmd .= "$pe1_read_fn $pe2_read_fn";
        }
        else {
            $cmd .= "$se_read_fn";
        }
        (system($cmd) == 0)
          or die "Unable to $cmd ($!). Stopped";

        #Swap the results of the trimming into the data to be aligned.
        if (-s "$trim_out_dn/${read_pref}_PE1") {
            $pe1_read_fn = "$trim_out_dn/${read_pref}_PE1";
            $pe2_read_fn = "$trim_out_dn/${read_pref}_PE2";
        }
        if (-s "$trim_out_dn/${read_pref}_SE") {
            $se_read_fn = "$trim_out_dn/${read_pref}_SE";
        }

        #Read the trimming stats into %read_stats;
        open my $fh, '<', $sfn
          or die "Unable to open file $sfn for reading ($!). Stopped";
        my $trim_stats = do {
            local $/ = undef;
            <$fh>;
        };

        #warn "trim_stats=$trim_stats\n";
        close $fh;
        my ($p_in, $p_disc, $s_in, $s_disc) = ($trim_stats =~ m/=(\d+)/g);
        %read_stats = (
            pairs_in        => $p_in,
            pairs_trimmed   => $p_disc,
            singles_in      => $s_in,
            singles_trimmed => $s_disc,
        );
    }

    my $local_ofn = $opt_o;

    #Because we may have trimmed PE reads, we may have both PE and SE reads to
    #align. We align both (if they exist) and merge the results.
    my $set_spec = '';
    if ($opt_s) {
        $set_spec = "-q $opt_s";
    }

    my @tmp_sams;

    #PE alignment
    if ($pe1_read_fn and -s $pe1_read_fn) {
        my ($tmp_fh, $tmp_sam_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => '.sam'
        );
        close $tmp_fh;

        #stdout is the SAM file, stderr we need to read for the # of processed
        #reads and also to tell if something went wrong (not clear if exit
        #code is always being set).
        my $cmd =
            "$gsnap_bin $config{run_gsnap}{aln_parms} -D $ref_dn -d $db_nm "
          . "$set_spec $pe1_read_fn $pe2_read_fn 2>&1 >$tmp_sam_fn";
        warn "CMD=$cmd\n" if ($DEBUG);
        my $status = 'OK';
        my $input_reads;
        my $keep_str;
        open my $efh, "$cmd|"
          or die "Unable to run $cmd ($!). Stopped";
        while (my $line = <$efh>) {
            $keep_str .= $line;
            chomp $line;
            if ($line =~ m/^Processed\s+(\d+)\s+queries/) {
                $input_reads = $1;
            }
            elsif ($line =~ m/Input is empty/) {
                $input_reads = 0;
            }
        }
        close $efh;
        if (!defined $input_reads) {
            my $host = `hostname`;
            chomp $host;
            #Note that it is OK for input reads to be 0
            die "Alignment $cmd silently failed (on $host).\nStderr=$keep_str Stopped";
        }
        if (!$read_stats{pairs_in}) {
            $read_stats{pairs_in} = $input_reads;
        }

        push @tmp_sams, $tmp_sam_fn;

 #Count all unique, aligned read names in the SAM file. This tells us how many
 #reads were aligned. If we see both ends of a fragment (/1 and/2) the
 #pair was aligned. If we see only /1 or/2, only a single end was aligned.
        my $cnt_cmd =
          "$sam_bin view -S -F 0x4 -X $tmp_sam_fn"  #only mapped reads
          . '|cut -f1,2'                            #only read names and flags
          . '|sed \'s/\t.*\([12]\).*/\/\1/\'' #convert flags to a /1 or /2 suffix
          . "|sort -u -T $local_dn" #Put read 1, 2 next to each other and only one of each
          . '|sed \'s/\/[12]$//\''  #strip the suffix back off
          . '|uniq -c'              #how many times did we see each end?
          . '|sed \'s/^ *//\' | sed \'s/ .*//\' '    #reduce to simple 1 or 2
          . '| sort | uniq -c';    #count how many 1s and 2s we have.
                                   #warn "cnt_cmd=$cnt_cmd\n";

        $cnt_cmd = "/bin/bash -c \"set -o pipefail;$cnt_cmd\"";
        my $aligned_reads = `$cnt_cmd`;
        if (my $rc = ($? >> 8)) {
            my $host = `hostname`; chomp $host;
            die "On $host Failed Count command: $cnt_cmd\nStatus is $rc. Stopped";
        }

        my $aln_singles = 0;
        if ($aligned_reads =~ m/(\d+)\s+1$/m) {
            $aln_singles = $1;
        }
        my $aln_pairs = 0;
        if ($aligned_reads =~ m/(\d+)\s+2$/m) {
            $aln_pairs = $1;
        }

        #        warn "aligned_reads=$aligned_reads\n";
        $read_stats{pairs_aligned}   = $aln_pairs;
        $read_stats{singles_aligned} = $aln_singles;
    }

    #SE alignment
    my $alignment_singles_in;
    if ($se_read_fn and -s $se_read_fn) {
        my ($tmp_fh, $tmp_sam_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => '.sam'
        );
        close $tmp_fh;

        #stdout is the SAM file, stderr we need to read for the # of processed
        #reads and also to tell if something went wrong (not clear if exit
        #code is always being set).
        my $cmd =
            "$gsnap_bin $config{run_gsnap}{aln_parms} -D $ref_dn -d $db_nm "
          . "$set_spec $se_read_fn 2>&1 >$tmp_sam_fn";
        my $status = 'OK';
        my $input_reads;
        my $keep_str;
        open my $efh, "$cmd|"
          or die "Unable to run $cmd ($!). Stopped";
        while (my $line = <$efh>) {
            $keep_str .= $line;
            chomp $line;
            if ($line =~ m/^Processed\s+(\d+)\s+queries/) {
                $input_reads = $1;
            }
            elsif ($line =~ m/Input is empty/) {
                $input_reads = 0;
            }
        }
        close $efh;
        if (!defined $input_reads) {

            #Note that it is OK for input reads to be 0
            my $host = `hostname`;
            chomp $host;
            die "Alignment $cmd silently failed (on $host).\nStderr=$keep_str Stopped";
        }

        #If pairs_in is already defined it means that we have single reads
        #only because we trimmed paired end reads and some became singles.
        #Therefore we already have the full input reads from the trimming
        #step. Don't add more here. If singles_in is already defined, the
        #input must have been singles and we trimmed, so again, we've already
        #go the right number.
        if (!$read_stats{pairs_in} and !$read_stats{singles_in}) {
            $read_stats{singles_in} = $input_reads;
        }

        push @tmp_sams, $tmp_sam_fn;

 #Count all unique, aligned read names in the SAM file. This tells us how many
 #reads were aligned. Here they are all singletons, so much simpler
 #than pairs
        my $cnt_cmd =
            "grep -v '^\@' $tmp_sam_fn"
          . "|awk '{if (and(\\\$2,0x4)==0) print \\\$1}'"
          . "|sort -u -T $local_dn"
          . '|wc -l';

        $cnt_cmd = "/bin/bash -c \"set -o pipefail;$cnt_cmd\"";
        my $aligned_reads = `$cnt_cmd`;
        if (my $rc = ($? >> 8)) {
            my $host = `hostname`; chomp $host;
            die "On $host Failed Count command: $cnt_cmd\nStatus is $rc. Stopped";
        }

        $aligned_reads =~ s/\s.*//;
        $read_stats{singles_aligned} = $aligned_reads;
    }

    #Now we have to merge the sam files (if we have more than one)
    #Unfortunately I think we have to convert to BAM before we can merge.

    my $unmapped = '-F 0x4';
    if ($opt_u) {
        $unmapped = '';
    }

    #samtools sort requires the prefix even though it is not being used for
    #the output (which -o sends on through the pipe). It is required because
    #when we need to do a merge sort it is used for the temp files. For this
    #reason it is critical that we not let these interfere with each other.
    #Hence the need for tempfile.
    my ($srt_tmp_fh, $srt_tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
    close $srt_tmp_fh;

    my @tmp_bams;
    foreach my $sam_fn (@tmp_sams) {
        my ($tmp_fh, $tmp_bam) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => '.sam'
        );
        close($tmp_fh);
        my $cmd = "$sam_bin view $unmapped -bhS $sam_fn "
          . "|$sam_bin sort -o - $srt_tmp_fn >$tmp_bam";


        (system($cmd) == 0)
          or die "Unable to execute $cmd ($!). Stopped";

        unlink $sam_fn;
        push @tmp_bams, $tmp_bam;
    }

    my $final_bam;
    if ($s3_out) {
        my ($tmp_fh, $tmp_bam_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => '.bam'
        );
        close $tmp_fh;
        $final_bam = $tmp_bam_fn;
    }

    if (scalar @tmp_bams > 1) {
        $final_bam ||= $opt_o;
        my $cmd = "$sam_bin merge -f $final_bam @tmp_bams";
        warn "MERGE_CMD=$cmd\n";
        (system($cmd) == 0)
          or die "Unable to execute $cmd ($!). Stopped";
    }
    elsif (!$s3_out) {

        #copy our single bam to output
        copy($tmp_bams[0], $opt_o)
           or die "Failed to copy to $opt_o ($!)\nStopped";
    }
    if ($s3_out) {

        #result could be either in final_bam (if we merged) or
        #in tmp_bams[0]
        $final_bam ||= $tmp_bams[0];
        general_copy($final_bam, $opt_o);
    }

    if ($opt_p) {
        my $s3_stats = 0;
        my $ofn;
        if ($opt_p =~ m/^S3:/i) {
            $s3_stats = 1;
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
            close $tmp_fh;
            $ofn = $tmp_fn;
        }
        else {
            $ofn = $opt_p;
        }
        open my $ofh, '>', $ofn
          or die "Unable to open file $ofn for writing ($!). Stopped";
        my $pi = $read_stats{pairs_in}        || 0;
        my $pd = $read_stats{pairs_trimmed}   || 0;
        my $pa = $read_stats{pairs_aligned}   || 0;
        my $si = $read_stats{singles_in}      || 0;
        my $sd = $read_stats{singles_trimmed} || 0;
        my $sa = $read_stats{singles_aligned} || 0;
        print {$ofh} "PairsIn=$pi ",
          "PairsDiscarded=$pd ",
          "PairsAligned=$pa ",
          "SinglesIn=$si ",
          "SinglesDiscarded=$sd ",
          "SinglesAligned=$sa ",
          "\n";
        close $ofh;

        if ($s3_stats) {
            general_copy($ofn, $opt_p);
        }
    }
    exit;
}
elsif ($opt_T eq 'merge') {

    #  merge -o fn dn
    my $in_dn      = shift;
    my $orig_in_dn = $in_dn;
    my $s3_in      = 0;
    if ($in_dn =~ m/^S3:/i) {
        $s3_in = 1;
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }

    if ($s3_in) {

        #copy them all down locally before merging
        my $local_merge_dn = tempdir(DIR => $local_dn, CLEANUP => !$DEBUG);
        general_copy("$in_dn/", $local_merge_dn, 1);
        $in_dn = $local_merge_dn;
    }

    my @in_fn = glob("$in_dn/*.bam");
    if (!@in_fn) {
        die "No input BAM files to merge in $orig_in_dn. Stopped";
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

    if (scalar @in_fn > 1) {

        #Usually we can just do one merge command, but sometimes we have too
        #many files. We assume that we can always merge at least 100 files at
        #a time. We do 100, merge the result with the next 99, and repeat
        #until done. Not as efficient as possible, but to date this is
        #extremely unusual (Jun 2016).
        my $max_mergeable = 100;
        my @tmps_todel;
        while (@in_fn) {
            my @merge_set = splice (@in_fn, 0, min($max_mergeable, scalar @in_fn));
            my $out_fn;
            if (!@in_fn) {
                #we're out of input, we'll merge to our final location
                $out_fn = $local_ofn;
            } else {
                #this is a temporary result for partial merges
                my ($tmp_fh, $tmp_fn) = tempfile(
                    UNLINK => 0,
                    DIR    => $local_dn
                );
                close $tmp_fh;
                push @tmps_todel, $tmp_fn;
                $out_fn = $tmp_fn;
                push @in_fn, $tmp_fn;
            }
            my $cmd = "$sam_bin merge -f $out_fn @merge_set";
            warn "MERGE_CMD=$cmd\n";
            (system($cmd) == 0 or $?)
              or die "Unable to execute cmd $cmd ($!, $?). Stopped";
            if (!-s $out_fn) {
                die "merge failed($cmd). No result file.\n";
            }
        }
        foreach my $fn (@tmps_todel) {
            unlink $fn;
        }
    } else {
        #merge of one file becomes a move
        move($in_fn[0], $local_ofn)
           or die "Failed to move to $local_ofn ($!).\nStopped";
    }

    #index
    my $cmd = "$sam_bin index $local_ofn";
    (system($cmd) == 0)
      or die "Unable to execute cmd $cmd ($!). Stopped";

    #move to final location
    #######MOVE INDEX TOO
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Failed to move to $opt_o ($!).\nStopped";
            move("${local_ofn}.bai", "${opt_o}.bai")
               or die "Failed to move to $opt_o ($!).\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
            general_copy("${local_ofn}.bai", "${opt_o}.bai");
        }
    }

    #if -p, merge stats results from
    #   -t argument (trim_stats file)
    #   aln.dir/*.stats
    if ($opt_p) {
        my %counts;
        if ($opt_t) {

            #We did a quality trim before splitting, grab the stats.
            my $local_trim_stats_fn;
            if ($opt_t =~ m/S3:/i) {
                my ($tmp_fh, $tmp_fn) =
                  tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
                close $tmp_fh;
                general_copy($opt_t, $tmp_fn);
                $local_trim_stats_fn = $tmp_fn;
            }
            else {
                $local_trim_stats_fn = $opt_t;
            }
            my $trim_stats = `cat $local_trim_stats_fn`;
            $trim_stats =~ s/\s+$//;
            foreach my $pair (split(/\s+/, $trim_stats)) {
                my ($key, $value) = split(/=/, $pair);
                if ($key) {
                    $counts{$key} = $value;
                }
            }
        }

        #Now gather all the stats files. They should all be in the aln
        #directory
        my @in_fn = glob("$in_dn/*.stats");
        if (!@in_fn) {
            die "No input stats files to merge in $orig_in_dn. Stopped";
        }
        foreach my $fn (@in_fn) {
            my $stats = `cat $fn`;
            $stats =~ s/\s+$//;
            foreach my $pair (split(/\s+/, $stats)) {
                my ($key, $value) = split(/=/, $pair);
                if (!$opt_t or $key !~ m/In$/) {

                    #if trimming was done before splitting we ignore the 'In'
                    #data here as it's not the original input.
                    $counts{$key} += $value;
                }
            }
        }
        my $local_ofn;
        my $s3_out = 0;
        if ($opt_p =~ m/^S3:/i) {
            $s3_out = 1;
        }
        if (!$s3_out) {

            #If we're not S3 based, make sure the output location exists.
            my (undef, $odn, undef) = File::Spec->splitpath($opt_p);
            if (!-d $odn) {
                mkpath($odn);
            }
            $local_ofn = $opt_p;
        }
        else {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => !$DEBUG,
                DIR    => $local_dn
            );
            close $tmp_fh;
            $local_ofn = $tmp_fn;
        }
        open my $ofh, '>', $local_ofn
          or die "Unable to open file $local_ofn for writing ($!). Stopped";
        if ($counts{PairsIn}) {
            my $pct_mapped =
              sprintf("%.2f", $counts{PairsAligned} * 100 / $counts{PairsIn});
            print {$ofh} "PairsIn: $counts{PairsIn} "
              . "PairsDiscarded: $counts{PairsDiscarded} "
              . "PairsAligned: $counts{PairsAligned} "
              . "PairsMappedPct: $pct_mapped ";
            if (!$counts{SinglesIn}) {
                my $pct_not_disc = sprintf(
                    "%.2f",
                    (
                        $counts{PairsIn} - (
                            $counts{PairsDiscarded} +
                              $counts{SinglesDiscarded}
                        )
                      ) * 100 / $counts{PairsIn}
                );
                my $pct_mapped = sprintf("%.2f",
                    ($counts{PairsAligned} + $counts{SinglesAligned}) * 100 /
                      $counts{PairsIn});
                print {$ofh} "SinglesDiscarded: $counts{SinglesDiscarded} "
                  . "SinglesAligned: $counts{SinglesAligned} "
                  . "FragmentsNotDiscardedPct: $pct_not_disc "
                  . "FragmentsMappedPct: $pct_mapped ";
            }
        }
        if ($counts{SinglesIn}) {
            my $pct_not_disc = sprintf("%.2f",
                ($counts{SinglesIn} - $counts{SinglesDiscarded}) * 100 /
                  $counts{SinglesIn});
            my $pct_mapped = sprintf("%.2f",
                $counts{SinglesAligned} * 100 / $counts{SinglesIn});
            print {$ofh} "SinglesIn: $counts{SinglesIn} "
              . "SinglesDiscarded: $counts{SinglesDiscarded} "
              . "SinglesAligned: $counts{SinglesAligned} "
              . "SinglesNotDiscardedPct: $pct_not_disc "
              . "SinglesMappedPct: $pct_mapped ";
        }
        print {$ofh} "\n";
        close ($ofh) 
           or die "Unable to close $local_ofn ($!). Stopped";

        #move stats to final location
        if ($local_ofn ne $opt_p) {
            if (!$s3_out) {
                move($local_ofn, $opt_p)
                  or die "Failed to move to $opt_p ($!)\nStopped";
            }
            else {
                general_copy($local_ofn, $opt_p);
            }
        }
    }
}
elsif ($opt_T eq 'collect_trimmed') {

    #  collect_trimmed -o fn dn
    my $in_dn      = shift;

    my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
    if (!-d $odn) {
        mkpath($odn);
    }

    #We can't trust the file system to tell us about all files that exist
    #anymore, but it's rather awkward to predict exactly what FQ files will be
    #here, so we're going to trust in a limited way. First,m we require at
    #least one FQ file, and second, if there are PE1 files, there must be
    #matching PE2 files (and vice versa).
    my $fq_files_exist = 0;

    #First we'll deal with any SE files
    #Their order doesn't matter
    my @se_fn = glob("$in_dn/*_SE");
    if (@se_fn) {
        my $cmd = "cat $in_dn/*_SE |gzip -c >${opt_o}_SE.fq.gz";
        $fq_files_exist = 1;
        (system($cmd) == 0)
           or die "Unable to run $cmd ($!). Stopped";
    }

    #Now any PE files, we need to make sure we process these in the same order
    my @pe1_fns = glob("$in_dn/*_PE1");
    my @pe2_fns = glob("$in_dn/*_PE2");
    if (scalar(@pe1_fns) != scalar(@pe2_fns)) {
        die "Unmatched PE FQ files in $in_dn.\n PE1=@pe1_fns\nPE2=@pe2_fns\nStopped";
    }
    if (@pe1_fns) {
        $fq_files_exist = 1;
        my $cmd = "cat $in_dn/*_PE1 |gzip -c >${opt_o}_PE1.fq.gz";
        (system($cmd) == 0)
           or die "Unable to run $cmd ($!). Stopped";
        $cmd = "cat $in_dn/*_PE2 |gzip -c >${opt_o}_PE2.fq.gz";
        (system($cmd) == 0)
           or die "Unable to run $cmd ($!). Stopped";
    }

    if (!$fq_files_exist) {
        die "Found no trimmed FQ files in location $in_dn. Stopped";
    }

}
else {
    die "Impossible to get here. Stopped";
}
exit;

sub count_reads {
    my ($fn, $fa_fq)  = @_;;

    my $s3_based = 0;
    $s3_based = 1 if ($fn =~ m/^S3:/i);

    if ($s3_based) {
        my $suffix = '';
        if ($fn =~ m/\.([^\/.]+)$/) {
            $suffix = ".$1";
        }
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => !$DEBUG,
            DIR    => $local_dn,
            SUFFIX => $suffix
        );
        close $tmp_fh;
        general_copy($fn, $tmp_fn);
        $fn = $tmp_fn;
    }

    my $cat_cmd = 'cat';
    if ($fn =~ m/\.gz$/) {
        $cat_cmd = 'zcat';
    }
    elsif ($fn =~ m/\.bz2$/) {
        $cat_cmd = 'bzcat';
    }

    my $num_lines_cmd = "$cat_cmd $fn|wc -l";
    $num_lines_cmd = "/bin/bash -c \"set -o pipefail;$num_lines_cmd\"";
    my $num_lines = `$num_lines_cmd`;
    if (my $rc = ($? >> 8)) {
        my $host = `hostname`; chomp $host;
        die "On $host Failed Count command: $num_lines_cmd\nStatus is $rc. Stopped";
    }
    #    my $split_num   = int($num_lines / (4 * $num_tasks) + 1) * 4;
    #    my $num_reads   = $split_num / 4;
    my $total_reads;
    if ($fa_fq eq 'fasta') {
        $total_reads = $num_lines / 2;
    } else {
        $total_reads = $num_lines / 4;
    }
    return $total_reads;
}

sub sickle_trim {
    my ($pairing, $sickle_bin, $sickle_parms,
        $in_read1_fn, $in_read2_fn,
        $out_1_fn, $out_2_fn, $out_3_fn, $stats_href) = @_;


    my ($tmpl_fh, $tmp_log_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
    close $tmpl_fh;

    my $trim_cmd;
    if ($pairing eq 'pe') {
       $trim_cmd = "$sickle_bin pe $sickle_parms -f $in_read1_fn -r $in_read2_fn "
          . "-o $out_1_fn -p $out_2_fn -s $out_3_fn >&$tmp_log_fn";
    } elsif ($pairing eq 'se') {
       $trim_cmd = "$sickle_bin se $sickle_parms -f $in_read1_fn "
          . "-o $out_1_fn >&$tmp_log_fn";
    } else {
        die "Unexpected pairing mode $pairing. Stopped";
    }

    (system($trim_cmd) == 0)
      or die "sickle trimming with $trim_cmd failed ($!). Stopped";

    open my $lfh, '<', $tmp_log_fn
      or die "Unable to open file $tmp_log_fn for reading ($!). Stopped";

    my $trim_stats = do {
        local $/ = undef;    # input record separator undefined
        <$lfh>;
    };
    close $lfh;

    my ($input_pairs, $pairs_kept, $pairs_discarded,
        $input_singles, $singles_kept, $singles_discarded) = (0,0,0,0,0,0);
    if ($pairing eq 'pe') {
        if ($trim_stats =~ m/FastQ paired records kept:\s(\d+)/) {
            $pairs_kept = $1 / 2;
        }
        else {
            die "Unexpected trim log from Sickle: $trim_stats. Stopped";
        }
        if ($trim_stats =~ m/FastQ paired records discarded:\s(\d+)/) {
            $pairs_discarded = $1 / 2;
        }
        else {
            die "Unexpected trim log from Sickle: $trim_stats. Stopped";
        }
        if ($trim_stats =~ m/FastQ single records discarded:\s(\d+)/) {
            $singles_discarded = $1;
        }
        else {
            die "Unexpected trim log from Sickle: $trim_stats. Stopped";
        }
        $input_pairs = $pairs_kept + $pairs_discarded + $singles_discarded;
    } else {
        if ($trim_stats =~ m/FastQ records kept:\s(\d+)/) {
            $singles_kept = $1;
        }
        else {
            die "Unexpected trim log from Sickle: $trim_stats. Stopped";
        }
        if ($trim_stats =~ m/FastQ records discarded:\s(\d+)/) {
            $singles_discarded = $1;
        }
        else {
            die "Unexpected trim log from Sickle: $trim_stats. Stopped";
        }
        $input_singles = $singles_kept + $singles_discarded;
    }

    $stats_href->{pairs_discarded}   += $pairs_discarded;
    $stats_href->{singles_discarded} += $singles_discarded;
    $stats_href->{input_pairs}       += $input_pairs;
    $stats_href->{input_singles}     += $input_singles;
}

#As of cutadapt v 1.9.1 we need to run twice in order to deal with NextSeq
#terminal polyG which is erroneously labelled as high base quality.
sub cutadapt_trim {
    my ($pairing, $version, $bin, $parms,
        $in_read1_fn, $in_read2_fn,
        $out_1_fn, $out_2_fn, $stats_href) = @_;


    my ($tmpl_fh, $tmp_log_fn) = tempfile(UNLINK => !$DEBUG, DIR => $local_dn);
    close $tmpl_fh;

    my $trim_cmd;
    my $format_opt = '';
    if ($version =~ m/^[12]\./) {
        $format_opt = '-f fastq';
    }
    if ($pairing eq 'pe') {
       $trim_cmd = "$bin $parms $format_opt -o $out_1_fn -p $out_2_fn $in_read1_fn $in_read2_fn >&$tmp_log_fn";
    } elsif ($pairing eq 'se') {
       $trim_cmd = "$bin $parms $format_opt -o $out_1_fn $in_read1_fn>&$tmp_log_fn";
    } else {
        die "Unexpected pairing mode $pairing. Stopped";
    }
    warn "TRIM_CMD=$trim_cmd\n" if ($DEBUG);
    (system($trim_cmd) == 0)
      or die "cutadapt trimming with $trim_cmd failed ($!). Stopped";

    open my $lfh, '<', $tmp_log_fn
      or die "Unable to open file $tmp_log_fn for reading ($!). Stopped";

    my $trim_stats = do {
        local $/ = undef;    # input record separator undefined
        <$lfh>;
    };
    close $lfh;

    my ($input_pairs, $pairs_kept, $pairs_discarded,
        $input_singles, $singles_kept, $singles_discarded) = (0,0,0,0,0,0);
    if ($pairing eq 'pe') {
        if ($trim_stats =~ m/Total read pairs processed:\s+([0-9,]+)/) {
            ($input_pairs = $1) =~ s/,//g;
            ###No idea why this is doubled.
            ##As of 5/25/16 I am no longer seeing this doubled. No idea why
            #this might have changed.
            #$input_pairs /= 2;
        }
        else {
            die "Unexpected trim log from cutadapt $trim_stats. Stopped";
        }
        if ($trim_stats =~ m/Pairs written \(passing filters\):\s+([0-9,]+)/) {
            ($pairs_kept = $1) =~ s/,//g;
        }
        else {
            die "Unexpected trim log from cutadapt $trim_stats. Stopped";
        }
        $pairs_discarded = $input_pairs - $pairs_kept;
    } else {
        if ($trim_stats =~ m/Total reads processed:\s+([0-9,]+)/) {
            ($input_singles = $1) =~ s/,//g;
            ###As of 2/22/16 I'm not seeing this doubled for SE reads. Did I
            #not check this for SE? Or is there some other circumstance that
            #is different? Was this a problem in an old version?
            #$input_singles /= 2;
        }
        else {
            die "Unexpected trim log from cutadapt $trim_stats. Stopped";
        }
        if ($trim_stats =~ m/Reads written \(passing filters\):\s+([0-9,]+)/) {
            ($singles_kept = $1) =~ s/,//g;
        }
        else {
            die "Unexpected trim log from cutadapt $trim_stats. Stopped";
        }
        $singles_discarded = $input_singles - $singles_kept;
    }

    if ($DEBUG) {
        warn "Adding: pd:$pairs_discarded sd:$singles_discarded ip:$input_pairs is:$input_singles\n";
    }
    $stats_href->{pairs_discarded}   += $pairs_discarded;
    $stats_href->{singles_discarded} += $singles_discarded;
    $stats_href->{input_pairs}       += $input_pairs;
    $stats_href->{input_singles}     += $input_singles;
}
