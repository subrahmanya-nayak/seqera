#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  bam2simple_counts.pl
#
#        USAGE:  ./bam2simple_counts.pl
#
#  DESCRIPTION:  Combine a BAM file and a GFF file to produce a file of
#  RNASeq counts.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  07/21/11 16:52:04 EDT
#     REVISION:  ---
#     REVISION HISTORY:
#    0.62 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.61 John Calley 9/19/23
#      --Removed some vestigial references to ancient piperun and sandbox_bin
#    0.60 John Calley 9/19/23
#      --Added a -T $local_dn to a sort command that as far as I know never
#      had a problem using /tmp but certainly could.
#      --setup_multiple has depended on all the ouptu files from its input
#      being present before it ran. This has become increasingly problematic
#      Now it explicitly checks for the expected number of input files and
#      waits for a limited number of minutes for them to appear.
#      This was a serious bug, present since at least March, 2023. Possibly
#      earlier that resulted (depending on cluster/file system issues in 
#      some (could be many) multiply aligned reads being ignored.
#    0.59 John Calley 8/22/23
#      --Unique_counts, multiple_counts, and merge_counts now all write
#      initially to a tempfile on the execution host and then copy to the
#      final output file.
#    0.58 John Calley 2/14/23
#      --Fixed another now fatal warning
#    0.57 John Calley 2/13/23
#      --Fixed a now fatal warning
#    0.56 John Calley 1/27/23
#      --Moved sub_edit to util/condor
#    0.55 John Calley 12/17/21
#      --Silly typo, the condor_submit_dag ciommand was being printed before
#      the sub_edit command
#    0.54 John Calley 1/6/20
#      --We ran into a problem running out of memory with large single cell
#      data sets in the merge-counts step. Changed so that the merge is done
#      on a per-cell basis to avoid the issue.
#    0.53 John Calley 6/11/19
#      --Fixed an error message that occured with bam files missing NH tags
#      that could produce massive excess error output.
#    0.52 John Calley 3/11/19
#      --Changed single cell ID parsing from read names to allow for an
#      optional UMI to follow the cell id. That is:
#          (AAAAAAAA,TTTTTTT)     --Cell id =AAAAAAAA, UMI=TTTTTTT
#          (AAAAAAAA)             --Cell ID, no UMI
#          (,TTTTTTTT)            --UMI, no Cell ID
#    0.51 John Calley 12/22/18
#      --Fixed missing heading in final count file.
#    0.50 John Calley 12/21/18
#      ---S for 'Single Cell' mode. Read names must contain parenthesized cell
#      id and count files will contain a CellID column (column #6).
#    0.49 John Calley 10/16/18
#      --Removed the old incompletely implemented PipeRun mechanism in favor of
#      bash pipefail.
#    0.48 John Calley 7/16/18
#      --We were missing defaulting -r to 'all' for unique counts.
#      --We had the logic exactly wrong for allowing terminal exons to extend.
#      I can't believe this has always been like this... Not sure how it could
#      have been introduced though.
#    0.47 John Calley 3/26/18
#       --There were two off-by-one issues that meant that when I thought we
#       were allowing a 3bp overlap into the intron we were actually only
#       allowing 1bp. This showed up in an amplicon project where all the
#       reads extended 2bp into the intron (and also matched the next exon but
#       this was not found).
#    0.46 John Calley 8/30/16
#       --At some point it became possible for GSNAP to generate a CIGAR
#       containing a soft-clip followed directly by a splice. This gives us 0
#       length read segments which led to an infinite loop. Dealt with this. I
#       know this is present in 2016-8-10 and not present in 2014-... and
#       2013-... but I don't know exactly when it happened.
#    0.45 John Calley 6/13/16
#       --Continued removing log_dn which was causing problems under SGE.
#    0.44 John Calley 6/8/16
#      --Changes to support SGE bridge
#         Every JOB needs a DIR
#         Every JOB needs to define job_name
#      --Remove no longer necessary log files
#      --Add reminder to run sub_edit if appropriate
#    0.43 John Calley 5/30/16
#      --When we split regions to get a reasonable target size, but we have 
#      hundreds of thousands of contigs (in an unfinished genome), we end
#      up with very long lists of regions to combine, which ends up producing
#      very long lines which are too long to execute. We rather clumsily
#      just increase the number of requested parallel counting tasks to impose
#      a maximum of 100 regions.
#    0.42 John Calley 3/15/16
#      --The bug fix below introduced a bug that resulted in gene ids being
#      (sometimes) reported as 'HASH(#)' for exon counts. This affected
#      between .2 and .4% of all exon counts.
#    0.41 John Calley 10/16/15
#      --We had a bug that was under-reporting multiple gene ids for exons
#      which have multiple gene identities (The protocadherins were heavily
#      affected). Fixed this. At the same time added some sorts of hash keys
#      to attempt to get more textually identical results for ease of comparing 
#      multiple runs. Thanks to Naveed for pointing out the inconsistency
#      which led to understanding this.
#    0.40 John Calley 8/17/15
#      --Pull the gene_models config from [Genes][gene_gff] instead of the old
#      [General][gff_gene_models]. Keep the old General as a back up inclase
#      we use old config files.
#    0.39 John Calley 6/29/15
#      --Switched to using std dagman variable JOB in submit files. Needed by
#      SGE bridge.
#    0.38 Yuhao Lin 8/13/14
#      --Added PipeRun to applicable commands.
#    0.37 John Calley 7/14/14
#     --I had raw 'tabix' and 'samtools' replaced with config $sam_bin and
#     $tabix_bin.
#     --Same for bedtools
#     --Added -S option to bam2gff.pl (b2g_bin) to pass samtools path down to
#     it.
#    0.36 John Calley 2/26/14
#     --Documented the only partially implemented -I option (for probe
#     annotation).
#    0.35 John Calley 9/5/13
#     --We were having a problem with some reads with multiple locations
#     showing up apart from each other in the multi_reads/merged_results file.
#     This was due to the fact that I was relying on the default sort order in
#     the merge sort step. I needed to repeat the full set of sort parameters
#     along with -m in the merge step.
#     --Added explicit -F 0x04 to samtools view to suppress unmapped reads
#     (that are placed). Doesn't make any difference in two large datasets
#     (whew!!) but it can't hurt so I'll leave it.
#    0.34 John Calley 9/3/13
#     --Fixed a problem with complex exon naming (probably introduced 6/7)
#     when the read mapped to more than two positions. Primarily affected the
#     MHC locus matching reads.
#    0.33 John Calley 8/27/13
#     --Fixed long standing bug in find_regions that could result in smaller
#     contigs being left out of the counting.
#    0.32 John Calley 8/26/13
#      --We were cleaning up files on completion even with -K -1. Fixed this.
#    0.31 John Calley 8/23/13
#      --Removed the use Fatal close because I am confident that all closes
#      are checked and we get better error messages with a direct check.
#      --Added RETRY 2 for each job. We seem to be seeing some evidence of
#      transient disk access failures which could lead to failures for these
#      jobs so we want an automatic retry in place.
#    0.30 John Calley 8/22/13
#      --Found a bug in multiple counting.  -s was being used with
#      the argument to -M so we were setting -s to a number (like 20) and not
#      setting -M. Luckily this had no effect on anything unless we used a
#      non-default -M value which we haven't been doing.
#      Fixed the problem and also made it a fatal error to call -s with anything other than [-+0].
#       --The special case fix in version 0.28 failed to set the gene id for
#       one of the two exons involved. This resulted in empty gene ids very
#       rare cases in some counts which caused problems with downstream
#       processing.
#    0.29 John Calley 8/19/13
#      --Added use Fatal qw(close). I believe all opens have closes and all
#      closes test their error status but this should help if I've missed
#      something.
#    0.28 John Calley 6/7/13
#      --Special cased the following situation:
#           We have a read that matches both over a splice site and also,
#           continuously, without splicing (usually because there are just a
#           few bases across the splice). This was getting counted both as a
#           junction and as a match to an ambiguous exon. We now look and see
#           if there is a junction with the expected name arising from this
#           read. If there is, we do not create the complex multi-exon object.
#      --Also, wrote make_complex_exon_name to centralize complex exon naming
#      and make it more consistent. This should make it easier to do
#      post-processing on complex exons.
#    0.27 John Calley 4/15/13
#      --It turns out that 'clean_if_empty' causes problems when this script
#      is executed as part of a larger dag (via SPLICE). The problem is that
#      even though this DAG has finished correctly, dagman checks to see that
#      all of its log dirs are not on NFS if we need to re-execute ANY part of
#      the rest of the super-dag. Since we've finished this dag and done our
#      cleanup, these tests fail. I'd call this a dagman bug, but to
#      accomodate it, we add -K -1 to mean don't do any cleanup at all. This
#      will be the responsibility of the super-dag.
#     0.26 John Calley 4/8/13
#        --Wasn't using the config file bam_header unless we didn't have a bam
#        file. We want to use it if it exists.
#     0.25 John Calley 4/5/13
#        --Fixed a bug that was resulting in missed regions.
#        --Added clean_if_empty mechanism to get rid of empty stderr and
#          stdout files on completion.
#     0.24 John Calley 4/4/13
#        --merge needs to create its output path if it doesn't yet exist.
#     0.23 John Calley 4/2/13
#        --Modifying/updating to fit into the rnaseq automation pipeline more
#        smoothly.
#           * Updated usage messages to separate by task
#           * Removed old -C argument. We're handling this better with config
#             templates now.
#           * Added checking return status of close on piped commands. We were
#             missing some fatal errors.
#           * Hacked things to allow for unique_counts to take multiple
#             regions. Basically, this involved moving opening of ofh and mfh
#             out of implement_counts so we could keep them open while calling
#             implement_counts more than once with different regions.
#           * Rewrote find_regions to put short contigs together as well as
#             split up large ones. Removed requirement that -n be larger than
#             the number of contigs.
#           * Changed old -K option to -R to allow us to switch to using -K for
#             cleanup for consistency with other scripts.
#           * Removed old -D option and replaced it with a -K that behaves
#             like that in other scripts (to control cleanup).
#           * Added a -C config file to hold default parameter values.
#           * Added -l and -w so we can call this script just like all the
#             others. Hopefully will ease transition to amazon if we ever need
#             to do this.
#           * Allow -h to be either faidx or bam header and allowed setting
#             this in the config. This makes the rnaseq automation much
#             easier...
#     0.22 John Calley 3/7/13
#        --Attempted to re-enable not-subsetting the genome. When we have
#        small bam files it is counter-productive to create lots of tiny
#        tasks. Dagman behaves very poorly with these. Ultimately we need to
#        enable grouping together small contigs so that we can ask for 10
#        tasks and we might split up chr1, but we will combine a lot of the
#        small contigs into a single task. At the moment just hacking things
#        so if you specify -n >1 it must still be >= the number of contigs in
#        the genome, but if you specify -n 1, the whole genome is analyzed as
#        a single task.
#        --Noticed that window_bed was not actually using threep_wind and
#        fivep_wind because at some point I left off the leading '$'.
#        Presumably windowbed silently interpretted this as '0'? Not sure how
#        long this has been going on...
#     0.21 John Calley 3/4/13
#        --We had a couple of off-by-one bugs that were leading us to think
#        that some read segments aligned with more than one exon when they
#        were, in fact, perfectly aligned to separate unambiguous exons. Fixed
#        this.
#     0.20 John Calley 12/14/12
#        --Added warning in usage about not dealing with strand for PE reads.
#     0.19 John Calley 10/17/12
#        --I was going to extra work to create a bunch of individual exon
#        junctions when I had a single composite. Why was I doing this? It was
#        clearly producing much more complicated than necessary results and
#        was obscuring things. I've commented it out in match_junctions) but left
#        the code in place in case there is situation I am not considering.
#        --I had forgotten to treat different ends of a paired-end read set
#        differently. all alignments from multiple reads were being processed
#        together with large potential for confusion. Note that this also
#        allows us to decide to do counts more intelligently somehow so as not
#        to treat the two ends of a paired-end set as if they were
#        independent. Not sure what would be best.
#       --In the fix on 10/15 I had been using reference coordinates instead
#       of read coordinates to see if the same portion of a read was aligning
#       in more than one place. Fixed this not ideally. An ideal solution
#       would deal directly with indels (via the cigar string). I did not do
#       this.
#       --We can schedule multiple counts jobs for files which do not exist.
#       Added a check for this to avoid a warning message.
#     0.18 John Calley 10/15/12
#        --Fixed a problem with exon counting. Any time we had a read that
#        spliced between two exons we were counting it as a complex exon count
#        against these two exons. I think at one time this was deliberate but
#        it wasn't making sense to do it this way. Unfortunately changing this
#        to two separate unambiguous counts against the two exons gets quite
#        complicated.
#     0.17 John Calley 8/29/12
#        --fixed a problem that was producing lots of warning messages. Not a
#        real problem.
#        --Switched missing gene id to a warning instead of a fatal error since
#        we're getting this from NCBI gene models (I have a ? in to the NCBI
#        help desk about this). In this case set the geneid to 'unknown'.
#     0.16 John Calley 8/20/12
#        --Added -notification never to submit
#        --fixed a bug that was suppressing gene ids in merge step.
#     0.15 John Calley 8/17/12
#        --Drastic changes to separately analyze different alignments for the
#        same read. Big oversight in initial implementation.
#        --Some refactoring to reduce the size of monolithic subroutines. Much
#        more could be done.
#        --Added gene id column for junction and exon records.
#        --modified merge to get the example reads into the final report (with
#        -K).
#     0.14 John Calley 8/16/12
#        --Added -D for debugging.
#        --made it a fatal error for no gene id to be defined (rather than
#        silently leaving it blank).
#     0.13 John Calley 8/15/12
#        --Nod toward supporting Ensembl derived GFF3 files by allowing gene
#        id to come from 'Ensembl:' instead of 'GeneID:'.
#        --Fixed a serious bug where the CIGAR string could be substituted for
#        the gene id under some circomstances. This came from using a capture
#        $1 from a match that was not in an if. When it fails the previous
#        value of $1 is used. Attempted to move all such matches into ifs to
#        avoid other instances of this issue.
#     0.12 John Calley 8/9/12
#        --I keep being burned because abs_path returns nothing when the file
#        does not exist, So I can't use it on opt_o. Fixed this yet again.
#     0.11 John Calley 7/10/12
#        --Fixed a typo in reading bam header with samtools. Clearly hadn't
#        tested this...
#     0.10 John Calley 6/18/12
#        --Added notification=never to cleanup.submit
#        --Changed problematic inclusion of gene name to only occur if DEBUG
#        flag is turned on.
#     0.09 John Calley 6/16/12
#        --Added -T prep, etc to generate a DagMan project (hacked out of
#        standalong bam2simple_counts.pl and run_bwa.pl.
#        --Changed -P m/u into -T unique and -T multiple
#     0.08 John Calley 6/15/12
#        --Implementing phase 'm'.
#        --Sometimes an exon record has a gene name and sometimes it doesn't.
#        Tried to make this more consistently available by storing the id2name
#        when we parse the gene record and then we can reuse for exon records
#        that are missing it.
#        --We were missing all multiply mapped reads when we just used 'mapq'
#        as our cut-off. Change the cutoff to use the greater of mapq and XQ
#        tags.
#        --added -q option.
#        --My current example is not ideal because I did not run with --sam-multiple-primaries
#
#     0.07 John Calley 6/14/12
#        --While Phil is testing the version below working on the following
#          enhancements:
#             1) Do a better job of handling reads that align to terminal exons
#                by giving them the flexibility to 'hang over' the end. This is
#                due to the relative incompleteness of 5' and 3' UTR.
#             2) Switched back to windowBed to give us the ability to
#                recognize nearby genes as potential sources of reads.
#             3) Set up for a phased approach, Phase u handle all unique
#                alignments in a genomic region and set aside all multiply
#                aligned reads. Phase m, handle a set of multiply aligned reads
#                In between these phases the multiply aligned reads must be
#                sorted by read name.
#                After phase m all the reports need to be merged.
#             4) Began to set up for parallelism by allowing phase u to occur
#                in parallel in different genomic regions.
#     0.06 John Calley 6/10-13/12
#        --Hacked out of bam2genes.pl
#          Lots of major changes.
#          Doing exon level counts as well as gene level counts
#          Using (modified) NCBI GFF3 input
#          Using intersectBed instead of WindowBed.
#          Not requiring name sorted bam file input.
#     0.05 John Calley 4/20/12
#        -- -r was not adjusting the title line. Fixed this.
#     0.04 John Calley 2/21/12
#        --Added -M to discard low mapping quality reads.
#     0.03 John Calley 1/12/12
#        --Added -N and support for new (but very limited) NCBI GFF files.
#     0.02 John Calley 7/25/11
#        --Added use of xa2multi.pl script
#        --And took it right back out again. Problems:
#            1) We get bad CIGAR strings sometimes (they're in the original XA
#               tag and so samtools chokes.
#            2) The secondary alignments do not check for pair matching, which
#            makes many of them irrelevant. To use these correctly we'll have
#            to add back in the checking that the paired-end has similar
#            alternative alignment.
#===============================================================================
#TODO
#   Sandbox things appropriately.
#   Add strand aware counting for PE reads
#   Refactor to clean up this really ugly monolithic code...

use strict;
use warnings FATAL => 'all';

use Getopt::Std;
use List::Util qw(min max sum);
use File::Temp qw(tempfile);
use Config::Std;
use File::Copy qw(copy);
use File::Path qw(make_path remove_tree);
use Cwd qw(abs_path cwd);
use Carp qw(cluck);

my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my $DEBUG   = 0;

#we allow a little slop for the end of a read to extend past an exon boundary
#Picked 3 out of the air. Not sure how generous we should be?
#Note that this is not used for terminal exons. We allow any amount of overrun
#off the end of a gene.
my $indefinite_exon_slop = 3;

#When we are doing a section of the genome (w/-r) we need to be carefull not
#to count a read that spans into the next section more than once. We do this
#as follows:
#    We use samtools view to select the requested portion of the genome. This
#    will include all reads that overlap at all with this region. If they
#    start in the region (but may extend past it) we keep them. If they start
#    before the region we assume that they have been processed by a separate
#    task. We ensure that we can know about the gene structure for the piece
#    of a read that extends to the right by grabbing a larger portion of the
#    GFF file. How large is set below. 1MB should be safe as it is longer than
#    any known splice (I hope).
my $largest_splice = 1_000_000;

#We may just want to process all reads in a region and not be processing the
#entire genome in parallel. In this case, do this symetrically on both sides
#of the requested region (not just to the right). This mode is set by -k.

#For the moment, at least, we are going to ignore the fact that some reads are
#paired and just look at individual reads that recognize a gene.
#
#Note that as of this moment, we have not removed duplicates from the input
#BAM file. We probably do want to do this (at least for paired-end reads).
#

####New Plan (6/10/12)
#   Take in standard BAM file (sorted by location)
#    Use samtools to convert it into GFF format so we can keep the parts of
#    the BAM file that we need (bedtools doesn't let you get to feature tags).
#     Run the whole thing through intersectBed (not windowBed).
#     If we are asking for 5' or 3' extensions we add fake 'exons' around each
#     gene record. Note that this requires waiting to add the 'far-side' exon
#     so as to maintain coordinate sorting in the GFF file.
#     Process all reads that align uniquely.
#     If we're subsetting by read, delete any reads we are not
#     interested in. Sort intersectBed results by read name for any surviving
#     reads that are multiply aligned and then do all the counting for these
#     reads

our (
    $opt_T, $opt_c, $opt_N, $opt_n, $opt_h, $opt_o, $opt_C,
    $opt_g, $opt_m, $opt_M, $opt_d, $opt_s, $opt_R, $opt_O,
    $opt_P, $opt_r, $opt_k, $opt_q, $opt_K, $opt_l, $opt_w,
    $opt_I, $opt_S, $opt_D,
);
my $def_max_aln  = 10;
my $def_min_mapq = 20;
my $def_5p_dist  = 500;
my $def_3p_dist  = 5000;
my $max_rgns = 100;

my $def_file_delay = 10; #Max number of minutes to wait for expected files to appear.

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep -o fn -c cfg -N nm -n # -g gff [-S] [-P #] [-w dn] [-l dn] [-q] [-m #] [-M #] [-s+/-/0]
       [-d #,#] [-h fn] [-R] [-K #] bam_fn
-N nm         --Path to location where dagman/condor files will be placed. End
                path is the name that will be used to identify the job.
                Temporary files used during the run will also be placed in
                this directory.
-n #          --Targetted number of jobs to run in parallel. This is not
                guaranteed to be exact.
                If this has a 'MB' suffix it means select the number of tasks
                that will lead (on average) to splitting the BAM file into
                hunks of this many megabytes. That is:
                   -n 60MB would be equivalant to -n 50 for a 3GB bam file but
                           to -n 5 for a 300MB bam file
-o fn         --Path to final file of counts for the entire project.
-c cfg        --Config file with compute configuration values.
[-C cfg]      --Config file with default parameter values.
[-S]          --Single cell mode. Read names must contain a cell id in
                parentheses. Count file will have a sixth column of CellID.
-g gen_fn     --GFF3 gene model file.  See below for details.
                Required unless set in -C config file.
[-P #]        --Priority for the job. Bigger is better.
[-m #]        --max alignments. See below for details.
                May be set in -C config file.
[-M #]        --Min mapping quality. See below for details.
                May be set in -C config file.
[-s +/-/0]    --Read to feature strand relationship. See below for details.
#######NOTE: Currently only for SE reads. Need to expand for PE reads!
[-d #,#]      --Distance window around genes. See below for details.
                May be set in -C config file.
[-h fn]       --By default the bam file headers will be read to figure out the
                sizes of each genomic contig. If desired, headers here can be
                used instead. This is desirable when the BAM headers have
                entries for contigs which have no actual alignments in the bam
                file.
                May be set in -C config file.
[-R]          --Report a single read that has contributed to every reported
                count.
[-I fn]       --Report the identification of EVERY read. Only to be used for
                very small input data sets!!
                NOTE: The merge step of this is NOT yet implemented.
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


prep will build a directory structure and set of files setting up a condor
dagman job to complete the entire job using the partial steps below.
Usually there is no need to know anything about the tasks below. Prep will set
this all up automatically.

Report counts of reads than overlap uniquely or ambiguously with:
    Known exons (with a little flexibility around terminal exons),
    Known exon junctions,
    Known exons of known genes
    Novel exons of known genes (called Novel_Exon_Genes)

WARNING: This will identify potential novel exons within known gene bounds but
it will ignore all reads that are outside known gene bounds. That is, it
cannot identify completely novel genes. It is meant to quantify the
expression level of known genes, exons, and splice junctions.

Cautions:
  Has currently only been tested with the GSNAP aligner. Known dependencies are:
     If XS tag is present (indicating splice orientation) it will be used.
     This is produced by many RNASeq aligners but perhaps not all. Absence
     just means that we can't use this information for disambiguation.

     GSNAP should be run with the --sam-multiple-primaries tag. We skip all
     secondary alignments. This must be revisited for another aligner that
     does not allow multiple primary alignments.
     We rely on the fact that GSNAP uses the XQ tag to give a mapping quality
     that is not affected by multiple alignments.

  Currently no provision for any data existing on S3. Local filesystem access
  assumed.

  Bam_fn may not exist. If it does not exist -h or corresponding config file
  entry ([General]bam_header must be specified. Also, -n MB mechanism cannot
  be used if the bam file does not yet exist.
END_USAGE

my $count_unique_usage = <<"END_USAGE";
$0 -T count_unique  -o fn [-S] [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
-o fn         --Output file. Required.
[-O fn]       --Output file for multiply aligned read information. This is a
                result of phase u and is the input into phase m. If not
                specified multiply aligned reads will be ignored.
                A separate file with the same name as the above file, but with
                '.num' appended will contain the number of records in the main
                file.
[-S]          --Output file will contain a CellID column giving the cell id 
                (which must be encoded in read names).
-g gen_fn     --GFF3 gene model file. Currently assumed to be an NCBI GFF3 file
                (with seq_ids renamed to chr).
                Requires that exons be marked "loc=5p/3p/int/5p3p" in order to
                use more liberal matching of reads that extend beyond terminal
                exons.
                Required for phases u and m.
[-r rng]      --Only used during phase u. This specifies a genomic region that
                will be processed. To guarantee that a read is only analyzed
                once we only process reads that start within this region.
                The default is to process the entire genome.
                Multiple regions may be given with either a ',' or ';'
                delimiters.
[-k]            If we want to count reads only in a single region and are
                willing to miss multiply aligned reads that may be in other
                genomic regions use -k. This will keep reads that extend out
                of the region on both sides. All multiply aligned reads will
                be suppressed (because we have to look at the entire genome to
                get them).
[-m #]        --Reads with more alignments than this will
                be discarded. Default value is $def_max_aln.
                Based on NH tag.
[-M #]        --Alignments with mapping quality less than this
                will be discarded. Default is $def_min_mapq.
                If possible we do NOT just use the standard mapping quality
                for this as it goes low very fast for multiply aligned reads,
                even with very good alignments. We use the XQ tag if it exists
                and fall back on standard map quality if there is no XQ.
[-s +/-/0]      --Require the indicated relationship between the aligned read
                and the reported feature.
                 +  --they are on the same strand
                 -  --they are on opposite strands
                 0  --ignore strand (this is the default)
[-d #,#]      --Set the distance window around genes. First number is
                5p distance, second is 3p distance. Default is
                  -d $def_5p_dist,$def_3p_dist
                This allows reads that are near a gene to contribute to its
                counts. This is reasonable because so many gene models are 5'
                and 3' incomplete.
                These will show up as Novel_Exon_gene counts (along with
                intronic reads and reads that splice differently from known
                exons).
                Note that this can result in a net decrease in unique counts
                because a read that was within the gene bounds of one gene may
                now be within the extended range of another gene. This will
                only happen, however, if it does not match any known exons. If
                a read matches a known gene exon it will always be counted for
                that gene even if it is within the extended range of another
                gene.
[-R]          --Retain a single example read that contributes to each count and
                report this read name.
[-I fn]       --Report the identification of EVERY read. Only to be used for
                very small input data sets!!
[-q]          --quiet. Suppress informational data to stderr. Only true
                warnings will be printed.

bam_fn        --input RNAseq genomic alignment file

unique reads a BAM file (or region thereof) and processes only uniquely
aligned reads. Since we only deal with uniquely defined reads we can use a BAM
file that is conventionally sorted (by position). This enables parallel
processing of different genomic coordinates. Note that unique alignment at
this stage is determined by the NH tag. Once examined together many of these
'multiply aligned' reads may turn out to have only a single interesting
alignment. This can be due to only one aligning to a gene related feature, or
to other alignments being significantly worse. These nominally multiply
aligned reads will be sorted by read name.

All of these sorted read files will be merged by '-T setup_multiple' so that
all information for the same read is placed together. This file will then be
re-split up as input for parallel count_multiple tasks.
END_USAGE

my $setup_multiple_usage = <<"END_USAGE";
-T setup_multiple -o dn [-D #]-n # dn
-o dn        --Directory which will contain the prepped input files for the
               count_multiple step. Each file will be called mreads.# where #
               is between 1 and the number of tasks.
-n #         --Number of parallel tasks.
               This is the number of input files and the number of output files.
[-D #]       --max number of minutes to wait for all the input files to appear.
               Default is $def_file_delay.
dn           --Input directory containing files named multi_reads.# and
               cnt_multi_reads.#
               We expect exactly multi_reads.1..#, where # is the -n argument.
               If we have more than this, we die, if we have fewer, we wait for
               up to -d minutes (default $def_file_delay) for these to appear 
               and die if they have not appeared in this time.
               Where the mreads file is a set of reads aligned to the
               indicated region that have other alignments somewhere in the
               region and the cnt file contains the total number of
               records in the main file. # is 1..num_tasks

setup_multiple will merge the already sorted read files into a single file and
then split them up into the indicated number of sub-files guaranteeing that
all information for a single read is in one file.
The first column (containing the read name) will be removed so that the file
format is exactly that produced by bam2gff.pl. The additional column is added
by count_unique to ease sorting by read name.
END_USAGE

my $count_multiple_usage = <<"END_USAGE";
-T count_multiple  -o fn [-S] [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff in_b2gff
-o fn         --Output file. Required.
[-S]          --Output file will contain a CellID column giving the cell id 
                (which must be encoded in read names).
-g gen_fn     --GFF3 gene model file. Currently assumed to be an NCBI GFF3 file
                (with seq_ids renamed to chr).
                Requires that exons be marked "loc=5p/3p/int/5p3p" in order to
                use more liberal matching of reads that extend beyond terminal
                exons.
                Required for phases u and m.
[-m #]        --Reads with more alignments than this will
                be discarded. Default value is $def_max_aln.
                Based on NH tag.
[-M #]        --Alignments with mapping quality less than this
                will be discarded. Default is $def_min_mapq.
                If possible we do NOT just use the standard mapping quality
                for this as it goes low very fast for multiply aligned reads,
                even with very good alignments. We use the XQ tag if it exists
                and fall back on standard map quality of there is no XQ.
[-s +/-/0]      --Require the indicated relationship between the aligned read
                and the reported feature.
                 +  --they are on the same strand
                 -  --they are on opposite strands
                 0  --ignore strand (this is the default)
[-d #,#]      --Set the distance window around genes. First number is
                5p distance, second is 3p distance. Default is
                  -d $def_5p_dist,$def_3p_dist
                This allows reads that are near a gene to contribute to its
                counts. This is reasonable because so many gene models are 5'
                and 3' incomplete.
                These will show up as Novel_Exon_gene counts (along with
                intronic reads and reads that splice differently from known
                exons).
                Note that this can result in a net decrease in unique counts
                because a read that was within the gene bounds of one gene may
                now be within the extended range of another gene. This will
                only happen, however, if it does not match any known exons. If
                a read matches a known gene exon it will always be counted for
                that gene even if it is within the extended range of another
                gene.
[-R]          --Retain a single example read that contributes to each count and
                report this read name.
[-I fn]       --Report the identification of EVERY read. Only to be used for
                very small input data sets!!
[-q]          --quiet. Suppress informational data to stderr. Only true
                warnings will be printed.

read_gff      --Set of multiply aligned reads as written by bam2gff.pl

count_multiple assesses counts from reads with multiple alignments. The input
must have all alignments for the same read sorted together. The input format
is a GFF file (like that) generated by bam2gff.pl.
END_USAGE

my $merge_results_usage = <<"END_USAGE";
-T merge_results -o fn dn [dn]
-o fn        --Final results file

dn [dn]      --One or two directories containing files with simple counts
               Read all the files, combine the counts for the same entities
               and print them to the final file.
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
    count_unique     --Count uniquely aligned reads for genomic regions. Also
                       sort multiply aligned reads from a region by read name.
    setup_multiple   --Merge read name sorted files so that multiply
                       alignments for a read can be analyzed together.
    count_multiple   --Count multiply aligned reads.
    merge_results    --Produce a single combined counts file for a sample.
    cleanup          --Delete non-final data.

For detail on an individual subtask:
 $0 -T <task>
END_USAGE

if (!getopts('C:c:T:N:n:o:O:P:g:m:d:M:s:Rr:kqh:K:w:l:I:SD:') and $#ARGV >= 0) {
    die $usage;
}

if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}

my $cur_priority = $opt_P || 0;

#If there is a -C config file, we can get values from there. These are always
#over-ridden by command line values.
my %b2c_config;
if ($opt_C) {
    read_config($opt_C, %b2c_config);
}
$opt_m ||= $b2c_config{General}{max_alignments} || $def_max_aln;
if (!$opt_d) {
    my ($d5p, $d3p);
    $d5p = $b2c_config{General}{distance_window_5p} // $def_5p_dist;
    $d3p = $b2c_config{General}{distance_window_3p} // $def_3p_dist;
    $opt_d = "$d5p,$d3p";
}
my ($fivep_wind, $threep_wind) = split(/,\s*/, $opt_d);
$opt_M //= $b2c_config{General}{min_mapq} // $def_min_mapq;
$opt_g ||= $b2c_config{Genes}{gene_gff}||$b2c_config{General}{gff_gene_models};
$opt_s //= '0';
if ($opt_s) {
    if ($opt_s ne '0' and $opt_s ne '+' and $opt_s ne '-') {
        die "$usage\n -s must be - + or 0, cannot be $opt_s. Stopped";
    }
}

if ($opt_T eq 'prep') {

    #-o fn -c cfg [-C fn] -N nm -n # [-P #] -g gff [-m #] [-M #] [-s+/-/0]
    if (!$opt_o or !$opt_N or !$opt_n or !$opt_g or $#ARGV != 0) {
        die "$prep_usage\n prep is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'count_unique') {

 #-o fn [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
    if (!$opt_o or !$opt_g or $#ARGV != 0) {
        die "$count_unique_usage\n count_unique is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'count_multiple') {

  #o fn [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
    if (!$opt_o or !$opt_g or $#ARGV != 0) {
        die "$count_multiple_usage\n count_multiple is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'setup_multiple') {

    # -o dn -n # dn
    if (!$opt_o or !$opt_n or $#ARGV != 0) {
        die "$setup_multiple_usage\n setup_multiple is missing required arguments.\n";
    }
}
elsif ($opt_T eq 'merge_results') {

    #-o fn dn [dn]
    if (!$opt_o or $#ARGV < 0) {
        die "$merge_results_usage\n merge_result is missing required arguments.\n";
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


read_config($opt_c, my %config);

my $local_dn  = $config{Global}{local_dn};
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR};
my $s3cmd_bin   = $config{Global}{s3cmd_bin}||'';
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg}||'';
$opt_l ||= $config{Global}{log_dn};
my $sam_bin     = $config{Global}{sam_bin};
my $tabix_bin     = $config{Global}{tabix_bin};
my $bedtools_bin     = $config{Global}{bedtools_bin};
my $b2g_bin     = $config{count}{b2g_bin};
if (!$b2g_bin) {
    die "[count]b2g_bin must be defined in $opt_c\n";
}
if ($b2g_bin !~ m{^/}) {
    $b2g_bin = "$bin_root/$b2g_bin";
}

if ($opt_T eq 'prep') {

    #-o fn -c cfg -N nm -n # [-P #] -g gff [-m #] [-M #] [-s+/-/0] bam_fn

    $opt_c = abs_path($opt_c);
    $opt_g = abs_path($opt_g);

    #can't use abs_path on a non-existent file
    if ($opt_o !~ m/^\//) {
        $opt_o = cwd() . "/$opt_o";
    }
    my $bam_fn = shift;
    #Note bam file may not actually exist, so can't use abs_path.
    if ($bam_fn !~ m/S3:/i and $bam_fn !~ m{^/}) {
        $bam_fn = cwd() . "/$bam_fn";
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

    #Figure out what regions we need to get to the requested number of tasks
    my @rgns;
    if ($opt_n =~ m/([0-9.]+)MB/i) {
        my $mb_target = $1;
        if (!-s $bam_fn) {
            die "For -n MB mechanism, bam file $bam_fn must exist at prep "
              . "time. Stopped ";
        }
        $opt_n = int(((-s $bam_fn) / 1_000_000) / $mb_target)||1;
    }
    if ($opt_n == 1) {
        @rgns = ('all');
    } else {
        if (!$opt_h) {
            $opt_h =$b2c_config{General}{bam_header};
        }
        @rgns = find_regions($bam_fn, $opt_h, $opt_n);
        #warn "RGNS=@rgns\n";
    }
    my $num_tasks = scalar @rgns;


    #Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!).  Stopped";

    #Set up count_unique task
    my $cu_dn     = "$data_work_dn/unique_counts";
    $to_clean{clean}{$cu_dn} = 1;
    my $mr_dn     = "$data_work_dn/multi_reads";
    $to_clean{clean}{$mr_dn} = 1;
    my $log_cu_dn = "$work_dn/unique_counts.dir";
    $to_clean{clean_if_empty}{$log_cu_dn} = 1;
    make_path($cu_dn, $mr_dn, $log_cu_dn);
    my $cu_sub_fn = "$work_dn/unique_count.submit";
    my $task      = 1;

 #-o fn [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
    my @cu_opts;
    push @cu_opts, '-k'        if ($opt_k);
    push @cu_opts, '-R'        if ($opt_R);
    push @cu_opts, "-d $opt_d" if ($opt_d);
    push @cu_opts, "-m $opt_m" if ($opt_m);
    push @cu_opts, "-M $opt_M" if ($opt_M);
    push @cu_opts, "-s $opt_s" if ($opt_s);

    my @cu_jobs;
    foreach my $rgn (@rgns) {
        my $job = "unique_count_${task}";
        push @cu_jobs, $job;
        my $ofn = "$cu_dn/unique_counts.${task}";
        my $dfn = '';
        if ($opt_I) {
            $dfn = "$cu_dn/read_details.${task}";
        }
        my $mfn = "$mr_dn/multi_reads.${task}";
        print {$dfh} "JOB $job $cu_sub_fn DIR $log_cu_dn\n"
          . "VARS $job job_name=\"$job\" rgn=\"$rgn\" ofn=\"$ofn\" mfn=\"$mfn\" dfn=\"$dfn\"\n";
        print {$dfh} "RETRY $job 2\n";
        $task++;
    }

    #Create count_unique submit file
    my $cu_opt_arg = '';
    if ($opt_I) {
        $cu_opt_arg = "-I \$(dfn)";
    }
    if ($opt_S) {
        $cu_opt_arg .= " -S ";
    }
    open my $cu_fh, '>', $cu_sub_fn
      or die "Unable to open $cu_sub_fn for writing ($!). Stopped";
    print {$cu_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
#error and output must be accessible to execute host (NFS OK)
error     =  $log_cu_dn/error.\$(job_name)
output    =  $log_cu_dn/out.\$(job_name)
executable = $abs_bin
$config{condor}{count_unique}
priority = $cur_priority

arguments = -T count_unique -q -o \$(ofn) -O \$(mfn) -c $opt_c -r \$(rgn) @cu_opts $cu_opt_arg -g $opt_g $bam_fn
queue
END_SUBMIT
    close $cu_fh;
    chmod 0755, $cu_sub_fn;

    #Set up setup_multiple task
    my $sm_dn     = "$data_work_dn/setup_multiple";
    $to_clean{clean}{$sm_dn} = 1;
    my $log_sm_dn = "$work_dn/setup_multiple.dir";
    $to_clean{clean_if_empty}{$log_sm_dn} = 1;
    make_path($sm_dn, $log_sm_dn);
    my $sm_sub_fn = "$work_dn/setup_multiple.submit";

    # -o dn -n # dn

    my $sm_job = "setup_multiple";
    print {$dfh} "JOB $sm_job $sm_sub_fn DIR $log_sm_dn\n";
    print {$dfh} "VARS $sm_job job_name=\"$sm_job\"\n";
    print {$dfh} "RETRY $sm_job 2\n";
    foreach my $cu_job (@cu_jobs) {
        print {$dfh} "Parent $cu_job Child $sm_job\n";
    }

    #Create setup_multiple submit file
    open my $sm_fh, '>', $sm_sub_fn
      or die "Unable to open $sm_sub_fn for writing ($!). Stopped";
    print {$sm_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
#error and output must be accessible to execute host (NFS OK)
error     =  $log_sm_dn/error
output    =  $log_sm_dn/out
executable = $abs_bin
$config{condor}{setup_multiple}
priority = $cur_priority

arguments = -T setup_multiple -c $opt_c -o $sm_dn -D $def_file_delay -n $num_tasks $mr_dn
queue
END_SUBMIT
    close $sm_fh;
    chmod 0755, $sm_sub_fn;

    #Set up count_multiple task
    my $cm_dn     = "$data_work_dn/multiple_counts";
    $to_clean{clean}{$cm_dn} = 1;
    my $log_cm_dn = "$work_dn/multiple_counts.dir";
    $to_clean{clean_if_empty}{$log_cm_dn} = 1;
    make_path($cm_dn, $log_cm_dn);
    my $cm_sub_fn = "$work_dn/multiple_count.submit";
    $task = 1;

 #-o fn [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
    my @cm_opts;
    push @cm_opts, '-k'        if ($opt_k);
    push @cm_opts, '-R'        if ($opt_R);
    push @cm_opts, "-I $opt_I" if ($opt_I);
    push @cm_opts, "-d $opt_d" if ($opt_d);
    push @cm_opts, "-m $opt_m" if ($opt_m);
    push @cm_opts, "-M $opt_M" if ($opt_M);
    push @cm_opts, "-s $opt_s" if ($opt_s);

    my @cm_jobs;
    foreach my $rgn (@rgns) {
        my $job = "multiple_count_${task}";
        push @cm_jobs, $job;
        my $ofn = "$cm_dn/multiple_counts.${task}";
        my $ifn = "$sm_dn/mreads.${task}";
        my $dfn = '';
        if ($opt_I) {
            $dfn = "$cm_dn/read_details.${task}";
        }
        print {$dfh} "JOB $job $cm_sub_fn DIR $log_cm_dn\n"
          . "VARS $job job_name=\"$job\" ofn=\"$ofn\" ifn=\"$ifn\" dfn=\"$dfn\"\n";
        print {$dfh} "RETRY $job 2\n";
        print {$dfh} "Parent $sm_job Child $job\n";
        $task++;
    }

    #Create count_multiple submit file
    my $cm_opt_arg = '';
    if ($opt_I) {
        $cm_opt_arg = "-I \$(dfn)";
    }
    if ($opt_S) {
        $cm_opt_arg .= " -S";
    }
    open my $cm_fh, '>', $cm_sub_fn
      or die "Unable to open $cm_sub_fn for writing ($!). Stopped";
    print {$cm_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
#error and output must be accessible to execute host (NFS OK)
error     =  $log_cm_dn/error.\$(job_name)
output    =  $log_cm_dn/out.\$(job_name)
executable = $abs_bin
$config{condor}{count_multiple}
priority = $cur_priority

arguments = -T count_multiple -q -o \$(ofn)  -c $opt_c @cm_opts $cm_opt_arg -g $opt_g \$(ifn)
queue
END_SUBMIT
    close $cm_fh;
    chmod 0755, $cm_sub_fn;

    #Set up merge_results task
    my $log_mr_dn = "$work_dn/merge_results.dir";
    $to_clean{clean_if_empty}{$log_mr_dn} = 1;
    make_path($log_mr_dn);
    my $mr_sub_fn = "$work_dn/merge_results.submit";

    #-o fn dn [dn]

    my $mr_job = "merge_results";
    print {$dfh} "JOB $mr_job $mr_sub_fn DIR $log_mr_dn\n";
    print {$dfh} "VARS $mr_job job_name=\"$mr_job\"\n";
    foreach my $cm_job (@cm_jobs) {
        print {$dfh} "Parent $cm_job Child $mr_job\n";
    }

    #Create merge_results submit file
    my $opts = '';
    if ($opt_R) {
        $opts = '-R';
    }
    if ($opt_I) {
        $opts .= " -I $opt_I";
    }
    open my $mr_fh, '>', $mr_sub_fn
      or die "Unable to open $mr_sub_fn for writing ($!). Stopped";
    print {$mr_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true
#error and output must be accessible to execute host (NFS OK)
error     =  $log_mr_dn/error
output    =  $log_mr_dn/out
executable = $abs_bin
$config{condor}{merge_results}
priority = $cur_priority

arguments = -T merge_results -c $opt_c $opts -o $opt_o $cu_dn $cm_dn
queue
END_SUBMIT
    close $mr_fh;
    chmod 0755, $mr_sub_fn;

    my @final_jobs = ($mr_job);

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
            . "$bin_root/../util/condor/sub_edit.py -c $ENV{'AWS_COSTCENTER'} -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n";
        print "condor_submit_dag -notification never $dag_fn\n";
    }
}

elsif ($opt_T eq 'count_unique') {

 #-o fn [-S] [-d #,#] [-m #] [-M #] [-I fn] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff bam_fn
    my $bam_fn = shift;
    $opt_r ||= 'all';
    my ($ofh, $tmp_ofn) = tempfile(DIR => $local_dn, UNLINK => 0);
    my @heads = ('Type','ID','UnambiguousCounts','AmbiguousCounts', 'GeneID(s)');
    if ($opt_S) {
        push @heads, 'CellID';
    }
    if ($opt_R) {
        push @heads, 'UnambigExRd', 'AmbigExRd';
    }
    print {$ofh} join("\t", @heads), "\n";
    my ($ifh, $tmp_ifn);
    if ($opt_I) {
        ($ifh, $tmp_ifn) = tempfile(DIR => $local_dn, UNLINK => 0);
    }
    my ($mfh, $tmp_mfn);
    if ($opt_O) {
        my ($tfh, $tfn) = tempfile(DIR => $local_dn, UNLINK => 0);
        close $tfh;
        my $cmd = "uniq|sort -k1,1d -k2,2d -k5,5n -T $local_dn -s";
        $cmd = "/bin/bash -c \"set pipefail; $cmd > $tfn\"";
        $tmp_mfn = $tfn;
        open $mfh, "|$cmd"
          or die "Unable to open sorted multifile at $tmp_mfn ($!). Stopped";
    }
    #implement_counts expects to read its region directly out of $opt_r.
    #Should make this a parameter, but for the moment, deal with multiple
    #regions by faking opt_r
    my $orig_opt_r = $opt_r;
    foreach my $sub_rgn (split(/[;,]/, $orig_opt_r)) {
        $opt_r = $sub_rgn;
        implement_counts($bam_fn, 'u', $ofh, $mfh, $ifh, $opt_S);
    }
    close $ofh
       or die "Unable to close output file $tmp_ofn ($!). Stopped";
    copy($tmp_ofn, $opt_o)
       or die "Unable to copy results $tmp_ofn to $opt_o ($!)\nStopped";
    unlink $tmp_ofn;
    if ($mfh) {
        close $mfh
           or die "Problem writing $tmp_mfn multi-aligned reads ($!). Stopped";
        #Add a file with the multi_read file that has the number of records
        my $cnt_fn = $opt_O;
        $cnt_fn =~ s/(\/?)([^\/]+)$/$1cnt_$2/;
        my $cmd = "wc -l $tmp_mfn> $cnt_fn";
        (system($cmd) == 0)
          or die "unable to execute $cmd ($!). Stopped";
        copy($tmp_mfn, $opt_O)
           or die "Unable to copy results $tmp_mfn to $opt_O ($!)\nStopped";
       unlink $tmp_mfn;
    }
    if ($ifh) {
        close $ifh
           or die "Problem writing read details to $tmp_ifn ($!). Stopped";
        copy($tmp_ifn, $opt_I)
           or die "Unable to copy results $tmp_ifn to $opt_I ($!)\nStopped";
       unlink $tmp_ifn;
    }

}
elsif ($opt_T eq 'setup_multiple') {

    # -o dn -n # [-D #]  dn

    my $in_dn = shift;

    my $file_delay = $opt_D//$def_file_delay;
    $file_delay = 2;

    #See if we have the expected number of cnt files and multi-reads files. If
    #too many, die. If too few, wait for up to $file_delay for them to appear.
    my $elapsed_min = 0;
    my @all_cnt_files = glob("$in_dn/cnt_multi_reads.*");
    my @all_multi_files = glob("$in_dn/multi_reads.*");
    while ($elapsed_min < $file_delay) {
        if (scalar @all_cnt_files < $opt_n or scalar @all_multi_files < $opt_n) {
            warn "Waiting for 60 seconds for input\n";
            sleep(60);
            $elapsed_min++;
        } else {
            last;
        }
        @all_cnt_files = glob("$in_dn/cnt_multi_reads.*");
        @all_multi_files = glob("$in_dn/multi_reads.*");
    }
    if (scalar @all_cnt_files > $opt_n or scalar @all_multi_files > $opt_n) {
        die "More than the expected $opt_n input files in $in_dn\nStopped";
    } elsif (scalar @all_cnt_files < $opt_n or scalar @all_multi_files < $opt_n) {
        die "Expected $opt_n input files have not appeared in $in_dn despite having waited $file_delay minutes\nStopped";
    }

    #Read all the cnt files to figure out how many total records we have.
    #Then split so as to generate $opt_n tasks
    ##Need to remove spaces to eliminate warning
    my $all_cnts =`cat $in_dn/cnt_*`;
    $all_cnts =~ s/\s+\S*$//mg;
    my @counts        = split(/\R/, $all_cnts);
    #warn "counts=", join(', ', @counts), "\n";
    my $total_records = sum(@counts);
    if (!$total_records) {
        die "No muliply aligned_records to split. Should be near impossible...\nStopped";
    }


    my $recs_per_file = int($total_records / $opt_n) + 1;
    #warn "total=$total_records\nrecs_per_file=$recs_per_file\n";

    my $merge_cmd =
      "sort -T $local_dn -k1,1d -k2,2d -k5,5n -s -m $in_dn/multi_reads* " . "> $in_dn/merged_reads";
    (system($merge_cmd) == 0)
       or die "unable to execute $merge_cmd ($!). Stopped";

    split_read_file("$in_dn/merged_reads", $recs_per_file, "$opt_o/mreads");
}
elsif ($opt_T eq 'count_multiple') {

#o fn [-S] [-d #,#] [-m #] [-M #] [-s +/-/0] [-R] [-r rng] [-k] -g gen_gff b2gff_fn
    my $fn = shift;
    if (-s $fn) {
        my ($ofh, $tmp_ofn) = tempfile(DIR => $local_dn, UNLINK => 0);
        my @heads = ('Type','ID','UnambiguousCounts','AmbiguousCounts', 'GeneID(s)');
        if ($opt_S) {
            push @heads, 'CellID';
        }
        if ($opt_R) {
            push @heads, 'UnambigExRd', 'AmbigExRd';
        }
        print {$ofh} join("\t", @heads), "\n";
        my ($ifh, $tmp_ifn);
        if ($opt_I) {
            ($ifh, $tmp_ifn) = tempfile(DIR => $local_dn, UNLINK => 0);
        }
        implement_counts($fn, 'm', $ofh, undef, $ifh, $opt_S);
        close $ofh
           or die "Unable to close output file $opt_o ($!). Stopped";
        copy ($tmp_ofn, $opt_o)
           or die "Unable to copy $tmp_ofn to $opt_o ($!)\nStopped";
        unlink $tmp_ofn;
        if ($opt_I) {
            copy ($tmp_ifn, $opt_I)
               or die "Unable to copy $tmp_ifn to $opt_I ($!)\nStopped";
            unlink $tmp_ifn;
        }
    }
}
elsif ($opt_T eq 'merge_results') {

    #-o fn dn [dn]
    merge_results($opt_o, @ARGV);
}
elsif ($opt_T eq 'cleanup') {
    remove_tree(@ARGV);
}


#One massive incredibly complex sub. Need to refactor desperately...
sub implement_counts {
    my ($in_fn, $in_type, $ofh, $mfh, $ifh, $single_cell) = @_;

    my %exon_counts;
    my %junction_counts;
    my %gene_counts;
    my %novel_gene_counts;

    if ($opt_k) {
        if (!$opt_r) {
            die "$usage\n-k only makes sense in the context of -r\n";
        }
        if ($opt_O) {
            die "$usage\nMultiply aligned reads must be suppressed with -k, so -O "
              . "is not allowed.\n";
        }
    }

  #If we are going after a region (-r) we need to subset the GFF file to just
  #the requested region (with enough space to account for potential reads that
  #overlap with a neighboring region).
    my $delete_tmp_gff = '';
    my ($range_chr, $range_left, $range_right);
    my $local_gff_fn = $opt_g;
    if ($opt_r and $opt_r ne 'all') {
        $opt_r =~ m/^([^:]+):(\d+)-(\d+)$/;
        ($range_chr, $range_left, $range_right) = ($1, $2, $3);
        if (!$range_chr) {

            #plain chromosomal region?
            $range_chr = $opt_r;
        }
        if (!$range_chr
            or ($range_left and $range_right and $range_left > $range_right))
        {
            die "$usage\n -r region does not have correct syntax: chr:start-stop\n";
        }
        my ($tfh, $tfn) = tempfile(DIR => $local_dn, UNLINK => 0);
        close $tfh;
        my $mod_range = $opt_r;
        if (defined $range_right and defined $range_left) {
            my $right = $range_right + $largest_splice;
            my $left  = $range_left;
            if ($opt_k) {
                $left = max(1, $left - $largest_splice);
            }
            else {

            #Need to look a little bit to the left for 'extensions'. We assume
            #that these are small compared with $largest_splice
                $left = max(1, $left - max($fivep_wind, $threep_wind));
            }
            $mod_range = "${range_chr}:$left-$right";
        }
        my $tab_cmd = "$tabix_bin $opt_g ${mod_range} >$tfn";
        (system($tab_cmd) == 0)
          or die
          "Unable to create limited gff file with $tab_cmd ($!). Stopped";
        $local_gff_fn = $tfn;
        $delete_tmp_gff = $tfn;
        if (!-s $tfn) {
            warn "No genes in range $mod_range. Exiting.\n" if (!$opt_q);
            unlink $tfn;
            return;
        }
    }

    my %read_counts;
    my $fh;

#NOTE: Do not put '-sorted' in the intersectBed command. It does not work. Not
#sure why.
#Switched back to windowBed to enable us to recruit nearby reads to a gene if
#desired.
#my $bed_cmd = "$b2g_bin -s NH,XQ,XS,X2 $bam_fn|intersectBed -a stdin -wo -b $opt_g ";
    my $bed_cmd = "$bedtools_bin window -sw -l $fivep_wind -r $threep_wind -a stdin -b $local_gff_fn ";
    if ($in_type eq 'm') {

        $bed_cmd = "cat $in_fn|$bed_cmd";
    }
    elsif ($opt_r and $opt_r ne 'all') {
        $bed_cmd =
          "samtools view -hu -F 0x04 $in_fn $opt_r |$b2g_bin -s NH,XQ,XS -S samtools -|$bed_cmd";
    }
    else {
        $bed_cmd = "$b2g_bin -s NH,XQ,XS,X2 -S samtools $in_fn| $bed_cmd";
    }

 #read the intersectBed results that show overlaps between gene features and
 #reads.
 #   Discard (but count) reads that have mapping quality < -M
 #   Discard non gene or exon features
 #   Discard (but count) reads that exceed the maximum number of mappings (-m)
 #   Process all reads with single alignments
 #   Shunt reads with multiple alignments into another file (sorted by read
 #         name) that we will process later.
###We assume that intersectBed will give all overlaps for a single read
    #alignment before moving on to another read. This appears to be true.

    my $cur_rd;
    my %cur_info;

    my %gene2nm;

    my $cmd = "/bin/bash -c \"set -o pipefail && $bed_cmd\"";
    #warn "About to open $cmd\n";
    open $fh, "$cmd|"
        or die "Unable to open $in_fn for reading with $cmd for reading ($!). Stopped";
    #warn "Open succeeded\n";
  LINE:
    while (my $line = <$fh>) {
        chomp $line;
        #warn "LINE=$line\n";

        my (
            $chr1,     $gff_src,   $gff_type,  $rd_left, $rd_right,
            $mapq,     $rd_strand, $gff_phase, $rd_attr, $chr2,
            undef,     $feature,   $f_left,    $f_right, undef,
            $f_strand, undef,      $f_attr
        ) = split(/\t/, $line);

        next LINE if (!$feature or ($feature ne 'gene' and $feature ne 'exon'));
        next if (  $opt_r and $opt_r ne 'all'
                and !$opt_k
                and defined $range_left
                and $rd_left < $range_left);

        my $xq_mq = '';
        if ($rd_attr =~ m/\bXQ=([^;]+)/) {
            $xq_mq = $1;
            if ($mapq < $opt_M and $xq_mq < $opt_M) {
                $read_counts{low_mapq_filter}++;
                next LINE;
            }
        }
        my $rd_nm = '';
        if ($rd_attr =~ m/\bID=([^;]+)/) {
            $rd_nm = $1;
        }
        else {
            die "No read ID defined in $line. Stopped";
        }

        #$DEBUG = ($rd_nm eq 'FCD1JGRACXX:4:1203:14915:64109#ACCAGACT');
        my $num_align = 1;
        if ($rd_attr =~ m/NH=([^;]+)/) {
            $num_align = $1;
        }
        my $rd_flags = '';
        my $rd_num   = '';
        my $rd_rev = 0;
        if ($rd_attr =~ m/flags=([^;]+)/) {
            $rd_flags = $1;
            if ($rd_flags & 0x4) {
                $read_counts{unmapped}++;
                next LINE;
            }
            if ($rd_flags & 0x100) {

               #warn "Skipping secondary\n";
               #skip secondary alignments (now that we can have multiple ones)
                ####REEVALUATE FOR NON-GSNAP ALIGNERS
                next LINE;
            }
            if ($rd_flags & 0x40) {
                $rd_num = '-1';
            }
            elsif ($rd_flags & 0x80) {
                $rd_num = '-2';
            }
            if ($rd_flags & 0x10) {
                $rd_rev = 1;
            }
        }
        my $cigar = '';
        if ($rd_attr =~ m/CIGAR=([^;]+)/) {
            $cigar = $1;
        }
        my $f_geneid = '';
        if ($f_attr =~ m/GeneID:([^;,]+)/) {
            $f_geneid = $1;
        }
        elsif ($f_attr =~ m/Ensembl:([^;,]+)/) {
            $f_geneid = $1;
        }
        if (!$f_geneid) {
            #warn "No gene id defined in line $line. Using 'unknown'. ";
            $f_geneid = 'unknown';
        }
        my $f_gene_symbol = '';
        if ($f_attr =~ m/\bgene=([^;]+)/) {
            $f_gene_symbol = $1 || $gene2nm{$f_geneid};
            if ($f_gene_symbol) {
                $gene2nm{$f_geneid} = $f_gene_symbol;
            }
        }

        if ($DEBUG) {
            $f_geneid = "$f_gene_symbol($f_geneid)";
        }
        if ($DEBUG) {

            #warn "Processing $feature $f_geneid $f_left-$f_right\n";
        }
        if ($num_align > $opt_m) {
            $read_counts{too_many_mappings}++;
            next LINE;
        }
        #################WE NEED TO REDO THESE READ COUNTS SO THEY ARE ONLY DONE ONCE
        #PER READ!
        if ($opt_s) {
            if ($opt_s eq '+' and $rd_strand ne $f_strand) {
                $read_counts{wrong_read_strand}++;
                next LINE;
            }
            elsif ($opt_s eq '-' and $rd_strand eq $f_strand) {
                $read_counts{wrong_read_strand}++;
                next LINE;
            }
        }

        #If we know our strand due to a splice, we can discard anything on the
        #wrong strand
        my $splice_strand = 0;
        if ($rd_attr =~ m/XS=(.)/) {
            $splice_strand = $1;
            if ($DEBUG) {
                #warn "SpliceStrand (XS) is $splice_strand. Strand for $feature of gene $f_geneid is $f_strand\n";
            }
            if ($splice_strand ne $f_strand) {
                $read_counts{wrong_splice_strand}++;
                next LINE;
            }

#Don't do the following. We have cases where there is an XS but no N in the
#cigar. I'm not sure what that means, but this does not do what I intended
#       #If we know that we have a splice and we're matching an exon that extends
#       #across the splice then we know we shouldn't match that exon. We can't
#       #check this carefully without checking the CIGAR string, but we can do a
#       #quick check here.
#       if ($feature eq 'exon' and $f_left <= $rd_left and $f_right >=
#           $rd_right) {
#           #this exon is an intron retention and we're spliced, so we can
#           #ignore it.
#           next LINE;
#       }
        }

        if ($mfh and $num_align > 1) {
            print {$mfh} join("\t",
                $rd_nm,    $chr1, $gff_src,   $gff_type,  $rd_left,
                $rd_right, $mapq, $rd_strand, $gff_phase, $rd_attr),
              "\n";
            $read_counts{multimappings}++;
            next LINE;
        }
        elsif ($num_align == 1) {
            $read_counts{unique_mappings}++;
        }
        my $aln_key = "$chr1:$rd_left-$rd_right";

        if ($cur_rd and $cur_rd ne $rd_nm) {
            if ($single_cell) {
                my $cell_id = '';
                if ($cur_rd =~ m/\(([^,)]+)/) {
                    $cell_id = $1;
                }
                #make these spring into existence here so we keep them
                if (!$gene_counts{$cell_id}) {
                    $gene_counts{$cell_id} = {};
                }
                if (!$exon_counts{$cell_id}) {
                    $exon_counts{$cell_id} = {};
                }
                if (!$novel_gene_counts{$cell_id}) {
                    $novel_gene_counts{$cell_id} = {};
                }
                if (!$junction_counts{$cell_id}) {
                    $junction_counts{$cell_id} = {};
                }
                flush_single_read($cur_rd, \%cur_info,
                              $exon_counts{$cell_id}, $junction_counts{$cell_id},
                              $gene_counts{$cell_id}, $novel_gene_counts{$cell_id},
                              $ifh);
            } else {
                flush_single_read($cur_rd, \%cur_info,
                                  \%exon_counts, \%junction_counts, 
                                  \%gene_counts, \%novel_gene_counts, $ifh);
           }
            %cur_info = ();
            %gene2nm  = ();
        }

        #        $DEBUG = 1;
        if (!$cur_info{$rd_num}{$aln_key}) {
            $cur_rd = $rd_nm;
            $cur_info{$rd_num}{$aln_key} = {
                name          => $rd_nm,
                chr           => $chr1,
                left          => $rd_left,
                right         => $rd_right,
                strand        => $rd_strand,
                cigar         => $cigar,
                splice_strand => $splice_strand,
                read_reversed => $rd_rev,
            };
        }
        my $f_rec =
          $cur_info{$rd_num}{$aln_key}{features}{$feature}{$f_geneid}{$f_left}
          {$f_right}
          || {
            strand => $f_strand,
            chr    => $chr1,
            name   => "$chr1:$f_left-$f_right",
          };

    #The same exon may be internal in some transcripts and terminal in others.
    #We mark it as extendable if it is terminal in any transcript.
        if ($feature eq 'exon' and $f_attr =~ m/\bloc=([^;]+)/) {
            my $loc = $1;

            #loc can be int, 5p, 3p, or 5p3p (or undefined)
            if ($loc =~ m/5p/) {
                if ($f_strand eq '+') {
                    $f_rec->{extend_left} = 1;
                }
                else {
                    $f_rec->{extend_right} = 1;
                }
            }
            if ($loc =~ m/3p/) {
                if ($f_strand eq '+') {
                    $f_rec->{extend_right} = 1;
                }
                else {
                    $f_rec->{extend_left} = 1;
                }
            }
        }
        $cur_info{$rd_num}{$aln_key}{features}{$feature}{$f_geneid}{$f_left}
          {$f_right} = $f_rec;
 		   }    #while LINE

    if ($single_cell) {
        my $cell_id = '';
        if ($cur_rd and $cur_rd =~ m/\(([^,)]+)/) {
            $cell_id = $1;
        }
        flush_single_read($cur_rd, \%cur_info,
                      $exon_counts{$cell_id}, $junction_counts{$cell_id},
                      $gene_counts{$cell_id}, $novel_gene_counts{$cell_id},
                      $ifh);
    } else {
        flush_single_read($cur_rd, \%cur_info,
                      \%exon_counts, \%junction_counts,
                      \%gene_counts, \%novel_gene_counts, $ifh);
    }
    if ($delete_tmp_gff) {
        unlink($delete_tmp_gff);
    }

    if (!$opt_q) {
        warn "Following counts are not on a per-read basis.\n";

        foreach my $key (keys %read_counts) {
            warn "$key\t$read_counts{$key}\n";
        }
    }

    if ($single_cell) {
        foreach my $cell (sort keys %gene_counts) {
            foreach my $gene (sort keys %{$gene_counts{$cell}}) {
                my @out = (
                    'Gene', $gene,
                    $gene_counts{$cell}{$gene}{unambiguous} || 0,
                    $gene_counts{$cell}{$gene}{ambiguous}   || 0,
                    $gene, $cell,
                );
                if ($opt_R) {
                    push @out,
                      $gene_counts{$cell}{$gene}{unambiguous_ex} || '',
                      $gene_counts{$cell}{$gene}{ambiguous_ex}   || '';
                }
                print {$ofh} join("\t", @out), "\n";
            }
        }
        foreach my $cell (sort keys %novel_gene_counts) {
            foreach my $gene (sort keys %{$novel_gene_counts{$cell}}) {
                my @out = (
                    'Novel_Exon_Gene', $gene,
                    $novel_gene_counts{$cell}{$gene}{unambiguous} || 0,
                    $novel_gene_counts{$cell}{$gene}{ambiguous}   || 0, 
                    $gene, $cell,
                );
                if ($opt_R) {
                    push @out,
                      $novel_gene_counts{$cell}{$gene}{unambiguous_ex} || '',
                      $novel_gene_counts{$cell}{$gene}{ambiguous_ex}   || '';
                }
                print {$ofh} join("\t", @out), "\n";
            }
        }
        foreach my $cell (sort keys %exon_counts) {
            foreach my $exon (sort keys %{$exon_counts{$cell}}) {
                my @out = (
                    'Exon',
                    $exon,
                    $exon_counts{$cell}{$exon}{unambiguous} || 0,
                    $exon_counts{$cell}{$exon}{ambiguous}   || 0,
                    join(',', sort keys %{ $exon_counts{$cell}{$exon}{geneids} }),
                    $cell,
                );
                if ($opt_R) {
                    push @out,
                      $exon_counts{$cell}{$exon}{unambiguous_ex} || '',
                      $exon_counts{$cell}{$exon}{ambiguous_ex}   || '';
                }
                print {$ofh} join("\t", @out), "\n";
            }
        }
        foreach my $cell (sort keys %junction_counts) {
            foreach my $junction (sort keys %{$junction_counts{$cell}}) {
                my @out = (
                    'Junction',
                    $junction,
                    $junction_counts{$cell}{$junction}{unambiguous} || 0,
                    $junction_counts{$cell}{$junction}{ambiguous}   || 0,
                    join(',', keys %{ $junction_counts{$cell}{$junction}{geneids} }),
                    $cell,
                );
                if ($opt_R) {
                    push @out,
                      $junction_counts{$cell}{$junction}{unambiguous_ex} || '',
                      $junction_counts{$cell}{$junction}{ambiguous_ex}   || '';
                }
                print {$ofh} join("\t", @out), "\n";
            }
        }
    } else {
        #Non single cell mode
        foreach my $gene (sort keys %gene_counts) {
            my @out = (
                'Gene', $gene,
                $gene_counts{$gene}{unambiguous} || 0,
                $gene_counts{$gene}{ambiguous}   || 0, $gene,
            );
            if ($opt_R) {
                push @out,
                  $gene_counts{$gene}{unambiguous_ex} || '',
                  $gene_counts{$gene}{ambiguous_ex}   || '';
            }
            print {$ofh} join("\t", @out), "\n";
        }
        foreach my $gene (sort keys %novel_gene_counts) {
            my @out = (
                'Novel_Exon_Gene', $gene,
                $novel_gene_counts{$gene}{unambiguous} || 0,
                $novel_gene_counts{$gene}{ambiguous}   || 0, $gene,
            );
            if ($opt_R) {
                push @out,
                  $novel_gene_counts{$gene}{unambiguous_ex} || '',
                  $novel_gene_counts{$gene}{ambiguous_ex}   || '';
            }
            print {$ofh} join("\t", @out), "\n";
        }
        foreach my $exon (sort keys %exon_counts) {
            my @out = (
                'Exon',
                $exon,
                $exon_counts{$exon}{unambiguous} || 0,
                $exon_counts{$exon}{ambiguous}   || 0,
                join(',', sort keys %{ $exon_counts{$exon}{geneids} }),
            );
            if ($opt_R) {
                push @out,
                  $exon_counts{$exon}{unambiguous_ex} || '',
                  $exon_counts{$exon}{ambiguous_ex}   || '';
            }
            print {$ofh} join("\t", @out), "\n";
        }
        foreach my $junction (sort keys %junction_counts) {
            my @out = (
                'Junction',
                $junction,
                $junction_counts{$junction}{unambiguous} || 0,
                $junction_counts{$junction}{ambiguous}   || 0,
                join(',', keys %{ $junction_counts{$junction}{geneids} }),
            );
            if ($opt_R) {
                push @out,
                  $junction_counts{$junction}{unambiguous_ex} || '',
                  $junction_counts{$junction}{ambiguous_ex}   || '';
            }
            print {$ofh} join("\t", @out), "\n";
        }
    }
}    #sub implement_counts

#We add the counts coming from a uniquely aligned read to the appropriate
#exon, super_exon, exon-junction, gene, or super gene
#The basic approach is the following:
#   1) Break up the read at all splice sites. We depend on the existence of an
#   'N' tag in the CIGAR string to know if there are any splice sites and to
#   tell us where they are.
#   2) We now have a list of exons with definite and indefinite boundaries.
#   Any boundary set by a splice is considered definite. Any boundary set by
#   the end of the alignment is considered indefinite. If we had at least one
#   splice we also have one or more junctions.
#   3) Process each of the exons. If all its definite boundaries coincide
#   with those of an exon in our list, count it as a hit for that exon.
#   Indefinite boundaries just need to be within the exon (plus
#   $indefinite_exon_slop to allow for a little misalignment). If it does not
#   match any known exons by these criteria we do not count it as an exon
#   match (it still can count as a gene match). If it matches more than one
#   exon we create a super-exon to get an unambiguous count and give ambiguous
#   counts to each of the component exons.
#   4) Exon junctions get counted when we have a match to one or more exons on
#   both sides of a splice. Either end may be a super-exon in which case we
#   will give unambiguous counts to super-exon-junctions and ambiguous counts
#   to simple exon junctions.
#   5) Gene counts are collected:
#      We increment the gene count if we matched at least one exon within the
#      gene. It's a unique count if this is only true for a single gene id.
#      We increment the novel_exon_gene count if we're in a gene region but
#      did not match a known exon (or if we're in the extended region and
#      extensions are turned on.
#
#      If we match more than one gene we create a comma delimited
#      gene_complex.
#
#Note that we won't have a gene on our list if we've got strand information
#that is wrong if we get here, so we can ignore strand.
sub flush_single_read {
    my ($rd_nm, $href, $ex_cnt_href, $jnc_cnt_href, $gn_cnt_href, $ng_cnt_href, $ifh) = @_;

    #$DEBUG = ($rd_nm eq 'FCD1JGRACXX:4:1203:14915:64109#ACCAGACT');
    #We need to do all of this twice, once for each read number (for paired
    #end reads).
    foreach my $rd_num (sort keys %$href) {

     #We generate counts for each alignment. First we just make a lists of all
     #the exons, junctions, genes, and 'NovelExonGenes' (counts in a gene
     #region that do not match a known exon). After we've done this, we will
     #create any needed composite objects and assign counts as ambiguous or
     #unambiguous in the global counts
        my %junctions_found;
        my %genes_found;
        my %novel_exon_genes_found;

    #We have to keep track of which portion of a read matched which exons.
    #That is, the first half may match 3 different exons (either due to
    #overlap or due to a separate genomic alignment and the 2nd half may match
    #a different set of exons. There may be some overlap. We need to only
    #declare a composite exon when the same portion of a read overlaps
    #multiple exons. We record in %read_seg2exons the exons that match each
    #read segment. When we are doing the counting we count composite exons
    #whenever overlapping read segments match multiple exons.
        my %read_seg2exon;

        my %exon2gene;
        my %junc2gene;
        foreach my $aln_key (keys %{$href->{$rd_num}}) {

            warn "Processing $aln_key for read $rd_nm$rd_num\n" if ($DEBUG);
            my @poss_exons = get_exons($href->{$rd_num}{$aln_key}{features}{exon});


            my @poss_genes = get_genes($href->{$rd_num}{$aln_key}{features}{gene});

    #This read alignment defines a set of partial exons and junctions. When we
    #have a splice on one side of an exon, we have a definite bound on that
    #side. When we don't have a splice we have an indefinite bound.
            my @read_exons;
            my @read_junctions;
            identify_align_exons_and_junctions($href->{$rd_num}{$aln_key},
                \@read_exons, \@read_junctions);

     #Now we've got a set of possible exons to match in @poss_exons. A set of
     #possible genes to match in @poss_genes and a set of read defined exons
     #and junctions in @read_exons and @read_junctions.

      #Identify which of the possible exons are actually matches to one of the
      #alignment defined exons
      #Each of the read exons will match a potentially different set of
      #poss_exons. The result is a list of lists. There is a list for each
      #input read_exon. Each list is the list of matched poss_exons for that
      #read exon.
            my @matched_sets =
              match_exons(\@read_exons, \@poss_exons, \%exon2gene);
            #We need to keep track of the aligned portion of the read (in read
            #coordinates) to do the segment processing properly. For this, we
            #need to know how much read sequence is aligned and whether it is
            #reversed. We get this from the CIGAR string and read_reversed.
            my $read_aligned_length = 0;
            my $cigar = $href->{$rd_num}{$aln_key}{cigar};
            my $read_reversed = $href->{$rd_num}{$aln_key}{read_reversed};
            while ($cigar =~ m/(\d+)([MIDNSHP=X])/g) {
                my ($len, $op) = ($1, $2);
                if ($op eq 'M' or $op eq '=' or $op eq 'X') {
                    $read_aligned_length += $len;
                }
            }
            warn "read_aligned_length=$read_aligned_length\n" if ($DEBUG);

            my $read_seg_left;
            my $read_seg_right;
            #NOTE: In using the alignment length along the reference sequence
            #we are not quite correct. We're ignoring insertions and deletions
            #in this section. In order to do things properly we would have to
            #apportion the cigar string appropriately into each segment and
            #watch the length changes explicitely. For the moment I am
            #ignoring this issue. I think it will be minor.
            my $last_seg_len;
            SEG:
            foreach my $read_seg_i (0 .. $#matched_sets) {
                my $set      = $matched_sets[$read_seg_i];
                my $read_seg = $read_exons[$read_seg_i];
                my $seg_len = ($read_seg->{right} - $read_seg->{left}) + 1;
                warn "read_seg=($read_seg->{left},$read_seg->{right}) length = $seg_len\n" if ($DEBUG);
                #We can have a soft-clipped region followed immediately by an
                #intron, in this case we have a 0 length segment. This did not
                #used to happen in the older gsnap versions (2014 and
                #previous) not sure exactly when this changed.
                next SEG if (!$seg_len);
                if (!defined $read_seg_left) {
                    if ($read_reversed) {
                        $read_seg_left = $read_aligned_length - $seg_len;
                        $read_seg_right = $read_aligned_length - 1;
                    } else {
                        $read_seg_left = 0;
                        $read_seg_right = $seg_len - 1;
                    }
                } elsif ($read_reversed) {
                    $read_seg_left -= $seg_len;
                    $read_seg_right -= $last_seg_len;
                } else {
                    $read_seg_left += $last_seg_len;
                    $read_seg_right += $seg_len;
                }
                my $seg_key  = "$read_seg_left-$read_seg_right";
                warn "seg_key = $seg_key\n" if ($DEBUG);
                $last_seg_len = $seg_len;

               #Record any gene ids that we found, and record which exons each
               #read segment overlaps with.
                $read_seg2exon{$seg_key}{'length'} = $seg_len;
                $read_seg2exon{$seg_key}{left}  = $read_seg_left;
                $read_seg2exon{$seg_key}{right} = $read_seg_right;
                foreach my $exon (@$set) {
                    $genes_found{ $exon->{geneid} } = $href->{$rd_num}{$aln_key}{name};
                    warn "Saving exon $exon->{name} as a match for read_seg $seg_key gene is $exon->{geneid}\n" if ($DEBUG);
                    $read_seg2exon{$seg_key}{exons}{ $exon->{name} } = 1;
                }
            }

            #Now we find and count junctions
            my @matched_junctions =
              match_junctions(\@read_junctions, \@poss_exons, \%junc2gene);
            foreach my $jname (@matched_junctions) {
                $junctions_found{$jname} = $href->{$rd_num}{$aln_key}{name};
            }

      #If we didn't exactly match any exons we don't count this alignment
      #against genes, we count it against 'novel_exon_genes' This will include
      #genes that are within our 5p and 3p windows.
            if (!%genes_found) {
                my @gene_ids = map { $_->{geneid} } @poss_genes;
                foreach my $id (@gene_ids) {
                    $novel_exon_genes_found{$id} = $href->{$rd_num}{$aln_key}{name};
                }
            }
        }

      #Now we've been through all alignments for this read and have records of
      #all exons, junctions and genes matched. Count unique and ambiguous
      #matches and create any complex objects we need (which always get unique
      #counts.

    #We go through each of the read_exons separately. That is, the alignments
    #before and after a splice site. Only if a given read segment matches more
    #than one exon do we need to create a complex exon.
    #Now we go through each of the read segments. We do this ordered by
    #segment length. If we have a read segment that overlaps several others we
    #want to collapse them all into the larger one. I.E., given
    #     A   [----------------]
    #     B   [---]
    #     C       [-----]
    #We want to look a segment A first and collapse B and C matches into
    #a single complex match.
    #Method, Pick the longest segment
    #        Identify all overlapping segments
    #        Identify all exons from all these overlapping segments and call
    #           them a single complex exon.
    #        Delete these segments and start over (until no more segments).
        while (keys %read_seg2exon) {
            my $key_seg;
            my $key_seg_len = 0;
            foreach my $seg_key (keys %read_seg2exon) {
                if ($read_seg2exon{$seg_key}->{'length'} >= $key_seg_len) {
                    $key_seg     = $read_seg2exon{$seg_key};
                    $key_seg_len = $key_seg->{'length'};
                }
            }
            my @overlapping_segs;
            foreach my $seg_key (keys %read_seg2exon) {
                my $rec = $read_seg2exon{$seg_key};
                next
                  if ( $rec->{left} > $key_seg->{right}
                    or $rec->{right} < $key_seg->{left});
                warn "We say that $seg_key overlaps with $key_seg->{left},$key_seg->{right}\n" if ($DEBUG);
                push @overlapping_segs, $rec;
                delete $read_seg2exon{$seg_key};
            }

            #Now add counts for all the exons matched by any of the segments
            #If there is only one, we have a simple, unique count.
            #If there is more than one we have simple ambiguous counts and a
            #unique count against the complex object.

            my %exons_found;
            foreach my $seg (@overlapping_segs) {
                @exons_found{ keys %{ $seg->{exons} } } = ();
            }
            my @all_exons = keys %exons_found;
            warn "All exons = @all_exons\n" if ($DEBUG);
            if (@all_exons) {
                if (@all_exons == 1) {

                    #Only matched a single exon. We've got it easy.
                    my $ex_name = $all_exons[0];
                    $ex_cnt_href->{$ex_name}{unambiguous}++;
                    $ex_cnt_href->{$ex_name}{unambiguous_ex} = $rd_nm;
                    #warn "$rd_nm\tExon\t$ex_name\tUnambiguous\n";
                    if ($ifh) {
                        print {$ifh} "$rd_nm\tExon\t$ex_name\tUnambiguous\n";
                    }
                    foreach my $gene (keys %{ $exon2gene{$ex_name}}) {
                        $ex_cnt_href->{$ex_name}{geneids}{$gene} = 1;
                    }
                }
                else {

         #Multiple exons, Create a complex exon to get a unique count and then
         #give ambiguous counts to all the components

         #We have a special case here:
         #      When a read is just barely spliced (like 2 or 3bp on the other end)
         #      it's common for the read to be multiply aligned:
         #          As a spliced read
         #          As an unspliced read with the few bp matching locally
         #          instead of over the splice
         #      When this happens it gets counted both as an unambiguous
         #      junction read and as ambiguously aligning to both exons.
         #      What we are doing here is just trying to lower the number of
         #      times this happens by checking to see if the corresponding
         #      junction exists. If it does, we count it as unambiguous against
         #      both exons.

                   my $counted = 0;
                   if (scalar @all_exons == 2) {
                        my $jname1 = "$all_exons[0]-^-$all_exons[1]";
                        my $jname2 = "$all_exons[1]-^-$all_exons[0]";
                        if ($junctions_found{$jname1} or
                            $junctions_found{$jname2}) {
                            $ex_cnt_href->{$all_exons[0]}{unambiguous}++;
                            $ex_cnt_href->{$all_exons[0]}{unambiguous_ex} = $rd_nm;
                            if ($ifh) {
                                print {$ifh} "$rd_nm\tExon\t$all_exons[0]\tUnambiguous\n";
                            }
                            foreach my $gene (keys %{ $exon2gene{$all_exons[0]}}) {
                                $ex_cnt_href->{$all_exons[0]}{geneids}{$gene} = 1;
                            }
                            $ex_cnt_href->{$all_exons[1]}{unambiguous}++;
                            $ex_cnt_href->{$all_exons[1]}{unambiguous_ex} = $rd_nm;
                            if ($ifh) {
                                print {$ifh} "$rd_nm\tExon\t$all_exons[1]\tUnambiguous\n";
                            }
                            foreach my $gene (keys %{ $exon2gene{$all_exons[1]}}) {
                                $ex_cnt_href->{$all_exons[1]}{geneids}{$gene} = 1;
                            }
                            $counted = 1;
                        }
                    }

                    if (!$counted) {
                        my $comp_name = make_complex_exon_name (\@all_exons);
                        $ex_cnt_href->{$comp_name}{unambiguous}++;
                        $ex_cnt_href->{$comp_name}{unambiguous_ex} = $rd_nm;
                        if ($ifh) {
                            print {$ifh} "$rd_nm\tExon\t$comp_name\tUnambiguous\n";
                        }
                        foreach my $ex_name (@all_exons) {
                            foreach my $gene (keys %{ $exon2gene{$ex_name}}) {
                                $ex_cnt_href->{$comp_name}{geneids}{$gene} = 1;
                                $ex_cnt_href->{$ex_name}{geneids}{$gene} = 1;
                            }
                            $ex_cnt_href->{$ex_name}{ambiguous}++;
                            $ex_cnt_href->{$ex_name}{ambiguous_ex} = $rd_nm;
                            if ($ifh) {
                                print {$ifh} "$rd_nm\tExon\t$ex_name\tAmbiguous\n";
                            }
                        }
                    }
                }
            }
        }

        #Ditto for junctions
        my @all_junctions = keys %junctions_found;
        if (@all_junctions) {
            if (@all_junctions == 1) {

                #Only matched a single junction. We've got it easy.
                my $jname = $all_junctions[0];
                $jnc_cnt_href->{$jname}{unambiguous}++;
                $jnc_cnt_href->{$jname}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tJunction\t$jname\tUnambiguous\n";
                }
                $jnc_cnt_href->{$jname}{geneids}{ $junc2gene{$jname} } = 1;
            }
            else {

 #Multiple junctions, Create a complex junction to get a unique count and then
 #give ambiguous counts to all the components
                my $comp_name = join(',', sort @all_junctions);
                $jnc_cnt_href->{$comp_name}{unambiguous}++;
                $jnc_cnt_href->{$comp_name}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tJunction\t$comp_name\tUnambiguous\n";
                }
                foreach my $jname (@all_junctions) {
                    $jnc_cnt_href->{$comp_name}{geneids}
                      { $junc2gene{$jname} } = 1;
                    $jnc_cnt_href->{$jname}{ambiguous}++;
                    $jnc_cnt_href->{$jname}{ambiguous_ex} = $rd_nm;
                    if ($ifh) {
                        print {$ifh} "$rd_nm\tJunction\t$jname\tAmbiguous\n";
                    }
                    $jnc_cnt_href->{$jname}{geneids}{ $junc2gene{$jname} } =
                      1;
                }
            }
        }

        #Same basic idea at the gene level
        my @all_genes = keys %genes_found;
        if (@all_genes) {
            if (@all_genes == 1) {

                #Only matched a single gene. We've got it easy.
                my $geneid = $all_genes[0];
                $gn_cnt_href->{$geneid}{unambiguous}++;
                $gn_cnt_href->{$geneid}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tGene\t$geneid\tUnambiguous\n";
                }
            }
            else {

         #Multiple genes, Create a complex gene to get a unique count and then
         #give ambiguous counts to all the components
                my $comp_name = join(',', sort @all_genes);
                $gn_cnt_href->{$comp_name}{unambiguous}++;
                $gn_cnt_href->{$comp_name}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tGene\t$comp_name\tUnambiguous\n";
                }
                foreach my $geneid (@all_genes) {
                    $gn_cnt_href->{$geneid}{ambiguous}++;
                    $gn_cnt_href->{$geneid}{ambiguous_ex} = $rd_nm;
                    if ($ifh) {
                        print {$ifh} "$rd_nm\tGene\t$geneid\tAmbiguous\n";
                    }
                }
            }
        }

        #And again for the 'novel_exon_genes'
        my @all_ne_genes = keys %novel_exon_genes_found;
        if (@all_ne_genes) {
            if (@all_ne_genes == 1) {

                #Only matched a single gene. We've got it easy.
                my $geneid = $all_ne_genes[0];
                $ng_cnt_href->{$geneid}{unambiguous}++;
                $ng_cnt_href->{$geneid}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tGenePlus\t$geneid\tUnambiguous\n";
                }
            }
            else {

         #Multiple genes, Create a complex gene to get a unique count and then
         #give ambiguous counts to all the components
                my $comp_name = join(',', sort @all_ne_genes);
                $ng_cnt_href->{$comp_name}{unambiguous}++;
                $ng_cnt_href->{$comp_name}{unambiguous_ex} = $rd_nm;
                if ($ifh) {
                    print {$ifh} "$rd_nm\tGenePlus\t$comp_name\tUnambiguous\n";
                }
                foreach my $geneid (@all_ne_genes) {
                    $ng_cnt_href->{$geneid}{ambiguous}++;
                    $ng_cnt_href->{$geneid}{ambiguous_ex} = $rd_nm;
                    if ($ifh) {
                        print {$ifh} "$rd_nm\tGenePlus\t$geneid\tAmbiguous\n";
                    }
                }
            }
        }
    }    #For each read number
}    #sub flush_single_read

#Get a list of all the exons that overlapped with this alignment
sub get_exons {
    my $href = shift;

    my @poss_exons;
    foreach my $geneid (sort keys %$href) {
        foreach my $left (sort keys %{ $href->{$geneid} }) {
            foreach my $right (sort keys %{ $href->{$geneid}{$left} }) {
                warn "pos exon $geneid $left,$right\n" if ($DEBUG);
                my $rec = $href->{$geneid}{$left}{$right};
                $rec->{geneid} = $geneid;
                $rec->{left}   = $left;
                $rec->{right}  = $right;
                push @poss_exons, $rec;
            }
        }
    }
    return @poss_exons;
}

#Get a list of all the genes that overlapped with this alignment
sub get_genes {
    my $href = shift;
    my @poss_genes;
    foreach my $geneid (sort keys %$href) {
        foreach my $left (sort keys %{ $href->{$geneid} }) {
            foreach my $right (sort keys %{ $href->{$geneid}{$left} }) {
                my $rec = $href->{$geneid}{$left}{$right};
                $rec->{geneid} = $geneid;
                $rec->{left}   = $left;
                $rec->{right}  = $right;
                push @poss_genes, $rec;
            }
        }
    }
    return @poss_genes;
}

#This read alignment defines a set of partial exons and junctions. When we
#have a splice on one side of an exon, we have a definite bound on that
#side. When we don't have a splice we have an indefinite bound.
sub identify_align_exons_and_junctions {
    my ($href, $exon_lref, $junc_lref) = @_;

    if ($href->{cigar} !~ m/N/) {

        #No splicing, we have a single exon with both ends indefinite
        push @$exon_lref,
          {
            left_definite  => 0,
            left           => $href->{left},
            right_definite => 0,
            right          => $href->{right},
          };
    }
    else {

        #We've got at least one splice.
        my $cur_left      = $href->{left};
        my $left_definite = 0;
        my $cur_right     = $cur_left;
        while ($href->{cigar} =~ m/(\d+)([MIDNSHP=X])/g) {
            my ($len, $op) = ($1, $2);
            next if ($op eq 'S' or $op eq 'H' or $op eq 'I');

            if (   $op eq 'M'
                or $op eq '='
                or $op eq 'X'
                or $op eq 'D'
                or $op eq 'P')
            {
                $cur_right += $len;
                next;
            }
            elsif ($op eq 'N') {
                push @$exon_lref,
                  {
                    left_definite  => $left_definite,
                    left           => $cur_left,
                    right_definite => 1,
                    right          => $cur_right - 1,
                  };
                push @$junc_lref,
                  {
                    left  => $cur_right - 1,
                    right => $cur_right + $len,
                  };
                $left_definite = 1;
                $cur_left      = $cur_right + $len;
                $cur_right     = $cur_left;
            }
            else {
                die "CIGAR op of $op unknown. Cigar is $href->{cigar} Read is $href->{name}\n";
            }
        }
        if ($cur_right > $cur_left) {
            push @$exon_lref,
              {
                left_definite  => $left_definite,
                left           => $cur_left,
                right_definite => 0,
                right          => $cur_right - 1,
              };
        }
    }
}

#Match up overlapping exons with alignment defined exons and return the set of
#matched exons.
sub match_exons {
    my ($read_exons_lref, $poss_exons_lref, $ex2gene_href) = @_;

    my @matching_list;
    foreach my $read_exon (@$read_exons_lref) {
        my @matched_exons;
        if ($DEBUG) {
            warn
              "Assessing read_exon $read_exon->{left}, $read_exon->{right}\n";
            if ($read_exon->{left_definite}) {
                warn "left_definite\n";
            }
            else {
                warn "Not left_definite\n";
            }
            if ($read_exon->{right_definite}) {
                warn "right_definite\n";
            }
            else {
                warn "Not right_definite\n";
            }
        }

        foreach my $poss_exon (@$poss_exons_lref) {
            #if (!defined $poss_exon->{left}) {
            #    die "HERE\n", Dump($poss_exons_lref), "\n";
            #}
            if ($DEBUG) {
                warn "Checking poss_exon $poss_exon->{left}, $poss_exon->{right} gene is $poss_exon->{geneid}\n";
                warn "extend_left is ", ($poss_exon->{extend_left} || 0), "\n";
                warn "extend_right is ", ($poss_exon->{extend_right} || 0), "\n";
            }
            next
              if ( $read_exon->{left} > $poss_exon->{right}
                or $read_exon->{right} < $poss_exon->{left});
            my $left_match = 0;
            if (    $read_exon->{left_definite}
                and $read_exon->{left} == $poss_exon->{left})
            {
                $left_match = 1;
            }
            elsif (
                   !$read_exon->{left_definite}
                and $read_exon->{left} < $poss_exon->{right}
                and ($read_exon->{left} >=
                    ($poss_exon->{left} - $indefinite_exon_slop)
                    or $poss_exon->{extend_left})
              )
            {
                $left_match = 1;
            }
            my $right_match = 0;
            if (    $read_exon->{right_definite}
                and $read_exon->{right} == $poss_exon->{right})
            {
                $right_match = 1;
            }
            elsif (
                   !$read_exon->{right_definite}
                and $read_exon->{right} > $poss_exon->{left}
                and ($read_exon->{right} <=
                    ($poss_exon->{right} + ($indefinite_exon_slop+1))
                    or $poss_exon->{extend_right})
              )
            {
                #warn "HERE: $read_exon->{right} $poss_exon->{left} $poss_exon->{right} $indefinite_exon_slop $poss_exon->{extend_right}\n";
                $right_match = 1;
            }
            if ($DEBUG) {
                warn "Right_match:$right_match Left_match:$left_match\n";
            }
            if ($right_match and $left_match) {
                push @matched_exons, $poss_exon;
                if ($DEBUG) {
                    warn "assigning gene $poss_exon->{geneid} for exon $poss_exon->{name}\n";
                }
                $ex2gene_href->{ $poss_exon->{name} }{$poss_exon->{geneid}} = 1;
            }
        }
        push @matching_list, \@matched_exons;
    }
    return @matching_list;
}

sub match_junctions {
    my ($read_juncs_lref, $poss_exons_lref, $j2gene_href) = @_;

    my @matched_junctions;
    foreach my $junc (@$read_juncs_lref) {
        my @left_exons;
        my @right_exons;
        foreach my $poss_exon (@$poss_exons_lref) {
            if ($junc->{left} == $poss_exon->{right}) {
                push @left_exons, $poss_exon;
            }
            elsif ($junc->{right} == $poss_exon->{left}) {
                push @right_exons, $poss_exon;
            }
        }

        next if (!@left_exons or !@right_exons);
        if (scalar @left_exons == 1 and scalar @right_exons == 1) {

            #simple unambiguous case, only one exon on each side
            my $jname = $left_exons[0]{name} . '-^-' . $right_exons[0]{name};
            push @matched_junctions, $jname;
            $j2gene_href->{$jname} = $left_exons[0]{geneid};
        }
        else {

            my $left_name;
            if (scalar @left_exons == 1) {
                $left_name = $left_exons[0]{name};
            }
            else {
                $left_name = make_complex_exon_name (\@left_exons);
            }
            my $right_name;
            if (scalar @right_exons == 1) {
                $right_name = $right_exons[0]{name};
            }
            else {
                $right_name = make_complex_exon_name (\@right_exons);
            }
            my $jname = $left_name . '-^-' . $right_name;
            push @matched_junctions, $jname;
            $j2gene_href->{$jname} = $left_exons[0]{geneid};

   #The below guaranteed a bunch of uninformative extra exons. Why did I think
   #this was a good idea?
   #            foreach my $left (@left_exons) {
   #                foreach my $right (@right_exons) {
   #                    my $jname = $left->{name} . '-^-' . $right->{name};
   #                    push @matched_junctions, $jname;
   #                    $j2gene_href->{$jname} = $left_exons[0]{geneid};
   #                }
   #            }
        }
    }
    return @matched_junctions;
}

#I'm really tempted to disallow grouping chrM with other small contigs since
#it tends to have so many reads.. Really what I ought to do is build some sort
#of expected expression level across the genome map and then equalize the AOC
#rather than equalizing the length of the genomic region...
sub find_regions {
    my ($bam, $hfn, $want_num) = @_;

    #warn "find: hfn=$hfn want_num=$want_num\n";
    my %rgns;
    my $cmd;
    if ($hfn) {
      $cmd = "cat $hfn";
    }
    else {
        $cmd = "samtools view -H $bam";
    }
    $cmd = "/bin/bash -c \"set -o pipefail && $cmd\"";
    open my $fh, "$cmd|"
      or die "Unable to open reading with $cmd ($!).\n";
    my $total_length;
    my $rgn_id = 0;
    while (my $line = <$fh>) {
        chomp $line;
        if ($line =~ m/^\@SQ\s+SN:([^\s]+)\s+LN:(\d+)/) {
            #Looks like a bam header
            my ($seq, $len) = ($1, $2);
            $rgn_id++;
            $rgns{$rgn_id}{'length'} = $len;
            $rgns{$rgn_id}{pieces} = [
                 {  seq    => $seq,
                    start  => 1,
                    stop   => $len,
                    length => $len,
                 }];
            $total_length += $len;
        } elsif ($line =~ m/^([^\t]+)\t(\d+)\t\d+\t\d+\t\d+\s*$/) {
            #looks like a faidx line
            my ($seq, $len) = ($1, $2);
            $rgn_id++;
            $rgns{$rgn_id}{'length'} = $len;
            #warn "faidx $seq $len\n";
            $rgns{$rgn_id}{pieces} = [
                 {  seq    => $seq,
                    start  => 1,
                    stop   => $len,
                    length => $len,
                 }];
            $total_length += $len;
        }
    }
    close $fh
       or die "Unable to get headers ($!). Stopped";

    my $num = scalar keys %rgns;
    if (!$num) {
        if ($hfn) {
            die "No regions specified by $hfn. Stopped";
        } else {
            die "No sequence headers in $bam. Stopped";
        }
    }

    #We sometimes have a very large number of contigs (for poor quality
    #genomes we may have >100,000). In this case we don't want to end up with
    #very large collections of regions as we can easily get lines that are too big
    #for execution. To deal with this we over-ride want_num so that we never end
    #up with more than $max_rgns regions in a set.
    if ($num/$want_num > $max_rgns) {
        $want_num = int($num/$max_rgns);
    }

    #We want to roughly equalize the lengths of the regions we end up with
    #This means splitting big regions, but also combining small ones.
    #Approach:
    #   Add up all the sequence length that we have in all regions.
    #     Divide by the number of hunks we want to yield our target length.
    #     Split all sequences that are > 2X the target length into target
    #     length pieces.
    #     Combine the smallest sequences into hunks that are > .5 the target
    #     length but not more than 1.5x the target length
    #   The above will get us close, but not exactly to the requested number
    #   of hunks
    my $target_length = int($total_length/$want_num);
    #warn "total_len= $total_length want_num=$want_num target_len=$target_length\n";

    #Split the big ones. Note we only split single pieces
    foreach my $key (keys %rgns) {
        if ($rgns{$key}{'length'} >= 2 * $target_length) {
            my @new_pieces = split_region ($rgns{$key}{pieces}[0], $target_length);
            #warn "Split $rgns{$key}{pieces}[0]{seq} into ",
            #     (scalar @new_pieces), " pieces\n";
            delete $rgns{$key};
            foreach my $rgn_rec (@new_pieces) {
                $rgns{++$rgn_id}{'length'} = $rgn_rec->{'length'};
                $rgns{$rgn_id}{pieces} = [$rgn_rec];
            }
        }
    }

    #Combine the small ones. Combine sets of the smallest regions
    #We assume that all these regions consist of a single piece (on input)
    my @cur_set = ();
    my $cur_len = 0;
    foreach my $key (sort {$rgns{$a}{'length'} <=> $rgns{$b}{'length'}} keys %rgns) {
        my $r = $rgns{$key};
        #warn "Checking $key, size is $r->{length} compared with $target_length\n";
        #Quit if the next sequence is getting target length sized by itself
        last if ($r->{'length'} > .5 * $target_length);

        #We're going to combine this sequence with the ones we have in cur_set
        push @cur_set, @{$r->{pieces}};
        $cur_len += $r->{'length'};
        delete $rgns{$key};

        #If adding this sequence get's us close to the target length,
        #combine it with the ones we have and restart.
        if ($cur_len > .5 * $target_length) {
            $rgns{++$rgn_id}{'length'} = $cur_len;
            $rgns{$rgn_id}{pieces} = [@cur_set];
            #    warn "Creating combined set of length $cur_len from ",
            #   join(',', map {$_->{seq}} @cur_set), "\n";
            @cur_set = ();
            $cur_len = 0;
        }

    }
    if (@cur_set) {
        $rgns{++$rgn_id}{'length'} = $cur_len;
        $rgns{$rgn_id}{pieces} = [@cur_set];
        #warn "Creating combined set of length $cur_len from ",
        #   join(',', map {$_->{seq}} @cur_set), "\n";
    }

    #We could try to get closer to the requested number but things get
    #complicated. For now, at least, consider things good enough at this
    #point. Except, hack things so we don't end up with more than $max_rgns in
    #a set (or we end up with lines that are too long).


    my @std_rgns;
    foreach my $key (keys %rgns) {
        my $r = $rgns{$key};
        my @sub_rgns;
        foreach my $p (@{$r->{pieces}}) {
            push @sub_rgns, "$p->{seq}:$p->{start}-$p->{stop}";
        }
        while (@sub_rgns) {
            my @one_set;
            my $cnt = 0;
            while ($cnt < $max_rgns and @sub_rgns) {
                $cnt++;
                push @one_set, shift @sub_rgns;
            }
            #warn (scalar @one_set) . " sub regions joined into one\n";
            push @std_rgns, join(';', @one_set);
        }
    }
    #warn "Total number of sets of regions: ", (scalar @std_rgns), "\n";
    return @std_rgns;
}

#Given a single region and a target length, return a set of sub_regions
#of roughly the requested sizes
#            my @new_pieces = split_region ($rgns{$key}{pieces}, $target_length);
####We assume that this is an untouched region. start is 1 and stop == length
sub split_region {
    my ($r, $target) = @_;
    my $num = int(($r->{'length'} /$target) + .5);
    my @pieces;
    my $cur_start = $r->{start};
    my $seq       = $r->{seq};
    my $new_length = int(($r->{'length'} /$num) + .5);
    foreach my $i (1..$num) {
        push @pieces, {
                seq      => $seq,
                start    => $cur_start,
                stop     => ($cur_start + $new_length) - 1,
                'length' => $new_length,
            };
        $cur_start += $new_length;
    }

    #we may be off by one at the end of the final segment. Fix this.
    my $last = $pieces[$#pieces];
    $last->{stop} = $r->{stop};
    $last->{'length'} = ($last->{stop} - $last->{start}) + 1;


    return @pieces;
}

sub split_read_file {
    my ($fn, $recs, $prefix) = @_;

    #warn "Split $fn $recs $prefix\n";
    my $fcnt = 1;
    open my $fh, '<', $fn
      or die "Unable to open file $fn for reading ($!). Stopped";

    my $ofn = "$prefix.$fcnt";
    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!). Stopped";
    my $last_rd;
    my $lcnt = 0;
    while (my $line = <$fh>) {
        my ($rd, $rest) = split(/\t/, $line, 2);
        if (++$lcnt >= $recs and $rd ne $last_rd) {
            close $ofh;
            $fcnt++;
            $ofn = "$prefix.$fcnt";
            warn  "ofn=$ofn\n";
            open $ofh, '>', $ofn
              or die "Unable to open file $ofn for writing ($!). Stopped";
            $lcnt = 0;
        }
        $last_rd = $rd;
        print {$ofh} $rest;
    }
    close $ofh
       or die "Unable to close file $ofn ($!). Stopped";
    close $fh
       or die "Unable to close file $fn ($!). Stopped";
}

sub merge_results {
    my ($ofn, @dns) = @_;

    #All inputs must be single cell if any are
    my $single_cell;
    #look at one input file to see if this is single cell data.
    my $one_dn = $dns[0];
    my $one_in_fn = (glob("$one_dn/*_counts.*"))[0];
    my $one_title_ln = `head -1 $one_in_fn`;
    if ($one_title_ln =~ m/CellID/) {
        $single_cell = 1;
    } else {
        $single_cell = 0;
    }

    #Very rarely, when we have large numbers of cell ids, we can run into a
    #memory explosion when we just accumulate all the counts in a single hash
    #and then produce the results. To avoid this, we are doing an initial sort
    #by cellid. To make the logic easier, we will also produce a single file
    #for the non-single cell case, but in this case it is not sorted.
    my ($combined_cnts_fh, $combined_cnts_fn) = tempfile(DIR => $local_dn, UNLINK => !$DEBUG);
    close $combined_cnts_fh;
    if ($single_cell) {
        open $combined_cnts_fh, "| sort -T $local_dn -t'\t' -k6,6 >$combined_cnts_fn"
           or die "Unable to open $combined_cnts_fn for writing with sort ($!). Stopped";
    } else {
        open $combined_cnts_fh, '>', $combined_cnts_fn
            or die "Unable to open file $combined_cnts_fn for writing ($!). Stopped";
    }

    foreach my $dn (@dns) {
        foreach my $fn (glob("$dn/*_counts.*")) {
            open my $fh, '<', $fn
              or die "Unable to open file $fn for reading ($!). Stopped";
            my $title_str = <$fh>;
            if ($title_str =~ m/CellID/) {
                if (!$single_cell) {
                    die "One file ($one_in_fn) is single cell and another ($fn) is not. Cannot continue. Stopped";
                }
            } else {
                if ($single_cell) {
                    die "One file ($one_in_fn) is not single cell and another ($fn) is. Cannot continue. Stopped";
                }
            }
            while (my $line = <$fh>) {
                print {$combined_cnts_fh} $line;
            }
        }
    }
    close $combined_cnts_fh;

    #Now we have a single combined counts file, go through and produce the
    #merged counts. For single cell, this is for each cell in turn. For
    #non-single cell it's all just one batch.

    if ($ofn =~ m{/}) {
        (my $odn = $ofn) =~ s{/[^\/]+$}{};
        make_path ($odn);
    }

    my ($ofh, $tmp_ofn) = tempfile(DIR => $local_dn, UNLINK => 0);
    my @heads = ('Type', 'ID', 'UnambiguousCounts', 'AmbiguousCounts', 'GeneID(s)');
    if ($single_cell) {
        push @heads, 'CellID';
    }
    if ($opt_R) {
        push @heads, 'UnambigExRd', 'AmbigExRd';
    }
    print {$ofh} join("\t", @heads), "\n";
    open my $fh, '<', $combined_cnts_fn
        or die "Unable to open file $combined_cnts_fn for reading ($!). Stopped";
    my $cur_cell_id;
    my %counts;
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        my ($class, $id, $un, $amb, $gene_ids, $cell, $ex_un, $ex_am);
        if ($single_cell) {
            ($class, $id, $un, $amb, $gene_ids, $cell, $ex_un, $ex_am)
                = split(/\t/, $line);
            if ($cur_cell_id and $cell ne $cur_cell_id) {
                flush_merged_counts($ofh, $cur_cell_id, \%counts);
                undef %counts;
            }
            $cur_cell_id = $cell;
        } else {
            ($class, $id, $un, $amb, $gene_ids, $ex_un, $ex_am)
                = split(/\t/, $line);
        }
        $counts{$class}{$id}{un}  += $un;
        $counts{$class}{$id}{amb} += $amb;
        foreach my $gene_id (split(/,/, $gene_ids)) {
            $counts{$class}{$id}{geneids}{$gene_id} = 1;
        }
        if ($ex_un) {
            $counts{$class}{$id}{ex_un} = $ex_un;
        }
        if ($ex_am) {
            $counts{$class}{$id}{ex_am} = $ex_am;
        }
    }
    flush_merged_counts($ofh, $cur_cell_id, \%counts);
    close $ofh
       or die "Unable to close mege output temp file $tmp_ofn ($!)\nStopped";
    copy($tmp_ofn, $ofn)
       or die "Unable to copy $tmp_ofn to $ofn ($!)\nStopped";
    unlink $tmp_ofn;
}



sub flush_merged_counts {
    my ($ofh,$cell_id, $counts_href) = @_;

    foreach my $class (sort keys %$counts_href) {
        foreach my $id (sort keys %{ $counts_href->{$class} }) {
            my $un  = $counts_href->{$class}{$id}{un}  || 0;
            my $amb = $counts_href->{$class}{$id}{amb} || 0;
            my $gene_ids = join(',', sort keys %{ $counts_href->{$class}{$id}{geneids} })
              || '';
            if ($opt_R) {
                my $ex_un = $counts_href->{$class}{$id}{ex_un} || '';
                my $ex_am = $counts_href->{$class}{$id}{ex_am} || '';
                if ($cell_id) {
                    print {$ofh} "$class\t$id\t$un\t$amb\t$gene_ids\t$cell_id\t$ex_un\t$ex_am\n";
                } else {
                    print {$ofh} "$class\t$id\t$un\t$amb\t$gene_ids\t$ex_un\t$ex_am\n";
                }
            }elsif ($cell_id) {
                print {$ofh} "$class\t$id\t$un\t$amb\t$gene_ids\t$cell_id\n";
            } else {
                print {$ofh} "$class\t$id\t$un\t$amb\t$gene_ids\n";
            }
        }
    }
}

#Given a set of exon names make a somewhat friendlier name for all of them
#than simply concatenating the names (if possible)
#Sometimes we get a list of exon names and sometimes we get a list of exon
#records.
sub make_complex_exon_name {
    my ($ex_lst_lref) = @_;

    #If all exons are on the same chromosome and all overlap then make our
    #friendlier name. Otherwise we just concatenate in sorted order.
    my $name;
    my $chr;
    my $min_left;
    my $max_right;
    my $can_do = 1;
    my @ex_recs;
    foreach my $ex_something (@$ex_lst_lref) {
        my $ex;
        if (ref $ex_something) {
            $ex = $ex_something;
        } else {
            if ($ex_something =~ m/^([^:]+):(\d+)-(\d+)/) {
                $ex = {
                    chr   => $1,
                    left  => $2,
                    right => $3,
                    name  => $ex_something,
                };
            } else {
                die "Unable to parse simple exon name $ex_something. Stopped";
            }
        }
        push @ex_recs, $ex;

        if (!$chr) {
            $chr = $ex->{'chr'};
        } elsif ($chr ne $ex->{'chr'}) {
            $can_do = 0;
        }
        if (!defined $min_left) {
            $min_left = $ex->{left};
            $max_right = $ex->{right};
        } else {
            if (   $ex->{left} > $max_right
                or $ex->{right} < $min_left) {
               #non-overlapping
               $can_do = 0;
            }
            if ($min_left > $ex->{left}) {
                $min_left = $ex->{left};
            }
            if ($max_right < $ex->{right}) {
                $max_right = $ex->{right};
            }
        }
    }

    #Remove duplicate exon records
    my %seen;
    my @uniq_recs;
    foreach my $ex (@ex_recs) {
        my $key = "$ex->{chr}:$ex->{left}-$ex->{right}";
        if (!$seen{$key}) {
            push @uniq_recs, $ex;
            $seen{$key} = 1;
        }
    }

    if ($can_do) {
        if (scalar @uniq_recs > 1) {
            my @bounds = sort map { "$_->{left}-$_->{right}" } @uniq_recs;
            $name = "$chr:${min_left}[" . join(';', @bounds) . ']';
        } else {
            $name = "$chr:$uniq_recs[0]->{left}-$uniq_recs[0]->{right}";
        }
    } else {
        $name = join(';', sort map {$_->{name}} @uniq_recs);
    }
    return $name;
}

