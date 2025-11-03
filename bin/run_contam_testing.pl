#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  run_contam_testing.pl
#
#        USAGE:  ./run_contam_testing.pl
#
#  DESCRIPTION: Run organism, rRNA, and/or RNA contamination testing
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  10/26/2012 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
#    0.73 James Scherschel 2024-02-01
#    #   --Added requirement for AWS_COSTCENTER env var
#    0.72 John Calley 9/14/23
#       --Now checking return values of moves for success
#    0.71 John Calley 6/4/23
#       --Fixed a warn usage
#    0.70 John Calley 3/16/23
#       --I've completed testing on the use of the new BLAST and parameter
#       sets, so removed the -B flag and made the formerly optional behavior
#       the only behavior.
#       --blast_word_size parameter for id_blasts. We can increase our
#       sensitivity for short sequences significantly by using a word_size of
#       10, but it causes a big slowdown when we don't need it, so we don't
#       want to use it everywhere.
#    0.69 John Calley 3/13/23
#       -Significant changes to enable an optional new set of match parameters
#       enabled by the -B flag. This means that we use a new blast binary
#       ($blastn_bin) so that we can use a custom outfmt and that we have a
#       multi-part parameter going into count_blast_matches and we now support
#       identity criteria based on overlapping ends, and the shorter of the
#       two (query and subject) sequences. At the moment this is experimental,
#       plan is to make it the default after some testing.
#    0.68 John Calley 2/13/23
#       --Fixed a warning which is now fatal
#    0.67 John Calley 1/27/23
#       --Moved sub_edit to util/condor
#    0.66 John Calley 7/1/22
#       --Fixed a chomp on reading smpl2fq that could cause problems when
#       created by Windows.
#    0.65 John Calley 11/10/21
#       --Wasn't properly binning abs lengths from bam_fetch.
#    0.64 John Calley 11/8/21
#       --At some point, due to a missing '$' we were passing in the string
#       'filter' to id_blast instead of the value in the config file. This led
#       to filtering being used (and hence missed hits in some circumstances).
#    0.63 John Calley 11/5/21
#       --The homopolymer report is totally changed. We now report both
#       percent of sequence length AND absolute length as two different
#       records
#    0.62 John Calley 10/29/21
#       --Now we default to using the -f file input if fasta files are
#       requested and -F is not used.
#    0.61 John Calley 5/13/21
#       --fq_fetch will now pick R2 if available, then R1. Previously it
#       always picked R1.
#       --bam_fetch will now pick unmapped reads without regard to R1 or R2
#       Above changes are designed to make homo-polymer test more sensitive
#       and I don't think should matter for the other tests we're doing.
#       --Added a 'pseudo-homopolymer', represented by 'n', it's a run of
#       bases with quality scores <20. NOTE: Only supports sanger (base 33)
#       quality scores at the moment.
#    0.60 John Calley 5/21/20
#       --No longer fatal if we cannot get any BLASTs against a database to
#       work even after splitting. It happened very rarely and was really a
#       pain to deal with when it happened. Also, what we usually do in this
#       case is just declare the job successful and move on anyway. This is
#       just now the way we handle it.
#    0.59 John Calley 11/18/19
#       --The old -R mechanism to pull assay information out of the read ID is
#       causing problems when we give it NextSeq of NovaSeq data where the
#       lane is not significant and we are not separating by lane. Disabled
#       and deprecated -R.
#    0.58 John Calley 10/22/19
#       --Job names often contain the sample id and sometimes the sample id
#       contains a '.', need to remove these so that Dagman doesn't choke.
#    0.57 John Calley 4/17/19
#       --Fixed a bug in the assessment of percent identity in
#       count_blast_matches pointed out by John Didion.
#    0.56 John Calley and Corey James 8/20/18
#       --Changed default value of -R to 0. I don't think we every want
#       anything else any more. The old default caused problems.
#    0.55 John Calley and Corey James 11/10/16
#       --Changed the split up of failed blast jobs to 100 (from 25) and
#       raised the allowable failure rate to 50%. Still happening too often
#       (especially with single cell data).
#    0.54 John Calley 8/23/16
#       --Allowed up to 20% of split up failed blast jobs to fail before we
#       declare failure of the whole blast job. It used to be 10%.
#    0.53 John Calley 6/13/16
#       --Continued removing log_dn as it was causing problems under SGE.
#    0.52 John Calley 6/9/16
#       --Attempted to provide for a target taxon of NONE and make that the
#       default when one is not defined in the config file. Should help with
#       cases when we are aligning to the 'wrong' genome (ie, woodchuck
#       against human, mouse, squirrel, or marmot).
#    0.51 John Calley 6/8/16
#       --To support SGE bridge
#           Every JOB must have a DIR
#           Every JOB must define job_name
#       --Removed no longer needed log files
#       --Added reminder to run sub_edit if appropriate
#    0.50 John Calley 11/10/15
#       --We are having lots of problems with node specific file access
#       problems so I added hostname to all file IO die statements.
#    0.49 John Calley 11/9/15
#       --Fixed a problem with splitting up megablast input when megablast
#       fails. This whole piece (from 5/29/14) clearly had never been tested.
#       It was very screwed up. Now fixed.
#    0.48 John Calley 9/3/15
#       --Fixed a problem where an assay ID containing a '.' would be trucated
#       at the '.' in final_id_report.
#    0.47 John Calley 8/7/15
#       --Changed some confusing wording in prep_usage.
#    0.46 John Calley 6/29/15
#       --Switched to using standard dagman variable JOB instead of custom
#       variable. Needed for SGE bridge.
#    0.45 John Calley 3/17/15
#       --Switched to megablast_bin from raw megablast depending on path.
#    0.44 John Calley 2/19/15
#       --Moved transport.pm to ../lib
#    0.43 John Calley 12/28/14
#       --Got rid of local copies of general_copy routines and imported them
#       from transport.
#    0.42 John Calley 8/20/14
#       --There was a remaining hard-coded 'samtools' call. Switched to
#       $sam_bin.
#    0.41 John Calley 7/13/14
#      --I was getting error messages for undefined batch with -R 0 that were
#        poluting stderr. Fixed this.
#    0.40 John Calley 5/29/14
#      --Added ad coc recovery from very rare megablast failures (split into
#      $blast_split hunks and do these individually).
#    0.39 John Calley 5/22/14
#      --Changed lock timeout to 6 hours (from one day) for database sync
#      --Changed so that details files are always gzipped.
#      --Added readable taxon to org details.
#    0.38 John Calley 3/28/14
#      --Fixed another division by 0 issue with no data.
#    0.37 John Calley 2/28/14
#      --We had a division by zero when calculating percentages in the face of
#      no data. Fixed this.
#    0.36 John Calley 1/13/14
#      --Discovered that we lost the ProminentTaxa results from organism
#      counting. Changed 'counts' key in the tree counts to 'unique_counts'
#      for more paralleleism with 'total_counts'. This and other
#      clarifications eventually led to fixing the problem.
#    0.35 John Calley 1/10/14
#      --fixed a warning that was spewing tons of output for org_fin stderr
#      --We were doing some cleanup even with -K -1. I think I fixed this.
#    0.34 John Calley 12/17/13
#      --Turned out the problem below wasn't so long standing after all. It
#      was introduced as part of allowing fasta input (for mirseq). My fix
#      below broke mirseq. Now fixed correctly.
#      --Hadn't printed out the totals for SummaryTaxa in final_org. Fixed
#      this.
#      --Had two columns in the organism report with the same name. fixed
#      this.
#    0.33 John Calley 12/16/13
#      --Fixed a long standing problem that was leading fq_fetch to only
#      retrieve half as many sequences as it was supposed to. The rest were
#      quality scores masquerading as sequences. Bam_fetch is unaffected.
#      --Decided that for mirSeq we always want both the unique and the total
#      counts for everything except the homopolymer, where only the total make
#      sense (for mirseq). Removed the read_name_multiply mechanism from org
#      and id counting and propagated both unique and total counts for all of
#      these. Left the read_name_multiply mechanism in place for homopolymers.
#    0.32 John Calley 12/13/13
#      --Added Percent column to final_id_report and poly_report based on the
#        fetch_sum statistics. Added -u argument to control whether we use the
#        UniqueRetrieved or the TotalRetrieved as the denominator.
#        Note that I am not doing this for the OrganismRead report because it
#        already reports a percentage based on the total number of
#        classifiable reads.
#    0.31 John Calley 12/12/13
#      --Fetch_sum submit file was missing -c and -C arguments. Fixed.
#    0.30 John Calley 12/10/13
#      --Realized that I need the read_name_multiply mechanism for all the
#      reports, not just homopolymer. Also realized that this means that I no
#      longer know the total number of input reads (since it depends on the
#      multiplier) so I need to modify the count results so that they have a
#      number of input reads. Might as well add a percentage while we're at
#      it.
#         *fq_fetch and bam_fetch now write out a .stats file that records the
#          total and unique counts for every batch
#         *Added -n to org_sum and count_blast_matches tasks
#         *Added fetch_sum task to consolidate all the fetch stats into a
#         single result file.
#    0.29 John Calley 12/10/13
#      --Added support for multiplying homopolymer read counts by multiplier
#      encoded in the read name (for mirSeq).
#      --Realized that separating 'final_jobs' from 'all_jobs' to schedule
#      cleanup was a bad idea. We shouldn't cleanup until all_jobs are
#      finished.
#    0.28 John Calley 11/26/13
#      --Added min_taxon_id to the config file and as the -h argument to
#      org_sum to minimize 'noise' taxon identifications.
#    0.27 John Calley 11/25/13
#      --Commented out printing of polymer 'N' 0 because it didn't make any
#      sense and we were getting homopolymer 'details' files with only this
#      content.
#      --Attempted to add title line to homopolymer details file which was
#      clearly missing.
#      --Added starting from fasta files (via -F) for mirSeq inputs. We do
#      this by adding request_fa_reads to the config file and overloading
#      fq_fetch to also handle fa_fetch.
#    0.26 John Calley 5/3/13
#      --rsync in general_shared_copy was creating directories with only owner
#      write access which caused problems with other users.
#    0.25 John Calley 4/24/13
#      --We had left over 'lock' files (see reserve_copy) from ancient
#      problems and were never deleting them. Fixed this.
#    0.24 John Calley 4/15/13
#      --It turns out that 'clean_if_empty' causes problems when this script
#      is executed as part of a larger dag (via SPLICE). The problem is that
#      even though this DAG has finished correctly, dagman checks to see that
#      all of its log dirs are not on NFS if we need to re-execute ANY part of
#      the rest of the super-dag. Since we;ve finished this dag and done our
#      cleanup, these tests fail. I'd call this a dagman bug, but to
#      accomodate it, we add -K -1 to mean don't do any cleanup at all. This
#      will be the responsibility of the super-dag.
#    0.23 John Calley 4/13/13
#      --There is clearly a problem with the local database copy. This has
#      been recently made much more problematic because of the new enforcement
#      of /node/scratch deletion policies which are causing the ref_data
#      databases to be frequently deleted. Added --no-t to the rsync command
#      to NOT preserve original time stamps to make these deletions happen
#      less frequently.
#      --The ref_data directory was being created w/out write access for other
#      users which means that Adam and I were stomping on each other. Fixed
#      this.
#    0.22 John Calley and Adam West 4/11/13
#      --Fixed (we hope) problem with shared ref_data mechanism in a
#      multi-user environment. Previously if created by one user it was
#      accessible only by that user. Used sysopen with explicit permissions
#      to avoid this.
#    0.21 John Calley 4/5/13
#      --Added clean_if_empty mechanism to delete empty stdout/err files on
#      completion.
#    0.20 John Calley 4/1/13
#       --Don't require exceeding 1% for viral hit analyis (same reasons as
#       below).
#    0.19 John Calley 3/29/13
#       --Our hit based counting was not working for viruses. The issue is
#       that we combine overlapping alignments into a single alignment. For a
#       virus, with a tiny genome, we easily end up with a single alignment
#       covering the entire genome, so the virus gets a hit based count of 1
#       which misses the point. Attempting to deal with this in two ways:
#          1) We now count an alignment that is longer than the read length
#          based on how many read lengths it takes to cover it.
#          2) We report the maximum length of an alignment we found against a
#          taxon.
#        I don't think either of these will make any difference for larger
#        genomes but hopefully will help for viruses.
#        --To support the above added -l to org_report and added read_length
#        to the config file (defaulting to 100).
#        --Fixed what I believe was a bug in hit based counting. I was only
#        incrementing the count based on the number of hit ids, not on the
#        number of alignments against a hit id. I was going to a lot of
#        trouble to identify all the unique alignments against a hit and then
#        ignoring this.
#    0.18 John Calley 3/20/13
#       --Identified a rare deadlock condition in reserve_copy. Attempted to
#       fix it by limiting the number of times we'll keep trying.
#    0.17 John Calley 3/19/13
#       --Made having no org_reports to merge be non-fatal because I just had
#       this happen with a really crappy set of sequences which then resulted
#       in the whole process failing.
#    0.16 John Calley 3/15/13
#       --Added -q to suppress the 'Type the following to run the job'
#       message. We don't want it when we're automatically generating this.
#    0.15 John Calley 2/8/13
#       --Added read_details reporting. I think in the end we will probably
#       want to report off of this and remove the individual counting reports,
#       but for the moment we will keep them all.
#       --The above functionality renders the old -K argument to org_sum (keep reads) redundant,
#       so I removed it.
#    0.14 John Calley 2/6/13
#       --Was calling megablast with -F 0/1 when it should have been -F F/T.
#       This was silently NOT filtering. Fixed this.
#       --Implemented -S for bam_fetch and fq_fetch but did not call it from
#       prep. Fixed this.
#       --Shredded homopolymer reports (per Adam)
#       --Added min, median, and max seq length for each
#       homopolymer record.
#       --We were allowing a single query to count every one of its hits for
#         id_blast.  Switched to counting just a single top hit per query.
#    0.13 John Calley 2/1/13
#       --Switched final report format to Adam's 'shredded' form.
#    0.12 John Calley 1/30/13
#       --Instead of just counting 'Hits' for the id_blast we're now reporting
#       the identities so that we can, I hope, produce more informative
#       results.
#    0.11 John Calley 1/25/13
#       --Made it a fatal error for there to be no fastq file to sample.
#       Surprisingly, this only errored out much much later.
#       --Split the old fetch into two pieces. fq_fetch and bam_fetch since
#       these are such fundamentally different things. Also took this
#       opportunity to get rid of the old bam_fetch helper script and move
#       this code internally.
#       --Implemented homopolymer reporting from fq and bam fetch
#    0.10 John Calley 1/23/13
#       --If we get too many taxa assigned to a query (>
#       $max_informative_taxa) we just discard the information from that query
#       as unlikely to be helpful. This is the config file parameter max_hits.
#       --We were ignoring the filter parameter (megablast -F). Fixed this.
#    0.09 John Calley 1/16/13
#       --We need to deal with the situation where we have one wierd sequence
#       that we see a lot that happens to hit some wierd organism by chance.
#       We've had this happen when an adaptor sequence that we had tons of
#       reads for (with a few errors, of various lengths, etc), happened to
#       hit a single sequence in a Tasmanian devil. So, by number of reads it
#       looked like we had a lot of Tas contamination. Actually, however, we
#       had a single chance (??) alignment that we were just seeing a lot of
#       times. To help us recognize this, we retain the subject id and the
#       alignment coordinates for all of our hits and offer counts based on
#       this as well as read based counts. If both are high we have
#       heterologous organism contamination. If only the read count is high we
#       probably have an artifact like this.
#         Implemented by adding required -O argument to org_sum.
#       --Second issue: We had a sample that had a lot of polyA and polyT.
#       This meant that poor megablast ran forever totting up all the possible
#       alignments. We could fix this by removing '-F 0' but I've had too many
#       other problems with that to like this solution. Also, it is useful
#       information that we have these polyAT sequences and we want to report
#       this. So what we do here is the following:
#            Recognize all sequences that are 10%, 25%, 50%, 75%, 100%
#            polyA,T,C,G and count them for a homopolymer report. At the same
#            time, strip any sequences more than 25% homopolymer from the
#            query set.
#    0.08 John Calley 1/15/13
#       --Made it not an error to try to blast with an empty input file. This
#       happens when we try for a 100% 'sample' and some inputs aren't as big
#       as others.
#    0.07 John Calley 12/19/12
#      --Added -R2 to handle older Illumina names
#    0.06 John Calley 12/18/12
#       --I wasn't correctly getting the 'target' parameter in the config file
#         into the -t argument for final_org. Things were working because we
#         were only trying the default (human). I believe that this is fixed.
#       --Added -t (target) parameter to org_sum so that when we have a choice
#       of equivalent matches and one is the target organism we pick it.
#    0.05 John Calley 12/5/12
#       --Added ability to summarize by readname based sequencing run
#       (machine, flowcell, lane, etc). Via -R parameter. This is set
#       explicitly to prep, org_sum, and count_blast_matches.
#       --Fixed a counting bug. 'Other' was going into organelle ('org')
#       rather than taxon counts. Too many meanings for 'org'.
#    0.04 John Calley 11/20/12
#       --Moved summary_taxa and just_names into contam_setup.cfg
#       --Added support for rrna report with taxon, organelle, and rRNA type
#       summarization.
#       --Made the contam_cfg file be required for everything, just the way
#       the hpc_config file is. Note that we can get rid of quite a few now
#       un-needed parameters at some point.
#    0.03 John Calley 11/12/12
#       --Adding id_blast
#       --added @final_jobs mechanism to add proper dependencies for cleanup
#       --moved all submit file creation out of loops.
#    0.02 John Calley 11/7/12
#       --A bunch of minor fixes.
#    0.01 John Calley 10/26/12-11/5/12
#     --Hacked out of run_gsnap.pl v 0.11 (for cloud based stuff, etc)
#      run_org_blast_survey.pl v 0.12 (for the organism contamination stuff)
#     --Many enhancements compared to run_org_blast_survey and the related
#     rRNA and RNA scripts including: cloud usage, combined ability to run
#     multiple contamination tests, better final reporting, etc.
#     --Removed 'readable taxonomy' strings from intermediate results. They
#     are no longer being used and just take up space.
#      --Moved auto_sum_orgs from an external helper script into this script.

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
use Fcntl;
use FindBin;
use lib "$FindBin::Bin/../lib";
#use transport qw(general_copy general_shared_copy);

my $root_taxid         = 1;
my $other_seqs_taxid   = 28384;
my $unclassified_taxid = 12908;
my $virus_taxid        = 10239;

my $min_homo_polymer_length =
  5;    #Never report on a homopolymer shorter than this
my $min_homo_polymer_prop =
  .3;    #Min when reporting homopolymers proportion of sequence length

#Note length proportion is always reported at .1 resolution (.3, .4,.5, etc)
my $min_homo_polymer_report_length =
  10;    #Min when reporting based on absolute length
my $homo_polymer_report_bins = 10;    #Report lengths in bins of this size

my $low_bq_chars = '[!-4]';    #This is quality 0-19 for a 33 (sanger) offset
my $not_low_bq_chars = '[^!-4]';    #Opposite of above

my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;

my $def_max_informative_taxa = 5;

my $blast_split = 100;

my $host = `hostname`;
chomp $host;

our (
    $opt_o, $opt_T, $opt_l, $opt_p, $opt_K, $opt_r, $opt_e, $opt_n,
    $opt_d, $opt_u, $opt_m, $opt_C, $opt_P, $opt_c, $opt_b, $opt_f,
    $opt_N, $opt_w, $opt_i, $opt_t, $opt_x, $opt_s, $opt_R, $opt_O,
    $opt_S, $opt_D, $opt_q, $opt_F, $opt_h,
);

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o dn -c cfg -C cfg -N dn  [-w dn] [-l dn] [-F fn] [-f fn] [-b fn] [-P #] [-K #]
     -o dn    Directory which will contain all the final reports.
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc.
     -C cfg   Required contam_setup config file.
              contam_cfg contains settings that specify the tests to be done
              and how to do them.
     -R #     Old method of separating data by assay. No longer used. Input data should
              always be at the assay level.
     [-f fn]  File mapping sample names to fastQ files. Required if the
              contam_cfg file specifies using fastq file input.
              If there are multiple fastq files for a single sample (in
              additional columns) only the first one will be used.
     [-b fn]  File mapping sample names to bam files. Required if the
              contam_cfg file specifies using bam file input.
              If there are multiple bam files for a single sample (in
              additional columns) only the first one will be used.
     [-F fn]  File mapping sample names to fastA files. Required if the
              contam_cfg file specifies using fasta file input.
              If there are multiple fasta files for a single sample (in
              additional columns) only the first one will be used.
              NOTE: Fasta file MUST have only a single line of sequence. All
              entries are assumed to have two lines total, a name line and a
              sequence line.
              NOTE: If fasta files are not specified here, they will be assumed to be in the -f
              file. 
     -N dn    Path to location where dagman/condor files will be placed. End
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
          in DAG.
     [-q]    Quiet. do not print the final message telling us how to submit
             the job to dagman.
END_USAGE

my $fq_fetch_usage = <<"END_USAGE";
$0 -T fetch  -c cfg -o pref -n # -m # [-F 1] [-O f] [-D fn] [-S #] fq_fn
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc.
     -C cfg   Required contam_setup config file.
     -o nm    Prefix for the fetched fasta files (will have numeric
              extensions).
     [-F 1]   Input files are actually fasta, not fastq.
     [-O fn]  Output file for optional homopolymer report. If this is
              provided, reads with 30%, 40%..100% homopolymer content will
              be counted in the results.
     [-D fn]  Output file for read_details report.
     -R #     No longer used. Should be removed from calling code.
     [-S #]   Suppress reads with homopolymer content greater than #.
                Ex. -S .5   #suppress any reads that are > 50% any single
                            #homopolymer.

     -n #     Number of reads to pull from each input FQ file.
     -m #     Number of sets to split each data set into. That is, if we
              pick 50K reads from each fq and -m is 50, each set will have
              1000 reads.

     Fetch a  set of reads from the indicated fq file.  Currently we are just
     picking the first N reads. This is probably OK if they are all from the
     same batch (flowcell, lane, etc) but is not good if the reads are from
     multiple batches. Need to do something about this.

     Both in and out may be S3 addressed or may be local file system
     addresses. 

     Some options for homopolymer processing can only be set in the -C config
     file.
END_USAGE

my $bam_fetch_usage = <<"END_USAGE";
$0 -T fetch  -c cfg -o pref -n # -m # [-O f] [-D fn] [-S #] bam_fn
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc.
     -C cfg   Required contam_setup config file.
     -o nm    Prefix for the fetched fasta files (will have numeric
              extensions).
     [-O fn]  Output file for optional homopolymer report. If this is
              provided, reads with 30%, 40%..100% homopolymer content will
              be counted in the results.
     [-D fn]  Output file for read_details report.
     -R #     No longer used. Should be removed from calling code.
     [-S #]   Suppress reads with homopolymer content greater than #.
                Ex. -S .5   #suppress any reads that are > 50% any single
                            #homopolymer.
     -n #     Number of reads to pull from each input BAM file.
     -m #     Number of sets to split each data set into. That is, if we
              pick 50K reads from each BAM and -m is 50, each set will have
              1000 reads.

     Fetch a single set of unmapped reads from the indicated BAM file. 
     Only the first of each set of paired reads will be fetched.
     Unmapped requires:
         -f 4
         chr is '*'  
         No hm, or mm tags on the read.
       --This set of requirements is a bit specific to the BGI exomes project.
         We want only chr '*' because unmapped reads that are placed on other
         chromosomes are there because their pair mapped nearby, so this is
         highly likely to be unmapped for reasons of poor sequence quality.
         The hm mm tags are to try to get reads that did not map either to
        human or to mouse in Xenograft samples.

     Both in and out may be S3 addressed or may be local file system
     addresses. 

     Some options for homopolymer processing can only be set in the -C config
     file.
END_USAGE

my $fetch_sum_usage = <<"END_USAGE";
$0 -T fetch_sum -o fn -c cfg  dn
    -o fn      Output file for the fetch statistics

    dn         Directory containing the results of bam_fetch or fq_fetch
               Will have a directory for each sample which will contain a
               stats file. Results will be combined into a single result file.
END_USAGE

my $blast_usage = <<"END_USAGE";
$0 -T blast -o fn -c cfg -e eval [-w #] -n # -d db -t # fastfn
  -c cfg   Required HPC environment config file. Customized for Amazon
           cloud or brainiac, etc.
  -C cfg   Required contam_setup config file.
  -n #      Number of equivalent (same evalue) top hits to evaluate.
  -e eval   Max evalue for a hit to be evaluated.
  [-w #]    Specify the BLAST word-size. Needed for short sequence comparisons
  -f [01]   Low complexity filter queries. Defaults to 0 (no filtering).
  -t #      Number of minutes to allow for local database transfer before
            giving up.
  -d db     Database to Blast against

   BLAST (with megablast) against the indicated database.
   Retain up to # hits with an evalue <eval>. Results are in -m 8
   tabular form.

   We will attempt to make a local copy of the db before blasting. If
   unsuccessful (and db is file system mounted) we will blast remotely.

   Output, db, and input sequences may be S3 addressed.
END_USAGE

my $org_sum_usage = <<"END_USAGE";
$0 -T org_sum -o fn -O fn -D fn -c cfg [-r str] [-m #] [-h #] -p path.cdb -i gi2tax.cdb fn
   -o fn    Required result file. Taxon counts by reads.
   -O fn    Required result file. Taxon counts by hit alignments.
   -D fn    Required result file. Read details file.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.
   -p fn    Path to a cdb index mapping taxon ids into paths from the root of
            the TaxonDB tree. Required. Currently must be filesystem
            addressable.
   -i fn    Path to a cdb index sequences IDs into taxon ids.
            Required. Currently must be filesystem addressable.
   [-m #]   If a query has > this number of equivalent taxa derived from the
            top equivalent hits, discard it as uninformative. Default is
            $def_max_informative_taxa.
   [-h #]   If a taxon has fewer identifying queries than this, discard it as
            noise. Default is 2.
   [-t #]   This is the target (expected) taxon id. When we have multiple
            perfect matches to sequences from different organisms and one is
            the target organism we will prefer this (overrides -r method).
            You may wish to use:
                9606   -human
                10116  -rat
                10090  -mouse
                10029  -CHO
                9541   -M. fascicularis (cynomolgus monkey)
   -R #     No longer used. Should be removed from calling code.
   [-r str] Reconcile equivalent matches by picking either the least common 
            ancestor or picking one at random. Surprisingly, picking one at
            random appears to perform better overall due to being less
            vulnerable to losing information due to misclassified sequences.
            Values are:
               lca or random
            Note: We report both of these for in the read_details file.

   Lookup all hit organisms in the input blast (-m8) result file. Retain the
   highest shared taxon category if a given query has more than one equivalent
   hit. The output file will be a set of taxonomy strings and a count of the
   number of times they have been seen. There will be one count per successful
   BLAST hit (where the taxonomy could be looked up).

   If -K is specified, there will also be a file called 
   \${fn}.sample_reads reporting the reads (by id) assigned to specific 
   organisms.

   Files may be addressed via S3. 
END_USAGE

my $org_report_usage = <<"END_USAGE";
$0  org_report -o fn -O fn -D fn -c cfg [-l #] org_dn
   -o fn    Required file for the 'by_read' counts.
   -O fn    Required file for the 'by_hit' counts.
   -D fn    Required file for the read details.
   [-l #]     Optional read length. If given will be used to increase hit base
            counts when hit alignments are longer than the read length.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.

   Merge a set of org_sum reports from the indicated directory into a 
   single report for the input sample.

   Assumes that we will have three classes of reports in this directory:
        org_by_read.*        --Reports number of reads that identify each
                               taxon.
        org_by_hit.*         --Reports the number of distinct alignments that
                               identify each taxon.

END_USAGE

my $def_org_pct_cutoff = 1;

my $final_org_usage = <<"END_USAGE";
$0  final_org -o fn -O fn -D fn -c cfg -C cfg -s sel [-x #] [-t #] in_rd_fn in_hit_fn
   -o fn    Required. Final report file for read based counts.
   -O fn    Required. Final report file for hit based counts.
   -D fn    Required. Final report file for read details. This file will be
            gzipped. Please name appropriately.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.
   -s sel   Tag in -C cfg file to identify this report. We use this to grab
            the summary_taxa, the taxon_db stuff and ultimately should be 
            grabbing other stuff this way (like target, etc).
   [-x #]   Reporting cutoff percentage. We will report on all taxa that
            generate this percentage of counts or higher.
            The default is $def_org_pct_cutoff.
            Note that we do not enforce this for one special case. In hit
            analysis of viral genomes we often will get only one hit alignment
            because viral genomes are so small.
   [-t #]   This is the target (expected) taxon id. We will always report
            the total counts for this organism and for other than this
            organism. The default is 9606 (human).
            You may also wish to use:
                10116  -rat
                10090  -mouse
                10029  -CHO
                9541   -M. fascicularis (cynomolgus monkey)

in_rd_fn is a file containing pathnames of final_organism_read_counts files for all samples.
in_hit_fn is a file containing pathnames of final_organism_hit_counts files for all samples.
We will infer the sample name from the directory containing each file
Ex. 'results/*/final_organism_read_counts.txt'
Sample name is the '*'. 

END_USAGE

my $count_blast_matches_usage = <<"END_USAGE";
$0  count_blast_matches -o fn -D dn -S str -c cfg -C cfg -s sel in_dn
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.
   -s sel   Tag in -C cfg file to identify this report. 
   -o fn    Output file.
   -D fn    Read details output file.
  -S str    String containing identity criteria
            One or more semi-colon delimited criteria. Multiple
            criteria are OR-ed.
              ABSLEN=<len>,<pid>     <len> # of nucleotides, <pid> percent id
                                     NOTE: Based on BLAST HSP, length and pct id
              OVERLAP=<len>,<pid>    As above, but when end of one sequence 
                                     overlaps with beginning of the other
              SHORTEST=<plen>,<pid>  <plen> is the percent length of the shortest 
                                     of the query or subject sequences
             Example:
              ABSLEN=30,99;OVERLAP=20,95;SHORTEST=90,99
             Declare a match if the HSP is >=30bp and the PID is >=99% OR
             The two alignment covers the end of one sequence and the beginning of the other
             and is >= 20bp and the PID is >=95%  OR
             the alignment covers >= 90% of the length of the shorter sequence and the PID is >=99%

             NOTE: all of these are based on the HSP alignment. So, it is possible for a
             longer alignment which does not meet the identity criteria to contain a 
             shorter stretch which does meet the criteria.
   -R #     No longer used. Should be removed from calling code.

   Merge all the BLAST reports in the indicated directory (in_dn).
   Record a match for every query with a hit of >=-p % identity over length -l. 
   Note that -l and -p interpretation is simplistic. Single HSP must meet both
   criteria. Would be nice to do better...

   Currently there are two possible reports:
      -The default is a single integer that reports the total number of queries with at
       least one hit that meets the criteria.
      -rrna report summarizes hits at the summary_taxon level, by organelle,
       and by rRNA species
END_USAGE

my $final_id_report_usage = <<"END_USAGE";
$0  final_id_report -o fn -D dn -s fn -c cfg -C cfg in_fn det_fn
   -o fn    Output file.
   -D fn    Output file for read details. Will be gzipped. Please name
            appropriately.
   -s fn    Fetch stats file that tells us how many sequences were tested for
            each batch and sample.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.

in_fn is a file containing pathnames of count_blast_matches files for all
samples.

det_fn is a file containing pathnames of read_details files for all
samples.

Combine these into a single file with a line for each sample.

END_USAGE

my $poly_report_usage = <<"END_USAGE";
$0  poly_report -o fn -D fn -s fn [-u] -c cfg -C cfg in_dn
   -o fn    Output file.
   -D fn    Output file for read details. Will be gzipped. Please name
            appropriately.
   -s fn    Fetch stats file that tells us how many sequences were tested for
            each batch and sample.
   [-u]     Use the TotalRetrievedSequences column from fetch_stats file. The
            default is to use the UniqueRetrievedSequences column. This is
            important for mirSeq data where one unique sequence may represent
            millions of input reads.
   -c cfg   Required HPC environment config file. Customized for Amazon
            cloud or brainiac, etc.
   -C cfg   Required contam_setup config file.

in_dn is a directory containing a polymer report for each sample. The file
names will be reported as the sample names.

Generate a single report with data for all samples.
END_USAGE

my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create an dagman task to accomplish the entire workflow.
    bam_fetch        --Fetch a set of unmapped reads from input bam file.
    fq_fetch         --Fetch a set of reads from input fastq file (ro fasta).
    fetch_sum        --Report on all the fetched sequence counts.
    blast            --BLAST a set of reads against the appropriate database.
    org_sum          --Look up organisms associated with BLAST hits against org
                       database and report results.
    org_report       --Combine org_sum reports into a single report file for an
                       input sample.
    final_org        --Report interesting organism content across all samples.
    count_blast_matches    --Generate a summary report of matches meeting basic identity
                       criteria.
    final_id_report  --Report id_blast matches across all samples.
    poly_report      --Combine homopolymer reports generated during fetch jobs
                       into final report 

For detail on an individual subtask: 
 $0 -T <task>

END_USAGE

if (!getopts('qc:o:O:D:T:l:p:i:t:K:r:e:n:d:um:x:f:b:F:C:P:N:w:x:s:R:S:h:')) {
    die $usage;
}
if (defined $opt_R) {
    warn "-R should no longer be used. All input should be assay level.\n";
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}

my $num_read_fn = scalar @ARGV;

if ($opt_T eq 'prep') {
    if (   !defined $opt_o
        or !defined $opt_C
        or !defined $opt_c)
    {
        die "$prep_usage\n\nFor -T prep, -o, and -c are required.\n";
    }
}
elsif ($opt_T eq 'bam_fetch') {
    if (   !$opt_o
        or !defined $opt_n
        or !defined $opt_m
        or $#ARGV != 0)
    {
        die
          "$bam_fetch_usage\n\nFor -T bam_fetch, -o, -n, -m are required.\n";
    }
}
elsif ($opt_T eq 'fq_fetch') {
    if (   !$opt_o
        or !defined $opt_n
        or !defined $opt_m
        or $#ARGV != 0)
    {
        die "$fq_fetch_usage\n\nFor -T fq_fetch, -o, -n, -m are required.\n";
    }
}
elsif ($opt_T eq 'fetch_sum') {
    if (  !$opt_o
        or $#ARGV != 0)
    {
        die
"$fetch_sum_usage\n\nFor -T fetch_sum, -o and a single directory argument are required.\n";
    }
}
elsif ($opt_T eq 'poly_report') {

    #$0  poly_report -o fn -D fn -c cfg -C cfg in_dn
    if (!$opt_o or !$opt_D or !$opt_s or $#ARGV != 0) {
        die
"$poly_report_usage\n\nFor -T poly_report, -o, -D, -s, and a single directory name are both required.\n";
    }
}
elsif ($opt_T eq 'blast') {
    if (!$opt_o or !$opt_d) {
        die "$blast_usage\n\nFor -T blast, -o, and -d are both required.\n";
    }
}
elsif ($opt_T eq 'org_sum') {

    #$0 -T org_sum -o fn -O fn -D fn -c cfg [-r]  [-t #] [-K #] fn
    if (!$opt_o or !$opt_O or !$opt_D or !$opt_p or !$opt_i or $#ARGV != 0) {
        die
"$org_sum_usage\n\nFor -T org_sum, -o, -O, -p, -i and one filename are required.\n";
    }
}
elsif ($opt_T eq 'org_report') {

    #$0  org_report -o fn -O fn -D fn -c cfg org_dn
    if (!$opt_o or !$opt_O or !$opt_D or $#ARGV != 0) {
        die
"$org_report_usage\n\nFor -T org_report, -o, -O, and a directory containing a set of "
          . "org_sum files is required.\n";
    }
}
elsif ($opt_T eq 'final_org') {

    #$0  final_org -o fn -O fn -D fn -c cfg -C cfg [-x #] [-t #] in_glob
    if (   !$opt_o
        or !$opt_O
        or !$opt_D
        or !$opt_C
        or !$opt_D
        or !$opt_s
        or $#ARGV != 2)
    {
        die
"$final_org_usage\n\nFor -T final_org, -s, -o, -O, -D and three input files are required.\n";
    }
}
elsif ($opt_T eq 'count_blast_matches') {

    #$0  count_blast_matches -o fn -D fn -c cfg -S str 'blast_glob'
    if (!$opt_o or !$opt_D or !$opt_S or $#ARGV != 0) {
        die
"$count_blast_matches_usage\n\nFor -T count_blast_matches, -o, -S and an input file glob are required.\n";
    }
}
elsif ($opt_T eq 'final_id_report') {

    #$0  final_id_report -o fn -D fn -s fn [-u] -c cfg in_fn det_fn
    if (   !$opt_o
        or !$opt_D
        or !$opt_s
        or $#ARGV != 1)
    {
        die
"$final_id_report_usage\n\nFor -T final_id_report, -o, -s, -D, and two input files are required.\n";
    }
}
else {
    die "$usage\n\nExpected -T to be one of: prep, fetch, blast, org_sum, "
      . "org_report, final_org, or count_blast_matches. "
      . "Got $opt_T\n";
}

my $cur_priority = $opt_P || 0;

if (!$opt_c) {
    die "$usage\n\n-c is always required.\n";
}
if (!$opt_C) {
    die "$usage\n\n-C is always required.\n";
}

my $local_cfg;
#if ($opt_c =~ m/^S3:/i) {
#    my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
#    close $tmp_fh;
#    general_copy($opt_c, $tmp_fn);
#    $local_cfg = $tmp_fn;
#}
#else {
#    $opt_c     = abs_path($opt_c);
#    $local_cfg = $opt_c;
#}

$local_cfg = $opt_c;
read_config($local_cfg, my %config);

my $local_dn  = $config{Global}{local_dn};
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR};
$opt_l ||= $config{Global}{log_dn};
my $sam_bin       = $config{Global}{sam_bin};
my $blastn_bin    = $config{Global}{blastplus_blastn_bin};
#if (!$blastn_bin or !-s $blastn_bin) {
#    die "No access to binary for new blast which is now required\nStopped";
#}
#my $sandbox_bin = $config{Global}{sandbox_bin} || '';
my $s3cmd_bin   = $config{Global}{s3cmd_bin};
my $s3cmd_cfg   = $config{Global}{s3cmd_cfg};

my $local_cont_cfg;
if ($opt_C =~ m/^S3:/i) {
    my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
    close $tmp_fh;
    general_copy($opt_C, $tmp_fn);
    $local_cont_cfg = $tmp_fn;
}
else {
    $opt_C          = abs_path($opt_C);
    $local_cont_cfg = $opt_C;
}
read_config($local_cont_cfg, my %c_config);

if ($opt_T eq 'prep') {

# prep  -c cfg -N dn [-w dn] [-l dn] [-f fn] [-b fn] [-P #] [-K #] -C contam_cfg

    my ($bam_fn, $fq_fn, $fa_fn) = ('', '', '');
    if ($opt_b) {
        $bam_fn = $opt_b;
    }
    if ($opt_f) {
        $fq_fn = $opt_f;
    }
    if ($opt_F) {
        $fa_fn = $opt_F;
    }
    else {
        $fa_fn = $opt_f;
    }
    if (!$opt_b and !$opt_f and !$opt_F) {
        die
          "$prep_usage\nEither -F, -b or -f (or both -f and -b) required.\n";
    }
    if ($opt_f and $opt_F) {
        die "$prep_usage\nOnly one of -F and -f can be used.\n";
    }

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
    my $local_fq_fn;
    if ($fq_fn =~ m/^S3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
        close $tmp_fh;
        general_copy($fq_fn, $tmp_fn);
        $local_fq_fn = $tmp_fn;
    }
    else {
        $local_fq_fn = abs_path($fq_fn);
    }

    my $local_fa_fn;
    if ($fa_fn) {
        if ($fa_fn =~ m/^S3:/i) {
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1);
            close $tmp_fh;
            general_copy($fa_fn, $tmp_fn);
            $local_fa_fn = $tmp_fn;
        }
        else {
            $local_fa_fn = abs_path($fa_fn);
        }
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
        $log_dn = "$opt_l/$job_nm";
    }
    else {
        $log_dn = $work_dn;
    }
    mkpath($log_dn);

#For pristine we can just delete both of these directories (which may be identical)
    $to_clean{pristine}{$work_dn}      = 1;
    $to_clean{pristine}{$data_work_dn} = 1;

    my $num_tasks = $c_config{General}{num_tasks};
    if (!$num_tasks) {
        die "No num_tasks declared in the contam_cfg file. Stopped";
    }
    my $num_fq_reads  = $c_config{Reads}{request_fq_reads}       || 0;
    my $num_fa_reads  = $c_config{Reads}{request_fa_reads}       || 0;
    my $num_bam_reads = $c_config{Reads}{request_unmapped_reads} || 0;
    my $read_length   = $c_config{Reads}{read_length}            || 100;
    if (!$num_fq_reads and !$num_bam_reads and !$num_fa_reads) {
        die "Either request_fq reads or request_bam_reads (or both) must be "
          . "declared in the contam_cfg file. Stopped";
    }
    if ($num_fq_reads and !$fq_fn) {
        die
"request_fq_reads set but no fastq files specified with -f. Stopped";
    }
    if ($num_fa_reads and !$fa_fn) {
        die
"request_fa_reads set but no fasta files specified with -F. Stopped";
    }
    if ($num_bam_reads and !$opt_b) {
        die
          "request_bam_reads set but no bam files specified with -b. Stopped";
    }

    my @org_blast_types;
    my @id_blast_types;
    foreach my $tag (keys %c_config) {
        if ($tag =~ m/^blast_org:/) {
            push @org_blast_types, $tag;
        }
        elsif ($tag =~ m/^blast_id:/) {
            push @id_blast_types, $tag;
        }
    }

    #   Create the DAG file
    my $dag_fn = "$work_dn/${job_nm}.dag";
    open my $dfh, '>', $dag_fn
      or die "Unable to open file $dag_fn for writing ($!) on $host. Stopped";

    my @polymer_dn;    #can have one for fq and one for bam

    #First set up any sequence fetches we need. These will be shared by all
    #the BLASTs

    #Both fq and bam fetch share a single submit file for the fetch_sum task

    my $io_fetch_sum_dn = "$work_dn/fetch_sum.dir";
    $to_clean{clean_if_empty}{$io_fetch_sum_dn} = 1;
    mkpath($io_fetch_sum_dn);
    my $log_fetch_sum_dn = "$work_dn/fetch_sum.dir";
    mkpath($log_fetch_sum_dn);
    my $fetch_sum_sub_fn = "$work_dn/fetch_sum.submit";
    open my $ftch_sum_fh, '>', $fetch_sum_sub_fn
      or die
"Unable to open file $fetch_sum_sub_fn for writing ($!) on $host. Stopped";

    print {$ftch_sum_fh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_fetch_sum_dn/error.\$(job_name)
output    =  $io_fetch_sum_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{fetch_sum_submit}
arguments = -T fetch_sum -o \$(ofn)  -c $opt_c -C $opt_C \$(in_dn)
queue
END_SUBMIT
    close $ftch_sum_fh;

    my @all_jobs;
    my %smpl2fq_job;
    my $fetch_stats_fn = "$opt_o/fetch_stats.txt";
    if ($num_fq_reads or $num_fa_reads) {

        my $data_fq_fetch_dn = "$data_work_dn/fq_fetch";
        $to_clean{clean}{$data_fq_fetch_dn} = 1;
        mkpath($data_fq_fetch_dn) unless $s3_data_work_dn;
        my $io_fq_fetch_dn = "$work_dn/fq_fetch.dir";
        $to_clean{clean_if_empty}{$io_fq_fetch_dn} = 1;

        mkpath($io_fq_fetch_dn);
        my $log_fq_fetch_dn = "$work_dn/fq_fetch.dir";
        mkpath($log_fq_fetch_dn);
        my $fq_fetch_sub_fn = "$work_dn/fq_fetch.submit";

        my $data_homopolymer_dn = "$data_work_dn/fq_homopolymer";
        push @polymer_dn, $data_homopolymer_dn;
        mkpath($data_homopolymer_dn) unless $s3_data_work_dn;

        my $opt_args = '';
        if ($num_fa_reads) {

            #Set up for reading from fasta, not fastq files
            $opt_args     = '-F 1';
            $num_fq_reads = $num_fa_reads;
            $local_fq_fn  = $local_fa_fn;
        }

        my @all_fetch_jobs;
        open my $fh, '<', $local_fq_fn
          or die
"Unable to open file $local_fq_fn (fq_fn) for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($smpl, $fq1, $fq2) = split(/\t/, $line);
            my $fn = $fq2 || $fq1;             #Pick R2 if available
            my $job_nm = "${smpl}_fq_fetch";
            $job_nm =~ s/\./_/g;
            $smpl2fq_job{$smpl}{job} = $job_nm;
            my $fq_fetch_out = "$data_fq_fetch_dn/$smpl/fasta";
            $smpl2fq_job{$smpl}{fetch_pref} = $fq_fetch_out;
            print {$dfh} "JOB $job_nm $fq_fetch_sub_fn DIR $io_fq_fetch_dn\n";
            print {$dfh}
              "VARS $job_nm in_fn=\"$fn\" out_pref=\"$fq_fetch_out\" "
              . "job_name=\"$job_nm\" poly_out=\"$data_homopolymer_dn/$smpl\" "
              . "poly_details=\"$data_homopolymer_dn/${smpl}_read_details.txt\" "
              . "num_sets=\"$num_tasks\" num_seqs=\"$num_fq_reads\"\n";
            push @all_jobs,       $job_nm;
            push @all_fetch_jobs, $job_nm;

        }
        close $fh;

        my $job_nm = 'fq_fetch_sum';
        print {$dfh} "JOB $job_nm $fetch_sum_sub_fn DIR $io_fetch_sum_dn\n";
        print {$dfh}
          "VARS $job_nm job_name=\"$job_nm\" ofn=\"$fetch_stats_fn\" "
          . "in_dn=\"$data_fq_fetch_dn\"\n";
        foreach my $fetch_job (@all_fetch_jobs) {
            print {$dfh} "PARENT $fetch_job CHILD $job_nm\n";
        }
        push @all_jobs, $job_nm;

        open my $tsfh, '>', $fq_fetch_sub_fn
          or die
"Unable to open file $fq_fetch_sub_fn for writing ($!) on $host. Stopped";

        print {$tsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_fq_fetch_dn/error.\$(job_name)
output    =  $io_fq_fetch_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{fq_fetch_submit}
arguments = -T fq_fetch -o \$(out_pref) $opt_args -S .4 -c $opt_c -O \$(poly_out) -D \$(poly_details) -C $opt_C -m \$(num_sets) -n \$(num_seqs) \$(in_fn)
queue
END_SUBMIT
        close $tsfh;
    }    #generate fq_fetch job

    my %smpl2bam_job;
    if ($num_bam_reads) {

        my $data_bam_fetch_dn = "$data_work_dn/bam_fetch";
        $to_clean{clean}{$data_bam_fetch_dn} = 1;
        mkpath($data_bam_fetch_dn) unless $s3_data_work_dn;
        my $io_bam_fetch_dn = "$work_dn/bam_fetch.dir";
        $to_clean{clean_if_empty}{$io_bam_fetch_dn} = 1;
        mkpath($io_bam_fetch_dn);
        my $log_bam_fetch_dn = "$work_dn/bam_fetch.dir";
        mkpath($log_bam_fetch_dn);
        my $bam_fetch_sub_fn = "$work_dn/bam_fetch.submit";

        my $data_homopolymer_dn = "$data_work_dn/bam_homopolymer";
        push @polymer_dn, $data_homopolymer_dn;
        mkpath($data_homopolymer_dn) unless $s3_data_work_dn;

        open my $fh, '<', $local_bam_fn
          or die
"Unable to open file $local_bam_fn ($bam_fn) for reading ($!) on $host. Stopped";
        my @all_fetch_jobs;
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my ($smpl, $fn) = split(/\t/, $line);
            if (!$smpl or !$fn) {
                die "Expected tab delimit sample name and bam pathname in "
                  . "$bam_fn. Stopped";
            }
            my $job_nm = "${smpl}_bam_fetch";
            $job_nm =~ s/\./_/g;
            $smpl2bam_job{$smpl}{job} = $job_nm;
            my $bam_fetch_out = "$data_bam_fetch_dn/$smpl/fasta";
            $smpl2bam_job{$smpl}{fetch_pref} = $bam_fetch_out;

            print {$dfh}
              "JOB $job_nm $bam_fetch_sub_fn DIR $io_bam_fetch_dn\n";
            print {$dfh}
              "VARS $job_nm in_fn=\"$fn\" out_pref=\"$bam_fetch_out\" "
              . "job_name=\"$job_nm\" poly_out=\"$data_homopolymer_dn/$smpl\" "
              . "poly_details=\"$data_homopolymer_dn/${smpl}_read_details.txt\" "
              . "num_sets=\"$num_tasks\" num_seqs=\"$num_bam_reads\"\n";
            push @all_jobs,       $job_nm;
            push @all_fetch_jobs, $job_nm;

        }
        close $fh;
        my $job_nm = 'bam_fetch_sum';
        print {$dfh} "JOB $job_nm $fetch_sum_sub_fn DIR $io_fetch_sum_dn\n";
        print {$dfh}
          "VARS $job_nm job_name=\"$job_nm\" ofn=\"$fetch_stats_fn\" "
          . "in_dn=\"$data_bam_fetch_dn\"\n";
        foreach my $fetch_job (@all_fetch_jobs) {
            print {$dfh} "PARENT $fetch_job CHILD $job_nm\n";
        }
        push @all_jobs, $job_nm;

        open my $tsfh, '>', $bam_fetch_sub_fn
          or die
"Unable to open file $bam_fetch_sub_fn for writing ($!) on $host. Stopped";

        print {$tsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_bam_fetch_dn/error.\$(job_name)
output    =  $io_bam_fetch_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{bam_fetch_submit}
arguments = -T bam_fetch -o \$(out_pref) -S .4 -O \$(poly_out) -D \$(poly_details) -c $opt_c -C $opt_C -m \$(num_sets) -n \$(num_seqs) \$(in_fn)
queue
END_SUBMIT
        close $tsfh;
    }    #generate bam_fetch job

    #Generate the polymer_report job. NOTE: currently we just always do this.
    #Probably there ought to be an option to turn it off.
    my $io_poly_dn = "$work_dn/poly.dir";
    $to_clean{clean_if_empty}{$io_poly_dn} = 1;
    mkpath($io_poly_dn);
    my $log_poly_dn = "$work_dn/poly.dir";
    mkpath($log_poly_dn);
    my $poly_sub_fn = "$work_dn/poly.submit";
    my $poly_read_name_multiply =
      $c_config{homopolymer}{read_name_multiply} || 0;
    my $opt_arg = '';

    if ($poly_read_name_multiply) {
        $opt_arg = '-u';
    }
    open my $psfh, '>', $poly_sub_fn
      or die
      "Unable to open file $poly_sub_fn for writing ($!) on $host. Stopped";

    print {$psfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_poly_dn/error.\$(job_name)
output    =  $io_poly_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{poly_submit}
arguments = -T poly_report $opt_arg -o \$(out_fn) -D \$(poly_details) -s $fetch_stats_fn -c $opt_c -C $opt_C \$(in_dn)
queue
END_SUBMIT
    close $psfh;

    foreach my $in_dn (@polymer_dn) {
        my $type = 'fq';
        if ($in_dn =~ m/bam_/) {
            $type = 'bam';
        }
        my $poly_job        = "${type}_poly_report";
        my $poly_report_fn  = "$opt_o/${type}_homopolymer_report.txt";
        my $poly_details_fn = "$opt_o/${type}_homopolymer_details.txt.gz";
        print {$dfh} "JOB $poly_job $poly_sub_fn DIR $io_poly_dn\n";
        print {$dfh}
          "VARS $poly_job in_dn=\"$in_dn\" out_fn=\"$poly_report_fn\" "
          . "poly_details=\"$poly_details_fn\" job_name=\"$poly_job\"\n";
        print {$dfh} "RETRY $poly_job 2\n";
        push @all_jobs, $poly_job;

        my $src_data_href;
        if ($type eq 'bam') {
            $src_data_href = \%smpl2bam_job;
        }
        else {
            $src_data_href = \%smpl2fq_job;
        }
        foreach my $smpl (keys %$src_data_href) {
            my $fetch_job = $src_data_href->{$smpl}{job};
            print {$dfh} "Parent $fetch_job Child $poly_job\n";
        }
    }

    #Generate all the followup tasks for every blast_org job requested.
    #  blast
    #  org_sum
    #  org_report
    #  final_org

    #Note that we currently have no way to share BLASTs between different jobs
    #if they happen to have the same input and database. This would be nice
    #but adds complexity. We'll see how often this really happens...

    #We share the same submit file for all org_BLASTs
    my $io_ob_dn = "$work_dn/org_blast.dir";
    $to_clean{clean_if_empty}{$io_ob_dn} = 1;
    mkpath($io_ob_dn);
    my $log_ob_dn = "$work_dn/org_blast.dir";
    mkpath($log_ob_dn);
    my $ob_sub_fn = "$work_dn/org_blast.submit";
    my $opt_str   = '';
    open my $bsfh, '>', $ob_sub_fn
      or die
      "Unable to open file $ob_sub_fn for writing ($!) on $host. Stopped";

    print {$bsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_ob_dn/error.\$(job_name)
output    =  $io_ob_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{org_blast_submit}
arguments = -T blast $opt_str -o \$(out_fn) -c $opt_c -C $opt_C -n \$(num_hits) -f \$(filter) -e \$(max_e) -d \$(db) -t \$(time_out) \$(in_fn)
queue
END_SUBMIT
    close $bsfh;

    #We share the same submit file for all org_sum's
    my $io_org_dn = "$work_dn/org_sum.dir";
    $to_clean{clean_if_empty}{$io_org_dn} = 1;
    mkpath($io_org_dn);
    my $log_org_dn = "$work_dn/org_sum.dir";
    mkpath($log_org_dn);
    my $org_sub_fn = "$work_dn/org_sum.submit";
    open my $osfh, '>', $org_sub_fn
      or die
      "Unable to open file $org_sub_fn for writing ($!) on $host. Stopped";

    print {$osfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_org_dn/error.\$(job_name)
output    =  $io_org_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{org_sum_submit}
arguments = -T org_sum -o \$(out_fn) -O \$(hit_fn) -D \$(org_details) -m \$(max_hits) -c $opt_c -C $opt_C -t \$(target) -r \$(rec_meth) -i \$(db_idx) -p \$(path_idx) -h \$(min_taxon_id) \$(in_fn)
queue
END_SUBMIT
    close $osfh;

    #We share the same submit file for all org_reports's
    my $io_org_rep_dn = "$work_dn/org_rep.dir";
    $to_clean{clean_if_empty}{$io_org_rep_dn} = 1;
    mkpath($io_org_rep_dn);
    my $log_org_rep_dn = "$work_dn/org_rep.dir";
    mkpath($log_org_rep_dn);
    my $org_rep_sub_fn = "$work_dn/org_rep.submit";
    open my $orfh, '>', $org_rep_sub_fn
      or die
"Unable to open file $org_rep_sub_fn for writing ($!) on $host. Stopped";

    print {$orfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_org_rep_dn/error.\$(job_name)
output    =  $io_org_rep_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{org_rep_submit}
arguments = -T org_report -o \$(out_fn) -l $read_length -O \$(hit_fn) -D \$(org_details) -c $opt_c -C $opt_C \$(in_dn)
queue
END_SUBMIT
    close $orfh;

    #Same submit for all final org reports
    my $io_org_fin_dn = "$work_dn/org_fin.dir";
    $to_clean{clean_if_empty}{$io_org_fin_dn} = 1;
    mkpath($io_org_fin_dn);
    my $log_org_fin_dn = "$work_dn/org_fin.dir";
    mkpath($log_org_fin_dn);
    my $org_fin_sub_fn = "$work_dn/org_fin.submit";
    open my $offh, '>', $org_fin_sub_fn
      or die
"Unable to open file $org_fin_sub_fn for writing ($!) on $host. Stopped";

    print {$offh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_org_fin_dn/error.\$(job_name)
output    =  $io_org_fin_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{org_fin_submit}
arguments = -T final_org -o \$(out_fn) -O \$(hit_fn) -D \$(org_details) -c $opt_c -C $opt_C -t \$(target) -s \$(select) \$(in_rd_rep_fn) \$(in_hit_rep_fn) \$(in_detail_rep_fn)
queue
END_SUBMIT
    close $orfh;

    foreach my $org_blast_type (@org_blast_types) {
        my $org_blast_nm;
        if ($org_blast_type =~ m/blast_org:(\S+)/) {
            $org_blast_nm = $1;
        }
        else {
            die "Malformed org blast name $org_blast_type. Stopped";
        }

        my $in_db = $c_config{$org_blast_type}{db_loc};
        if (!$in_db) {
            die "db_loc must be specified for $org_blast_type. Stopped";
        }
        my $db_idx = $c_config{$org_blast_type}{db_idx};
        if (!$db_idx) {
            die "db_idx must be specified for $org_blast_type. Stopped";
        }
        my $db_time_out = $c_config{$org_blast_type}{local_db_timeout};
        if (!$db_time_out) {
            die
"local_db_timeout must be specified for $org_blast_type. Stopped";
        }
        my $max_e = $c_config{$org_blast_type}{max_evalue};
        if (!$max_e) {
            die "max_evalue must be specified for $org_blast_type. Stopped";
        }
        my $filter = $c_config{$org_blast_type}{filter} || 0;
        my $num_hits = $c_config{$org_blast_type}{num_hits};
        if (!$num_hits) {
            die "num_hits must be specified for $org_blast_type. Stopped";
        }
        my $max_hits = $c_config{$org_blast_type}{max_hits};
        if (!$max_hits) {
            die "max_hits must be specified for $org_blast_type. Stopped";
        }
        my $src = $c_config{$org_blast_type}{source};
        if (!$src) {
            die "source must be specified for $org_blast_type. Stopped";
        }
        my $min_taxon_id = $c_config{$org_blast_type}{min_taxon_id} || 2;

        my $path_idx = $c_config{Taxonomy}{tax_db_paths};
        if (!$path_idx) {
            die "tax_db_paths must be specified in config file. Stopped";
        }
        my $tax_nm_cdb = $c_config{Taxonomy}{tax_db_names};
        if (!$tax_nm_cdb) {
            die "tax_db_names must be specified in config file. Stopped";
        }

        #Want to make target be multivalued eventually...
        my $target = $c_config{$org_blast_type}{target} || 'NONE';
        my $rec_meth = $c_config{$org_blast_type}{reconcile_method};
        if (!$src) {
            die "source must be specified for $org_blast_type. Stopped";
        }

        my $src_data_href;
        if ($src eq 'bam') {
            $src_data_href = \%smpl2bam_job;
        }
        elsif ($src eq 'fastq') {
            $src_data_href = \%smpl2fq_job;
        }
        else {
            die
"source for $org_blast_type must be 'bam' or 'fastq' not $src.  "
              . "Stopped";
        }

        foreach my $smpl (keys %$src_data_href) {
            my $fetch_pref = $src_data_href->{$smpl}{fetch_pref};
            my $fetch_job  = $src_data_href->{$smpl}{job};
            my $data_org_blast_dn =
              "$data_work_dn/org_blast_${org_blast_nm}/$smpl";
            $to_clean{clean}{$data_org_blast_dn} = 1;
            mkpath($data_org_blast_dn) unless $s3_data_work_dn;
            foreach my $i (1 .. $num_tasks) {
                my $seq_fn   = "${fetch_pref}.$i";
                my $blast_fn = "$data_org_blast_dn/blast.$i";
                my $job_nm   = "org_blast_${org_blast_nm}_${smpl}_$i";
                $job_nm =~ s/\./_/g;
                print {$dfh} "JOB $job_nm $ob_sub_fn DIR $io_ob_dn\n";
                print {$dfh}
                  "VARS $job_nm in_fn=\"$seq_fn\" out_fn=\"$blast_fn\" "
                  . "job_name=\"$job_nm\" max_e=\"$max_e\" db=\"$in_db\" num_hits=\"$num_hits\" "
                  . "filter=\"$filter\" time_out=\"$db_time_out\"\n";
                print {$dfh} "RETRY $job_nm 5\n";
                print {$dfh} "Parent $fetch_job Child $job_nm\n";
                push @all_jobs, $job_nm;
            }
        }

        foreach my $smpl (keys %$src_data_href) {
            my $data_org_blast_dn =
              "$data_work_dn/org_blast_${org_blast_nm}/$smpl";
            my $data_org_sum_dn =
              "$data_work_dn/org_sum_${org_blast_nm}/$smpl";
            $to_clean{clean}{$data_org_sum_dn} = 1;
            foreach my $i (1 .. $num_tasks) {
                my $blast_fn    = "$data_org_blast_dn/blast.$i";
                my $org_fn      = "$data_org_sum_dn/org_by_read.$i";
                my $hit_fn      = "$data_org_sum_dn/org_by_hit.$i";
                my $org_details = "$data_org_sum_dn/read_details.$i";
                my $job_nm      = "org_sum_${org_blast_nm}_${smpl}_$i";
                $job_nm =~ s/\./_/g;
                my $parent_job_nm = "org_blast_${org_blast_nm}_${smpl}_$i";
                $parent_job_nm =~ s/\./_/g;
                print {$dfh} "JOB $job_nm $org_sub_fn DIR $io_org_dn\n";
                print {$dfh}
"VARS $job_nm in_fn=\"$blast_fn\" out_fn=\"$org_fn\" hit_fn=\"$hit_fn\" "
                  . "org_details=\"$org_details\" "
                  . "job_name=\"$job_nm\" path_idx=\"$path_idx\" db_idx=\"$db_idx\" "
                  . "max_hits=\"$max_hits\" rec_meth=\"$rec_meth\" min_taxon_id=\"$min_taxon_id\" target=\"$target\"\n";
                print {$dfh} "Parent $parent_job_nm Child $job_nm\n";
                push @all_jobs, $job_nm;
            }
        }

        foreach my $smpl (keys %$src_data_href) {
            my $data_org_sum_dn =
              "$data_work_dn/org_sum_${org_blast_nm}/$smpl";
            my $rep_rd_fn = "$data_org_sum_dn/final_organism_read_counts.txt";
            my $rep_hit_fn = "$data_org_sum_dn/final_organism_hit_counts.txt";
            my $rep_org_details = "$data_org_sum_dn/final_read_details.txt";
            my $job_nm          = "org_rep_${org_blast_nm}_${smpl}";
            $job_nm =~ s/\./_/g;
            print {$dfh} "JOB $job_nm $org_rep_sub_fn DIR $io_org_rep_dn\n";
            print {$dfh}
              "VARS $job_nm in_dn=\"$data_org_sum_dn\" out_fn=\"$rep_rd_fn\" "
              . "hit_fn =\"$rep_hit_fn\" org_details=\"$rep_org_details\" job_name=\"$job_nm\" \n";
            push @all_jobs, $job_nm;

            foreach my $i (1 .. $num_tasks) {
                my $parent_job_nm = "org_sum_${org_blast_nm}_${smpl}_$i";
                $parent_job_nm =~ s/\./_/g;
                print {$dfh} "Parent $parent_job_nm Child $job_nm\n";
            }
        }

        #We have a problem here in getting the locations of all (possibly many
        #hundreds) of organism report files in to the final_report. It's at
        #least awkward and very possibly illegal to have them all declared as
        #VARS in the dag file and then passed into the script. My guess is
        #that we will exceed some limit somewhere. We know that we will have
        #access to the $work_dn when we are creating the dag (since the submit
        #files go there) and, we will also have access to it when we run the
        #dag (since the submit files and the dag logs files need to be
        #accessible). Therefore, we will create a file there which contains
        #all these file names and pass it into the reporting script.
        my $rd_rep_list_fn = "$work_dn/${org_blast_nm}_org_rd_reports.txt";
        open my $rfh, '>', $rd_rep_list_fn
          or die
"Unable to open file $rd_rep_list_fn for writing ($!) on $host. Stopped";

        my $hit_rep_list_fn = "$work_dn/${org_blast_nm}_org_hit_reports.txt";
        open my $hrfh, '>', $hit_rep_list_fn
          or die
"Unable to open file $hit_rep_list_fn for writing ($!) on $host. Stopped";

        my $detail_rep_list_fn =
          "$work_dn/${org_blast_nm}_org_detail_reports.txt";
        open my $drfh, '>', $detail_rep_list_fn
          or die
"Unable to open file $hit_rep_list_fn for writing ($!) on $host. Stopped";

        my $job_nm = "org_fin_${org_blast_nm}";
        $job_nm =~ s/\./_/g;
        my $read_report_fn = "$opt_o/${org_blast_nm}_read_summary_report.txt";
        my $hit_report_fn  = "$opt_o/${org_blast_nm}_hit_summary_report.txt";
        my $detail_report_fn = "$opt_o/${org_blast_nm}_read_details.txt.gz";
        print {$dfh} "JOB $job_nm $org_fin_sub_fn DIR $io_org_fin_dn\n";
        print {$dfh}
"VARS $job_nm in_rd_rep_fn=\"$rd_rep_list_fn\" out_fn=\"$read_report_fn\" "
          . "hit_fn=\"$hit_report_fn\" in_hit_rep_fn=\"$hit_rep_list_fn\" "
          . "org_details=\"$detail_report_fn\" in_detail_rep_fn=\"$detail_rep_list_fn\" "
          . "job_name=\"$job_nm\" "
          . "select=\"$org_blast_type\" target=\"$target\"\n";
        push @all_jobs, $job_nm;

        foreach my $smpl (keys %$src_data_href) {
            my $data_org_sum_dn =
              "$data_work_dn/org_sum_${org_blast_nm}/$smpl";
            my $rd_rep_fn = "$data_org_sum_dn/final_organism_read_counts.txt";
            print {$rfh} "$rd_rep_fn\n";
            my $hit_rep_fn = "$data_org_sum_dn/final_organism_hit_counts.txt";
            print {$hrfh} "$hit_rep_fn\n";
            my $det_rep_fn = "$data_org_sum_dn/final_read_details.txt";
            print {$drfh} "$det_rep_fn\n";
            my $parent_job_nm = "org_rep_${org_blast_nm}_${smpl}";
            $parent_job_nm =~ s/\./_/g;
            print {$dfh} "Parent $parent_job_nm Child $job_nm\n";
        }
    }    #End forloop around all org_blast_types

    #Generate all the followup tasks for every id_blast job requested.
    #  blast
    #  count_blast_matches
    #  final_id_report

    #Note that we currently have no way to share BLASTs between different jobs
    #if they happen to have the same input and database. This would be nice
    #but adds complexity. We'll see how often this really happens...

    #We share the same submit file for all id blasts
    my $data_ib_dn = "$data_work_dn/id_blast";
    $to_clean{clean}{$data_ib_dn} = 1;
    mkpath($data_ib_dn) unless $s3_data_work_dn;
    my $io_ib_dn = "$work_dn/id_blast.dir";
    $to_clean{clean_if_empty}{$io_ib_dn} = 1;
    mkpath($io_ib_dn);
    my $log_ib_dn = "$work_dn/id_blast.dir";
    mkpath($log_ib_dn);
    my $ib_sub_fn = "$work_dn/id_blast.submit";
    $opt_str   = '';
    open my $ibsfh, '>', $ib_sub_fn
      or die
      "Unable to open file $ib_sub_fn for writing ($!) on $host. Stopped";

    print {$ibsfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_ib_dn/error.\$(job_name)
output    =  $io_ib_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{id_blast_submit}
arguments = -T blast $opt_str -w \$(blast_word_size) -o \$(out_fn) -c $opt_c -C $opt_C -n \$(num_hits) -f \$(filter) -e \$(max_e)  -d \$(db) -t \$(time_out) \$(in_fn)
queue
END_SUBMIT
    close $ibsfh;

    #We share the same submit file for count_blast_matches
    my $io_count_b_dn = "$work_dn/count_blast.dir";
    $to_clean{clean_if_empty}{$io_count_b_dn} = 1;
    mkpath($io_count_b_dn);
    my $log_count_b_dn = "$work_dn/count_blast.dir";
    mkpath($log_count_b_dn);
    my $count_b_sub_fn = "$work_dn/count_blast.submit";
    $opt_str = '';
    open my $cbfh, '>', $count_b_sub_fn
      or die
"Unable to open file $count_b_sub_fn for writing ($!) on $host. Stopped";

    print {$cbfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_count_b_dn/error.\$(job_name)
output    =  $io_count_b_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{count_blast_matches_submit}
arguments = -T count_blast_matches $opt_str -o \$(out_fn) -D \$(detail_fn) -s \$(select) -c $opt_c -C $opt_C -S \$(criteria) \$(in_dn)
queue
END_SUBMIT
    close $cbfh;

    #We share the same submit file for final_id_report's
    my $io_fin_id_rep_dn = "$work_dn/fin_id_rep.dir";
    $to_clean{clean_if_empty}{$io_fin_id_rep_dn} = 1;
    mkpath($io_fin_id_rep_dn);
    my $log_fin_id_rep_dn = "$work_dn/fin_id_rep.dir";
    mkpath($log_fin_id_rep_dn);
    my $fin_id_rep_sub_fn = "$work_dn/fin_id_rep.submit";
    open my $fisfh, '>', $fin_id_rep_sub_fn
      or die
"Unable to open file $fin_id_rep_sub_fn for writing ($!) on $host. Stopped";

    print {$fisfh} <<"END_SUBMIT";
universe  = vanilla
getenv    = true

#error and output must be accessible to execute host (NFS OK but not S3)
error     =  $io_fin_id_rep_dn/error.\$(job_name)
output    =  $io_fin_id_rep_dn/out.\$(job_name)
executable = $abs_bin 
priority = $cur_priority

$config{condor}{final_id_report_submit}
arguments = -T final_id_report -o \$(out_fn) -D \$(detail_fn) -s $fetch_stats_fn \$(opt_args) -c $opt_c -C $opt_C \$(in_fn) \$(detail_in_fn)
queue
END_SUBMIT
    close $fisfh;

    foreach my $id_blast_type (@id_blast_types) {
        my $id_blast_nm;
        if ($id_blast_type =~ m/blast_id:(\S+)/) {
            $id_blast_nm = $1;
        }
        else {
            die "Malformed id blast name $id_blast_type. Stopped";
        }

        my $in_db = $c_config{$id_blast_type}{db_loc};
        if (!$in_db) {
            die "db_loc must be specified for $id_blast_type. Stopped";
        }
        my $db_time_out = $c_config{$id_blast_type}{local_db_timeout};
        if (!$db_time_out) {
            die
"local_db_timeout must be specified for $id_blast_type. Stopped";
        }
        my $max_e = $c_config{$id_blast_type}{max_evalue};
        if (!$max_e) {
            die "max_evalue must be specified for $id_blast_type. Stopped";
        }
        my $filter = $c_config{$id_blast_type}{filter} || 0;
        #Pull blast_word_size out of config if given
        my $blast_word_size = $c_config{$id_blast_type}{blast_word_size}//0;
        my @blast_match_criteria;
        if (my $min_length = $c_config{$id_blast_type}{min_length}) {
            my $min_pid = $c_config{$id_blast_type}{min_pid};
            push @blast_match_criteria, "ABSLEN=$min_length,$min_pid";
        }
        if (my $min_length = $c_config{$id_blast_type}{min_overlap_len}) {
            my $min_pid = $c_config{$id_blast_type}{min_overlap_pid};
            push @blast_match_criteria, "OVERLAP=$min_length,$min_pid";
        }
        if (my $min_len_pct = $c_config{$id_blast_type}{min_shorter_pct_len})
        {
            my $min_pid = $c_config{$id_blast_type}{min_shorter_pid};
            push @blast_match_criteria, "SHORTEST=$min_len_pct,$min_pid";
        }
        my $blast_match_criteria = join(';', @blast_match_criteria);
        my $src = $c_config{$id_blast_type}{source};
        if (!$src) {
            die "source must be specified for $id_blast_type. Stopped";
        }
        if (!$src) {
            die "source must be specified for $id_blast_type. Stopped";
        }

        my $src_data_href;
        if ($src eq 'bam') {
            $src_data_href = \%smpl2bam_job;
        }
        elsif ($src eq 'fastq') {
            $src_data_href = \%smpl2fq_job;
        }
        else {
            die
              "source for $id_blast_type must be 'bam' or 'fastq' not $src.  "
              . "Stopped";
        }

        foreach my $smpl (keys %$src_data_href) {
            my $fetch_pref = $src_data_href->{$smpl}{fetch_pref};
            my $fetch_job  = $src_data_href->{$smpl}{job};
            my $data_id_blast_dn =
              "$data_work_dn/id_blast_${id_blast_nm}/$smpl";
            $to_clean{clean}{$data_id_blast_dn} = 1;
            mkpath($data_id_blast_dn) unless $s3_data_work_dn;
            foreach my $i (1 .. $num_tasks) {
                my $seq_fn   = "${fetch_pref}.$i";
                my $blast_fn = "$data_id_blast_dn/blast.$i";
                my $job_nm   = "id_blast_${id_blast_nm}_${smpl}_$i";
                $job_nm =~ s/\./_/g;
                print {$dfh} "JOB $job_nm $ib_sub_fn DIR $io_ib_dn\n";
                print {$dfh}
                  "VARS $job_nm in_fn=\"$seq_fn\" out_fn=\"$blast_fn\" "
                  . "job_name=\"$job_nm\" max_e=\"$max_e\" filter=\"$filter\" db=\"$in_db\" "
                  . "time_out=\"$db_time_out\" num_hits=\"1\" blast_word_size=\"$blast_word_size\"\n";
                print {$dfh} "RETRY $job_nm 5\n";
                print {$dfh} "Parent $fetch_job Child $job_nm\n";
                push @all_jobs, $job_nm;
            }
        }

     #We have a problem here in getting the locations of all (possibly many
     #hundreds) of count_id_blast report files in to the final_report. It's at
     #least awkward and very possibly illegal to have them all declared as
     #VARS in the dag file and then passed into the script. My guess is
     #that we will exceed some limit somewhere. We know that we will have
     #access to the $work_dn when we are creating the dag (since the submit
     #files go there) and, we will also have access to it when we run the
     #dag (since the submit files and the dag logs files need to be
     #accessible). Therefore, we will create a file there which contains
     #all these file names and pass it into the reporting script.
        my $rep_list_fn = "$work_dn/${id_blast_nm}_count_matches.txt";
        open my $rfh, '>', $rep_list_fn
          or die
"Unable to open file $rep_list_fn for writing ($!) on $host. Stopped";
        my $det_list_fn = "$work_dn/${id_blast_nm}_details.txt";
        open my $drfh, '>', $det_list_fn
          or die
"Unable to open file $det_list_fn for writing ($!) on $host. Stopped";

        my $data_count_blast_dn = "$data_work_dn/count_blast_${id_blast_nm}";
        foreach my $smpl (keys %$src_data_href) {
            my $data_id_blast_dn =
              "$data_work_dn/id_blast_${id_blast_nm}/$smpl";
            $to_clean{clean}{$data_count_blast_dn} = 1;
            my $count_blast_fn = "$data_count_blast_dn/${smpl}.counts";
            print {$rfh} "$count_blast_fn\n";
            my $detail_fn = "$data_count_blast_dn/${smpl}_read_details.txt";
            print {$drfh} "$detail_fn\n";
            my $job_nm = "count_blast_${id_blast_nm}_${smpl}";
            $job_nm =~ s/\./_/g;
            print {$dfh} "JOB $job_nm $count_b_sub_fn DIR $io_count_b_dn\n";
            print {$dfh}
                "VARS $job_nm in_dn=\"$data_id_blast_dn\" out_fn=\"$count_blast_fn\" "
              . "detail_fn=\"$detail_fn\" "
              . "job_name=\"$job_nm\" criteria=\"$blast_match_criteria\" "
              . " select=\"$id_blast_type\"\n";
            push @all_jobs, $job_nm;

            foreach my $i (1 .. $num_tasks) {
                my $parent_job_nm = "id_blast_${id_blast_nm}_${smpl}_$i";
                $parent_job_nm =~ s/\./_/g;
                print {$dfh} "Parent $parent_job_nm Child $job_nm\n";
            }
        }
        close $rfh;

        #Now we do the final overall id_blast report across samples

        my $job_nm = "id_fin_${id_blast_nm}";
        $job_nm =~ s/\./_/g;
        my $report_fn = "$opt_o/${id_blast_nm}_summary_report.txt";
        my $detail_fn = "$opt_o/${id_blast_nm}_read_details.txt.gz";
        print {$dfh} "JOB $job_nm $fin_id_rep_sub_fn DIR $io_fin_id_rep_dn\n";
        my $opt_args = '';
        print {$dfh}
"VARS $job_nm in_fn=\"$rep_list_fn\" detail_in_fn=\"$det_list_fn\" out_fn=\"$report_fn\" "
          . "detail_fn=\"$detail_fn\" job_name=\"$job_nm\" opt_args=\"$opt_args\" \n";
        push @all_jobs, $job_nm;

        foreach my $smpl (keys %$src_data_href) {
            my $parent_job_nm = "count_blast_${id_blast_nm}_${smpl}";
            $parent_job_nm =~ s/\./_/g;
            print {$dfh} "Parent $parent_job_nm Child $job_nm\n";
        }
    }    #End forloop around all id_blast_types

    #Set up cleanup, if requested
    my $log_clean_dn = "$work_dn/clean.dir";
    mkpath($log_clean_dn);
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
            foreach my $job (@all_jobs) {
                print {$dfh} "Parent $job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

            open my $csfh, '>', $clean_sub_fn
              or die
"Unable to open file $clean_sub_fn for writing ($!) on $host. Stopped";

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

        if (@s3_to_delete) {
            my $clean_jn     = 's3clean';
            my $clean_sub_fn = "$work_dn/s3clean.submit";

            print {$dfh} "JOB $clean_jn $clean_sub_fn DIR $log_clean_dn\n";
            print {$dfh} "VARS $clean_jn job_name=\"$clean_jn\"\n";
            foreach my $final_job (@all_jobs) {
                print {$dfh} "Parent $final_job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

            open my $csfh, '>', $clean_sub_fn
              or die
"Unable to open file $clean_sub_fn for writing ($!) on $host. Stopped";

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
            foreach my $final_job (@all_jobs) {
                print {$dfh} "Parent $final_job Child $clean_jn\n";
            }
            push @all_jobs, $clean_jn;

            open my $csfh, '>', $clean_sub_fn
              or die
"Unable to open file $clean_sub_fn for writing ($!) on $host. Stopped";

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
          . "$bin_root/../util/condor/sub_edit.py -c $ENV{'aws_costcenter'} -D -S -d $dag_dn\n";
        print "#Type the following to run the job:\n"
          . "condor_submit_dag -notification never $dag_fn\n";
    }
    exit;
}
elsif ($opt_T eq 'fq_fetch') {

    # -T fq_fetch  -c cfg -o pref -n # -m # [-F] [-O fn] [-D fn] [-S #] fq_fn

    my $in_fn = shift;
    my $s3_in = 0;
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
    my $local_Ofn    = $opt_O;
    my $local_Dfn    = $opt_D;
    (my $pref = $opt_o) =~ s/.*\///;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out         = 1;
        $local_out_dn   = tempdir(DIR => $local_dn, CLEANUP => 1);
        $local_out_pref = "$local_out_dn/$pref";

        if ($opt_O) {
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
            close $tmp_fh;
            $local_Ofn = $tmp_fn;
        }

        if ($opt_D) {
            my ($tmp2_fh, $tmp2_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
            close $tmp2_fh;
            $local_Dfn = $tmp2_fn;
        }
    }
    else {
        mkpath($odn);
        if ($opt_O and $opt_O =~ m/\//) {
            (my $local_Out_dn = $opt_O) =~ s/\/[^\/]*$//;
            mkpath($local_Out_dn);
        }
        if ($opt_D and $opt_D =~ m/\//) {
            (my $local_Out_dn = $opt_D) =~ s/\/[^\/]*$//;
            mkpath($local_Out_dn);
        }
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    #Otherwise we just do the fastq file splitting here.
    my $cat = 'cat';
    if ($in_fn =~ m/.gz$/) {
        $cat = 'zcat';
    }
    my $f_cnt     = 1;
    my $ofn       = "${local_out_pref}.$f_cnt";
    my $stats_ofn = "${local_out_pref}.stats";
    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!) on $host. Stopped";
    my $lcnt          = 0;
    my $lines_per_seq = 4;
    if ($opt_F) {
        $lines_per_seq = 2;
    }
    if (!-s $in_fn) {
        die "No fastq file to read at $in_fn on $host. Stopped";
    }
    my $cur_id;
    my %prop_poly_counts;
    my %len_poly_counts;
    my $check_poly = ($opt_S or $opt_O or $opt_D);
    my $read_name_multiply = 0;
    if ($c_config{homopolymer}) {
        $read_name_multiply = $c_config{homopolymer}{read_name_multiply} || 0;
    }
    my %total_evaluated_reads;
    my $num_seq  = int($opt_n / $opt_m + .999);
    my $num_line = $num_seq * $lines_per_seq;

    my $dfh;
    if ($local_Dfn) {
        open $dfh, '>', $local_Dfn
          or die
          "Unable to open file $local_Dfn for writing ($!) on $host. Stopped";
        print {$dfh}
"Batch\tRead\tSequence\tBase\tPercentHomoPolymer\tLengthHomoPolymer\n";
    }

    my $batch = 'no_longer_used';
    open my $fh, "$cat $in_fn|"
      or die
"Unable to open file $in_fn for reading with $cat ($!) on $host.  Stopped";
  LINE:
    while (my $line = <$fh>) {
        my $which = $lcnt++ % $lines_per_seq;
        if ($which == 0) {
            $line =~ s/^[@>]//;
            $cur_id = $line;
            chomp $cur_id;
        }
        elsif ($which == 1) {
            my $keep = 1;
            my $seq  = $line;
            chomp $seq;

            #for mirSeq sequences come with a number of occurences tag
            my $read_name_count = 1;
            if ($cur_id =~ m/_x(\d+)$/) {
                $read_name_count = $1;
            }

            $total_evaluated_reads{$batch}{unique}++;
            $total_evaluated_reads{$batch}{total} += $read_name_count;
            if ($check_poly) {

                my @poly_counts =
                  find_homo_polymers($seq, $min_homo_polymer_length);
                foreach my $triple (@poly_counts) {
                    my ($base, $prop, $len) = @$triple;
                    if ($opt_S and $prop >= $opt_S) {
                        $keep = 0;
                    }
                    if ($dfh) {
                        if (   $prop >= $min_homo_polymer_prop
                            or $len >= $min_homo_polymer_report_length)
                        {
                            my $pct = 100 * $prop;
                            print {$dfh}
                              "$batch\t$cur_id\t$seq\t$base\t$pct\t$len\n";
                        }
                    }
                    my $cnt = 1;
                    if ($read_name_multiply) {
                        $cnt = $read_name_count;
                    }
                    if ($prop >= $min_homo_polymer_prop) {
                        $prop_poly_counts{$batch}{$base}{$prop} += $cnt;
                    }
                    if ($len >= $min_homo_polymer_report_length) {
                        my $len_bin = ($homo_polymer_report_bins *
                              int($len / $homo_polymer_report_bins));
                        $len_poly_counts{$batch}{$base}{$len_bin} += $cnt;
                    }
                }
            }
            if ($keep) {
                print $ofh ">${cur_id}\n$line";
            }
        }
        elsif ($which == 3) {

            #base quality line, never get here with fasta
            if ($check_poly) {
                my $qual = $line;
                chomp $qual;
                my ($base, $prop, $len) =
                  find_lowq_stretches($qual, $min_homo_polymer_length);
                if ($base) {

                    #for mirSeq sequences come with a number of occurences tag
                    my $read_name_count = 1;
                    if ($cur_id =~ m/_x(\d+)$/) {
                        $read_name_count = $1;
                    }
                    my $cnt = 1;
                    if ($read_name_multiply) {
                        $cnt = $read_name_count;
                    }
                    if ($prop >= $min_homo_polymer_prop) {
                        $prop_poly_counts{$batch}{$base}{$prop} += $cnt;
                    }
                    if ($len >= $min_homo_polymer_report_length) {
                        my $len_bin = ($homo_polymer_report_bins *
                              int($len / $homo_polymer_report_bins));
                        $len_poly_counts{$batch}{$base}{$len_bin} += $cnt;
                    }
                    if ($dfh) {
                        if (   $prop >= $min_homo_polymer_prop
                            or $len >= $min_homo_polymer_report_length)
                        {
                            my $pct = 100 * $prop;
                            print {$dfh}
                              "$batch\t$cur_id\t$qual\t$base\t$pct\t$len\n";
                        }
                    }
                }
            }
        }
        if ($which == $lines_per_seq - 1 and $lcnt >= $num_line) {
            close $ofh;
            $f_cnt++;
            last LINE if ($f_cnt > $opt_m);
            $ofn = "${local_out_pref}.$f_cnt";
            open $ofh, '>', $ofn
              or die
              "Unable to open file $ofn for writing ($!) on $host. Stopped";
            $lcnt = 0;
        }
    }

    #Write out stats file
    {
        open my $ofh, '>', $stats_ofn
          or die
          "Unable to open file $stats_ofn for writing ($!) on $host. Stopped";
        foreach my $batch (keys %total_evaluated_reads) {
            my $r = $total_evaluated_reads{$batch};
            print {$ofh} "$batch\t$r->{unique}\t$r->{total}\n";
        }
        close $ofh;
    }

    #Write out poly counts if asked
    if ($opt_O) {
        open my $ofh, '>', $local_Ofn
          or die
          "Unable to open file $local_Ofn for writing ($!) on $host. Stopped";
        my @titles = ('#Batch', 'RecordType', 'Base', 'Value', 'Count',);

        #For record type '%Length' the value is the length of the homopolymer
        #as a % of the sequence length
        #For record type 'NumBases', the value is the length of the
        #homopolymer as a number of bases
        print {$ofh} join("\t", @titles), "\n";

        foreach my $batch (keys %prop_poly_counts) {
            foreach my $base ('A', 'T', 'C', 'G', 'N', 'n') {
                foreach my $prop (sort { $a <=> $b }
                    keys %{ $prop_poly_counts{$batch}{$base} })
                {
                    my $count = $prop_poly_counts{$batch}{$base}{$prop};
                    print {$ofh} join("\t",
                        $batch, '%Length', $base, $prop * 100, $count),
                      "\n";
                }
            }
        }
        foreach my $batch (keys %len_poly_counts) {
            foreach my $base ('A', 'T', 'C', 'G', 'N', 'n') {
                foreach my $len (sort { $a <=> $b }
                    keys %{ $len_poly_counts{$batch}{$base} })
                {
                    my $count = $len_poly_counts{$batch}{$base}{$len};
                    print {$ofh}
                      join("\t", $batch, 'NumBases', $base, $len, $count),
                      "\n";
                }
            }
        }
        close $ofh;
    }

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy("$local_out_dn/", "$odn/", 1);
        if ($opt_O) {
            general_copy($local_Ofn, $opt_O);
        }
        if ($opt_D) {
            general_copy($local_Dfn, $opt_D);
        }
    }

    exit;
}
elsif ($opt_T eq 'bam_fetch') {

    # -T bam_fetch  -c cfg -o pref -n # -m # [-O fn] [-D fn]  [-S #] bam_fn

    my $in_fn = shift;
    my $s3_in = 0;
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
    my $local_Ofn    = $opt_O;
    my $local_Dfn    = $opt_D;
    (my $pref = $opt_o) =~ s/.*\///;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out         = 1;
        $local_out_dn   = tempdir(DIR => $local_dn, CLEANUP => 1);
        $local_out_pref = "$local_out_dn/$pref";

        if ($opt_O) {
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
            close $tmp_fh;
            $local_Ofn = $tmp_fn;
        }
        if ($opt_D) {
            my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
            close $tmp_fh;
            $local_Dfn = $tmp_fn;
        }
    }
    else {
        mkpath($odn);
        if ($opt_O and $opt_O =~ m/\//) {
            (my $local_Out_dn = $opt_O) =~ s/\/[^\/]*$//;
            mkpath($local_Out_dn);
        }
        if ($opt_D and $opt_D =~ m/\//) {
            (my $local_Out_dn = $opt_D) =~ s/\/[^\/]*$//;
            mkpath($local_Out_dn);
        }
    }

    #If it's in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($in_fn, $tmp_fn);
        $in_fn = $tmp_fn;
    }

    my $num_seq            = int($opt_n / $opt_m + .999);
    my $check_poly         = ($opt_S or $opt_O or $opt_D);
    my $read_name_multiply = 0;
    if ($c_config{homopolymer}) {
        $read_name_multiply = $c_config{homopolymer}{read_name_multiply} || 0;
    }
    my %total_evaluated_reads;
    my $file_cnt    = 1;
    my $ofn         = "${local_out_pref}.$file_cnt";
    my $stats_ofn   = "${local_out_pref}.stats";
    my $loc_seq_cnt = 0;
    my $tot_seq_cnt = 0;
    my %prop_poly_counts;
    my %len_poly_counts;
    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!) on $host. Stopped";

    my $dfh;
    if ($local_Dfn) {
        open $dfh, '>', $local_Dfn
          or die
          "Unable to open file $local_Dfn for writing ($!) on $host. Stopped";
        print {$dfh}
"Batch\tRead\tSequence\tBase\tPercentHomoPolymer\tLengthHomoPolymer\n";
    }

    my $cmd = "$sam_bin view -f 4 $in_fn";
    #open my $fh, "$cmd|"
    if (open my $fh, "$cmd|") {
      #or die "Unable to open $cmd for reading ($!) on $host. Stopped";
  #LINE:
        while (my $line = <$fh>) {
            $line =~ s/\R$//;
            my (
                $rd,   $flags, $ref,  $pos, $mapq, $cig,
                $rnxt, $pnxt,  $tlen, $seq, $qual, @tags
            ) = split(/\t/, $line);
            next LINE if ($ref ne '*'); #these have pairs mapped, don't want them.
            foreach my $tag (@tags) {
                next LINE if ($tag =~ m/hm:/ or $tag =~ m/mm:/);
            }

            my $keep  = 1;
            my $batch = 'no_longer_used';

            #for mirSeq sequences come with a number of occurences tag
            my $read_name_count = 1;
            if ($rd =~ m/_x(\d+)$/) {
                $read_name_count = $1;
            }
            my $cnt = 1;
            if ($read_name_multiply) {
                $cnt = $read_name_count;
            }
            $total_evaluated_reads{$batch}{unique}++;
            $total_evaluated_reads{$batch}{total} += $read_name_count;

            if ($check_poly) {

                my ($base, $prop, $len) =
                find_lowq_stretches($qual, $min_homo_polymer_length);
                if ($base) {
                    if (   $prop >= $min_homo_polymer_prop
                        or $len >= $min_homo_polymer_report_length)
                    {
                        if ($prop >= $min_homo_polymer_prop) {
                            $prop_poly_counts{$batch}{$base}{$prop} += $cnt;
                        }
                        if ($len >= $min_homo_polymer_report_length) {
                            $len_poly_counts{$batch}{$base}{$len} += $cnt;
                        }
                        if ($dfh) {
                            my $pct = $prop * 100;
                            print {$dfh}
                            "$batch\t$rd\t$qual\t$base\t$pct\t$len\n";
                        }
                    }
                }
                my @poly_counts =
                find_homo_polymers($seq, $min_homo_polymer_length);
                foreach my $triple (@poly_counts) {
                    my ($base, $prop, $len) = @$triple;
                    if ($opt_S and $prop >= $opt_S) {
                        $keep = 0;
                    }
                    if (   $prop >= $min_homo_polymer_prop
                        or $len >= $min_homo_polymer_report_length)
                    {
                        if ($prop >= $min_homo_polymer_prop) {
                            $prop_poly_counts{$batch}{$base}{$prop} += $cnt;
                        }
                        if ($len >= $min_homo_polymer_report_length) {
                            my $len_bin = ($homo_polymer_report_bins *
                                int($len / $homo_polymer_report_bins));
                            $len_poly_counts{$batch}{$base}{$len_bin} += $cnt;
                        }
                        if ($dfh) {
                            my $pct = $prop * 100;
                            print {$dfh} "$batch\t$rd\t$seq\t$base\t$pct\t$len\n";
                        }
                    }
                }
            }

            if ($keep) {
                print {$ofh} ">$rd\n$seq\n";
            }
            $loc_seq_cnt++;
            $tot_seq_cnt++;
            last if ($opt_n and $tot_seq_cnt >= $opt_n);
            if ($num_seq and $loc_seq_cnt >= $num_seq) {
                close $ofh;
                $file_cnt++;
                $ofn = "${local_out_pref}.$file_cnt";
                open $ofh, '>', $ofn
                or die
                "Unable to open file $ofn for writing ($!) on $host. Stopped";
                $loc_seq_cnt = 0;
            }
        }
    close $fh;
    }

    #Write out stats file
    {
        open my $ofh, '>', $stats_ofn
          or die
          "Unable to open file $stats_ofn for writing ($!) on $host. Stopped";
        foreach my $batch (keys %total_evaluated_reads) {
            my $r = $total_evaluated_reads{$batch};
            print {$ofh} "$batch\t$r->{unique}\t$r->{total}\n";
        }
        close $ofh;
    }

    #Write out poly counts if asked
    if ($opt_O) {
        open my $ofh, '>', $local_Ofn
          or die
          "Unable to open file $local_Ofn for writing ($!) on $host. Stopped";
        my @titles = ('#Batch', 'RecordType', 'Base', 'Value', 'Count',);
        print {$ofh} join("\t", @titles), "\n";

        foreach my $batch (keys %prop_poly_counts) {
            foreach my $base ('A', 'T', 'C', 'G', 'N', 'n') {
                foreach my $prop (sort { $a <=> $b }
                    keys %{ $prop_poly_counts{$batch}{$base} })
                {
                    my $count = $prop_poly_counts{$batch}{$base}{$prop};
                    print {$ofh} join("\t",
                        $batch, '%Length', $base, $prop * 100, $count,),
                      "\n";
                }
            }
        }
        foreach my $batch (keys %len_poly_counts) {
            foreach my $base ('A', 'T', 'C', 'G', 'N', 'n') {
                foreach my $len (sort { $a <=> $b }
                    keys %{ $len_poly_counts{$batch}{$base} })
                {
                    my $count = $len_poly_counts{$batch}{$base}{$len};
                    print {$ofh}
                      join("\t", $batch, 'NumBases', $base, $len, $count,),
                      "\n";
                }
            }
        }
        close $ofh;
    }

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy("$local_out_dn/", "$odn/", 1);
        if ($opt_O) {
            general_copy($local_Ofn, $opt_O);
        }
        if ($opt_D) {
            general_copy($local_Dfn, $opt_D);
        }
    }

    exit;
}
elsif ($opt_T eq 'fetch_sum') {

    # -T fetch_sum  -c cfg -o ofn in_dn

    my $in_dn = shift;
    my $s3_in = 0;
    if ($in_dn =~ m/^S3:/i) {
        $s3_in = 1;
    }
    else {
        $in_dn = abs_path($in_dn);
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

    #If it's in S3, localize the input directory first
    if ($s3_in) {

        #copy them all down locally before merging
        my $local_in_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #warn "Attempting to copy from $in_dn to $local_in_dn\n";
        general_copy("$in_dn/", $local_in_dn, 1);
        $in_dn = $local_in_dn;
    }

    #Generate the summary
    #Go through all sub-directories in the input directory. These are the
    #sample names. In each, read the stats file record it.
    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";
    print {$ofh}
      "Sample\tBatch\tUniqueRetrievedSequences\tTotalRetrievedSequences\n";
    foreach my $fn (glob("$in_dn/*.stats")) {
        (my $smpl = $fn) =~ s/$in_dn\///;
        $smpl =~ s/\/[^\/]*$//;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($batch, $unique, $total) = split(/\t/, $line);
            print {$ofh} "$smpl\t$batch\t$unique\t$total\n";
        }
        close $fh;
    }
    close $ofh;

    #If our results should be on S3, copy them there.
    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_ofn, $opt_o);
    }
    exit;
}
elsif ($opt_T eq 'blast') {

    #-T blast  -o fn -c cfg -e eval -n # -d db -t # fastfn

    my $fa_fn = shift;
    $opt_f ||= 0;
    my $s3_in = 0;
    if ($fa_fn =~ m/^S3:/i) {
        $s3_in = 1;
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

    #If in S3, localize the input file first
    if ($s3_in) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($fa_fn, $tmp_fn);
        $fa_fn = $tmp_fn;
    }

    #It's OK to have no input, just declare success and exit. This happens
    #when we ask for a sample of more sequences than exist.
    if (!-s $fa_fn) {
        exit;
    }

    #Localize the blastable database if we don't already have a local copy.
    (my $blast_db_dn = $opt_d) =~ s/.*\///;
    my $local_db = "$local_dn";
    if (!-d $local_db) {

        #This may be used by other users, so make it fully open.
        my $old_mask = umask 0000;
        mkdir $local_db;
        umask $old_mask;
    }
    #general_shared_copy($opt_d, $local_db, $opt_t);

  #Now we have a directory containing our blastable database called
  #blast_db_dn but we need the actual name of the database. We're going to
  #look for a file ending with .nin (for a nucleotide database) or .pin (for a
  #protein database and infer the database name from this. Note that this
  #means we can only have one database in the directory. We'll check this.
    my $local_blast_dn = "$local_db/$blast_db_dn";
    my $local_blast_db;
    my %found;
    foreach my $idx_fn (glob("$local_blast_dn/*.nin"),
        glob("$local_blast_dn/*.pin"))
    {
        $local_blast_db = $idx_fn;
        $local_blast_db =~ s/\.[pn]in$//;
        $local_blast_db =~ s/\.[0-9]+$//;
        $found{$local_blast_db} = 1;
    }
    if (!%found) {
        die
          "Unable to find blast indices in $local_blast_dn on $host. Stopped";
    }
    elsif (keys %found > 1) {
        my @all = keys %found;
        die
          "Expected one blast index in $local_blast_dn. Found @all. Stopped";
    }

    my $cmd;
    my $filt_str = '';
    if (!$opt_f) {
        $filt_str = '-dust no';
    }
    my $opt_str = '';
    if ($opt_w) {
        $opt_str = "-word_size $opt_w";
    }
    $cmd =
"$blastn_bin -query $fa_fn -evalue $opt_e $filt_str -out $local_ofn "
      . "-num_alignments $opt_n $opt_str -db $local_blast_db -task megablast -num_threads 8 "
      . "-outfmt '6 qseqid sseqid mismatch gaps pident length qcovhsp qstart qend qlen sstart send slen'";
    if (system($cmd) != 0) {
        warn "$cmd failed ($!)\n Will split up input and retry\n";

      #Once in many millions of attempts, megablast will die. Once it happens
      #for a particular input sequence it will always happen for that
      #sequence, so a simple retry is not worth doing. Up to now this has
      #happens so rarely that I've just dealt with it by hand. As we
      #routinely have 1000's of samples it's been happening a little more
      #frequently and I'm going to put a band-aid on it. We just split the
      #input up into $blast_split hunks, do them individually and concatenate
      #all the results we get and ignore anything that still failed. Note that
      #it has always been the case that the output on failure is properly
      #formed, just incomplete, so I am including the results (if any, from
      #the failed runs as well. We do fail if more than 10% of the sub-blast
      #jobs still fail.
        ####NOTE: We assume that fasta input file has only a single line of
        #sequence.
        my $failed_count = 0;
        my $line_cnt     = `wc -l $fa_fn`;
        $line_cnt =~ s/ .*//;    #get rid of file name
        my $split_size = int(($line_cnt / 2) / $blast_split);
        $split_size *= 2;
        my $local_split_dn = tempdir(DIR => $local_dn, CLEANUP => 1);
        my $split_cmd =
          "split -a 4 -l $split_size $fa_fn $local_split_dn/split";
        my $cmd_res = system($split_cmd);

        if ($cmd_res) {
            warn "Unable to split blast input into $blast_split hunks with "
              . "command\n $split_cmd($!). Skipped\n";
        }
        else {
            my $local_blast_out_dn = tempdir(DIR => $local_dn, CLEANUP => 1);
            my $cnt = 0;
            foreach my $in_fn (glob("$local_split_dn/*")) {
                my $part_out = "$local_blast_out_dn/${cnt}.blast";
                my $cmd =
                        "$blastn_bin -query $in_fn -evalue $opt_e $filt_str -out $part_out "
                      . "-num_alignments $opt_n $opt_str -db $local_blast_db -task megablast -num_threads 8 "
                      . "-outfmt '6 sseqid mismatch gaps pident length qcovhsp qstart qend qlen sstart send slen'";

                #warn "cmd=$cmd\n";
                if (system($cmd) != 0) {
                    unlink($part_out);    #in case it has garbage output
                    $failed_count++;
                }
                $cnt++;
            }

            #Concatenate all result files and proceed.
            if ($cnt > $failed_count) {
                my $cat_cmd = "cat $local_blast_out_dn/* > $local_ofn";
                (system($cat_cmd) == 0)
                  or die "Unable to concatenate split blast results with "
                  . "command\n $cat_cmd($!). Stopped";
            }
        }

    }

    if ($s3_out and -s $local_ofn) {

        #Copy results up to S3
        general_copy($local_ofn, $opt_o);
    }
    exit;
}
elsif ($opt_T eq 'org_sum') {

# -T org_sum -o fn  -c cfg -i db_idx -D fn -p path_idx [-h #] [-r str] [-t #] [-K #] [-n 1] fn

    my $blast_fn = shift;

    if (!defined $opt_t) {
        $opt_t = 9606;
    }
    $opt_m ||= $def_max_informative_taxa;
    my $min_taxon_hits = $opt_h || 2;

    #If in S3, localize the input file first
    if ($blast_fn =~ m/^S3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        general_copy($blast_fn, $tmp_fn);
        $blast_fn = $tmp_fn;
    }

    #We may have no input. That's completely OK.
    if (!-s $blast_fn) {
        exit;
    }

    my $s3_out     = 0;
    my $local_ofn  = $opt_o;
    my $local_hofn = $opt_O;
    my $local_dofn = $opt_D;
    my $rd_fn      = "${opt_o}_reads.ids";
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
        my ($tmp_fh, $tmp_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmpO_fh, $tmpO_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmpO_fh;
        $local_hofn = $tmpO_fn;

        my ($tmpD_fh, $tmpD_fn) = tempfile(UNLINK => 1, DIR => $local_dn);
        close $tmpD_fh;
        $local_dofn = $tmpD_fn;
    }
    elsif ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }
    if ($opt_O =~ m{/}) {
        (my $odn = $opt_O) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }
    if ($opt_D =~ m{/}) {
        (my $odn = $opt_D) =~ s/\/[^\/]*$//;
        mkpath($odn);
    }

    my $g2t_cdb_obj = tie my %gi2tax, 'CDB_File', $opt_i
      or die "Unable to tie to $opt_i ($!) on $host. Stopped";
    my $t2p_cdb_obj = tie my %tax2path, 'CDB_File', $opt_p
      or die "Unable to tie to $opt_p ($!) on $host. Stopped";

    #Make a list of all equivalent top hits for every query.
    my %hit2q;
    my %q2beste;
    my %q2hit;

    #We keep track, for each taxon, what hit alignments we are seeing. If we
    #only see the same alignment over and over we are likely seeing some sort
    #of an artifact rather than a true taxon identification.
    my %hit2aln;
    my %q2batch;

    #I think we want to re-do the hit based analysis. Do all the same
    #processing that we do for the query based analysis. That is, we want to
    #preferentially pick a hit from the target organism, we want to chose at
    #random among equal alternatives, etc. But, ultimately, keeo track of the
    #hit alignment. We only need to store one alignment per equivalent taxon.
    open my $fh, '<', $blast_fn
      or die
      "Unable to open file $blast_fn for reading ($!) on $host. Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        my (
            $q,           $hit,  $p_id, $aln_len,
            $mis_matches, $gaps, $q_b,  $q_e,
            $h_b,         $h_e,  $eval, $score
        ) = split(/\t/, $line);
        if (!defined $q2beste{$q} or $eval == $q2beste{$q}) {

            #Assign read to a batch based on id
            my $batch = 'no_longer_used';

            $eval = $q2beste{$q};
            push @{ $hit2q{$hit} }, $q;
            if ($h_b > $h_e) {
                ($h_b, $h_e) = ($h_e, $h_b);
            }

            #we only record one alignment per q/hit pair
            my $aln = "$h_b-$h_e";
            $q2hit{$q}{$hit} = $aln;
        }
    }
    close $fh;

    #Currently we just record the 'count' taxon. The one we were trying to
    #sample in repDB. This will usually be a higher level taxon (i.e., family)
    #than the actual organism from which the sequence is derived.
    my %hit2tax;
    foreach my $hit (keys %hit2q) {
        my $res = $gi2tax{$hit} || '';
        my ($type, $count_tax, $species) = split(/\t/, $res);

        #I'm not sure why this ever happens, must be a defect in the database,
        #but it does happen, we'll throw these away later.
        #NOTE: Above comment is for older db. May no longer be true?
        $count_tax ||= $root_taxid;
        $hit2tax{$hit} = $count_tax;
    }

    my $rfh;
    open $rfh, '>', $local_dofn
      or die
      "Unable to open file $local_dofn for writing ($) on $host. Stopped";
    my %unique_cnts;
    my %total_cnts;
  Query:
    foreach my $q (keys %q2hit) {
        my @all_tax;
        my %tax2hit;
        foreach my $hit (keys %{ $q2hit{$q} }) {
            my $tax = $hit2tax{$hit};
            next if ($tax == $root_taxid);
            push @all_tax, $tax;
            $tax2hit{$tax} = $hit;
        }
        my $record_tax;
        if (!@all_tax) {
            next Query;
        }
        elsif (scalar @all_tax == 1) {
            $record_tax = $all_tax[0];
        }
        elsif (@all_tax <= $opt_m) {
            $record_tax =
              reconcile_taxonomies($opt_r, $opt_t, @all_tax, \%tax2path);

        }
        else {
            next Query;
        }
        my $record_hit = $tax2hit{$record_tax};
        my $record_aln = $q2hit{$q}{$record_hit};

        my $batch = $q2batch{$q} || 'unknown';
        print {$rfh} "$batch\t$q\t$record_tax\t$record_hit:$record_aln\n";

        my $multiplier = 1;

        # if possible, parse multiplier out of query name and apply
        if ($q =~ m/_x(\d+)$/) {
            $multiplier = $1;
        }
        $total_cnts{$record_tax}{$batch} += $multiplier;
        $unique_cnts{$record_tax}{$batch}++;

        #Record the alignment we got between this query and the hit that we
        #chose to report our taxonomy based on.
        $hit2aln{$record_hit}{$batch}{ $q2hit{$q}{$record_hit} } = 1;
    }

    #For some projects we get a lot of 'noise taxa' that are only identified
    #with a very small number of queries (like 1). We suppress these as
    #unlikely to be informative.
    #Currently only being done on the basis of unique counts. Is this good?
    my %suppress;
    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";
    foreach my $tax (keys %unique_cnts) {
        foreach my $batch (keys %{ $unique_cnts{$tax} }) {
            my $uniq_num = $unique_cnts{$tax}{$batch};
            if ($uniq_num < $min_taxon_hits) {
                $suppress{$tax}{$batch} = 1;
            }
            else {
                print {$ofh}
                  "$uniq_num\t$total_cnts{$tax}{$batch}\t$tax\t$batch\n";
            }
        }
    }
    close $ofh;

    #For each taxon we print a report of the number of different hit
    #alignments we have seen identifying that taxon. We collapse things a bit
    #by combining overlapping alignments into one.  We'll collapse these
    #further in the final reporting.
    open my $hfh, '>', $local_hofn
      or die
      "Unable to open file $local_hofn for writing ($!) on $host. Stopped";
    foreach my $hit (keys %hit2aln) {
        my $tax = $hit2tax{$hit};
      BATCH:
        foreach my $batch (keys %{ $hit2aln{$hit} }) {
            next BATCH if ($suppress{$tax}{$batch});

        #We want to collapse together alignments from a single hit that
        #overlap with each other.
        #Method:
        #   While there are any alignments in the input set:
        #      Pick an alignment
        #      Identify all other alignments that overlap with it
        #          If there are none, place this alignment in the final set
        #            and remove it from the input set.
        #          If there is at least one, remove all the sub alignments and
        #            and place an alignment from the min to the max in the
        #            input set
            my %uniq_alns;    #output set
            while (my @all_aln = keys %{ $hit2aln{$hit}{$batch} }) {
                my $test_aln = shift @all_aln;
                my ($tb, $te) = split(/-/, $test_aln, 2);
                my @overlaps;
                my @b_overlaps;
                my @e_overlaps;
                foreach my $aln (@all_aln) {
                    my ($b, $e) = split(/-/, $aln, 2);
                    if (!($b > $te or $e < $tb)) {

                        #They must overlap
                        push @overlaps,   $aln;
                        push @b_overlaps, $b;
                        push @e_overlaps, $e;
                    }
                }
                if (!@overlaps) {
                    $uniq_alns{$test_aln} = $hit2aln{$hit}{$batch}{$test_aln};
                    delete $hit2aln{$hit}{$batch}{$test_aln};
                }
                else {
                    my $new_b = min($tb, @b_overlaps);
                    my $new_e = max($te, @e_overlaps);
                    my $new_aln = "$new_b-$new_e";
                    foreach my $aln ($test_aln, @overlaps) {
                        if ($aln ne $new_aln) {
                            $hit2aln{$hit}{$batch}{$new_aln} +=
                              $hit2aln{$hit}{$batch}{$aln};
                            delete $hit2aln{$hit}{$batch}{$aln};
                        }
                    }
                }
            }

            foreach my $aln (keys %uniq_alns) {
                print {$hfh} "$uniq_alns{$aln}\t$tax\t$hit:$aln\t$batch\n";
            }
        }    #foreach batch
    }    #foreach hit
    close $hfh;

    if ($s3_out) {

        #Copy results up to S3
        general_copy($local_ofn,  $opt_o);
        general_copy($local_hofn, $opt_O);
        general_copy($local_dofn, $opt_D);
    }

    exit;
}    #end org_sum
elsif ($opt_T eq 'org_report') {

    #  org_report -o fn -D fn -c cfg in_dn
    my $in_dn = shift;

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
        my $local_merge_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #warn "Attempting to copy from $in_dn to $local_merge_dn\n";
        general_copy("$in_dn/", $local_merge_dn, 1);
        $in_dn = $local_merge_dn;
    }

    my @in_rd_fn = glob("$in_dn/org_by_read.*");
    @in_rd_fn = grep { $_ =~ m/\/org_by_read.\d+$/ } @in_rd_fn;
    if (!@in_rd_fn) {

        #Not fatal because this can happen with a really bad data set and
        #making it fatal kills the whole process
        warn "No input org_by_read.* files to merge in $orig_in_dn ";
    }

    my @in_hit_fn = glob("$in_dn/org_by_hit.*");
    @in_hit_fn = grep { $_ =~ m/\/org_by_hit.\d+$/ } @in_hit_fn;
    if (!@in_hit_fn) {

        #Not fatal because this can happen with a really bad data set and
        #making it fatal kills the whole process
        warn "No input org_by_hit.* files to merge in $orig_in_dn ";
    }

    my @in_det_fn = glob("$in_dn/read_details.*");
    @in_det_fn = grep { $_ =~ m/\/read_details.\d+$/ } @in_det_fn;
    if (!@in_det_fn) {

        #Not fatal because this can happen with a really bad data set and
        #making it fatal kills the whole process
        warn "No input read_details.* files to merge in $orig_in_dn. ";
    }

    my $local_ofn;
    my $local_Ofn;
    my $local_Dfn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;

        (undef, $odn, undef) = File::Spec->splitpath($opt_O);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Ofn = $opt_O;

        (undef, $odn, undef) = File::Spec->splitpath($opt_D);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Dfn = $opt_D;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmp2_fh, $tmp2_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp2_fh;
        $local_Ofn = $tmp2_fn;

        my ($tmp3_fh, $tmp3_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp3_fh;
        $local_Dfn = $tmp3_fn;
    }

    #Make a composite count for all org_by_read files
    my %unique_cnts;
    my %total_cnts;
    foreach my $fn (@in_rd_fn) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($uniq_num, $tot_num, $tax, $batch) = split(/\t/, $line);
            $unique_cnts{$batch}{$tax} += $uniq_num;
            $total_cnts{$batch}{$tax}  += $tot_num;
        }
        close $fh;
    }

    #Generate a composite count by reads report that has all organisms in it
    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";
    foreach my $batch (keys %unique_cnts) {
        foreach my $tax (keys %{ $unique_cnts{$batch} }) {
            print {$ofh}
"$unique_cnts{$batch}{$tax}\t$total_cnts{$batch}{$tax}\t$tax\t$batch\n";
        }
    }
    close $ofh;

    #Make a composite count for all org_by_hit files
    my %tax2hit2aln;
    foreach my $fn (@in_hit_fn) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($num, $tax, $hit_aln, $batch) = split(/\t/, $line);
            my ($hit, $aln) = split(/:/, $hit_aln, 2);
            $tax2hit2aln{$tax}{$batch}{$hit}{$aln} += $num;
        }
        close $fh;
    }

    #Combine overlapping alignments into a single one and print
    #Note that here we throw away the information about how many reads
    #identified a particular hit and we just count the number of distinct hits
    #to a taxon. This lets this report be completely parallel in form to the
    #read based report and keeps it cleanly focussed on the number of hits. It
    #does mean, however, that we do need to correlate the two reports to
    #really understand what is going on.
    open my $hfh, '>', $local_Ofn
      or die
      "Unable to open file $local_Ofn for writing ($!) on $host. Stopped";
    foreach my $tax (keys %tax2hit2aln) {
        foreach my $batch (keys %{ $tax2hit2aln{$tax} }) {
            my $tax_counts  = 0;
            my $max_aln_len = 0;
            foreach my $hit (keys %{ $tax2hit2aln{$tax}{$batch} }) {
                my $r = $tax2hit2aln{$tax}{$batch}{$hit};
                my %uniq_alns;    #output set
                while (my @all_aln = keys %$r) {
                    my $test_aln = shift @all_aln;
                    my ($tb, $te) = split(/-/, $test_aln, 2);
                    my @overlaps;
                    my @b_overlaps;
                    my @e_overlaps;
                    foreach my $aln (@all_aln) {
                        my ($b, $e) = split(/-/, $aln, 2);
                        if (!($b > $te or $e < $tb)) {

                            #They must overlap
                            push @overlaps,   $aln;
                            push @b_overlaps, $b;
                            push @e_overlaps, $e;
                        }
                    }
                    if (!@overlaps) {
                        $uniq_alns{$test_aln} = $r->{$test_aln};
                        delete $r->{$test_aln};
                    }
                    else {
                        my $new_b = min($tb, @b_overlaps);
                        my $new_e = max($te, @e_overlaps);
                        my $new_aln = "$new_b-$new_e";
                        foreach my $aln ($test_aln, @overlaps) {
                            if ($aln ne $new_aln) {
                                $r->{$new_aln} += $r->{$aln};
                                delete $r->{$aln};
                            }
                        }
                    }
                }
                foreach my $uniq_aln (keys %uniq_alns) {
                    my ($b, $e) = split(/-/, $uniq_aln, 2);
                    my $len = ($e - $b) + 1;
                    $max_aln_len = max($len, $max_aln_len);
                    if ($opt_l) {
                        $tax_counts += 1 + int($len / $opt_l);
                    }
                    else {
                        $tax_counts++;
                    }
                }
            }
            print {$hfh} "$tax_counts\t$tax\t$max_aln_len\t$batch\n";
        }
    }

    close $hfh;

    #Concatenate all the read_details files.
    open my $dfh, '>', $local_Dfn
      or die
      "Unable to open file $local_Dfn for writing ($!) on $host. Stopped";
    foreach my $fn (@in_det_fn) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            print {$dfh} $line;
        }
    }
    close $dfh;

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

    if ($local_Ofn ne $opt_O) {
        if (!$s3_out) {
            move($local_Ofn, $opt_O)
               or die "Unable to move to $opt_O ($!)\nStopped";
        }
        else {
            general_copy($local_Ofn, $opt_O);
        }
    }

    if ($local_Dfn ne $opt_D) {
        if (!$s3_out) {
            move($local_Dfn, $opt_D)
               or die "Unable to move to $opt_D ($!)\nStopped";
        }
        else {
            general_copy($local_Dfn, $opt_D);
        }
    }
    exit;
}
elsif ($opt_T eq 'final_org') {

#  final_org -o fn -c cfg -D fn -C cfg [-x #] [-t #] -p fn -n fn in_rd_fn in_hit_fn
    my $in_rd_fn  = shift;
    my $in_hit_fn = shift;
    my $in_det_fn = shift;

    my $org_pct_cutoff = ($opt_x || $def_org_pct_cutoff) / 100;
    if (!defined $opt_t) {
        $opt_t = 9606;
    }

    my $path_idx = $c_config{Taxonomy}{tax_db_paths};
    if (!$path_idx) {
        die "tax_db_paths must be specified in config file. Stopped";
    }
    my $tax_nm_cdb = $c_config{Taxonomy}{tax_db_names};
    if (!$tax_nm_cdb) {
        die "tax_db_names must be specified in config file. Stopped";
    }
    my $t2p_cdb_obj = tie my %tax2path, 'CDB_File', $path_idx
      or die "Unable to tie to $opt_p ($!) on $host. Stopped";
    my $t2n_cdb_obj = tie my %taxid2name, 'CDB_File', $tax_nm_cdb
      or die "Unable to tie to $opt_n ($!) on $host. Stopped";

    #in_fn is a file that is (currently) guaranteed to be FS accessible. The
    #filenames it contains, however, may be S3 based. We require, however,
    #that either all the input files be S3 based, or none of them.

    #Read the input file, and, if necessary, transfer all the files locally
    #(from S3).
    #
    my $s3_in = 0;
    my @in_rd_fns;
    open my $fh, '<', $in_rd_fn
      or die
      "Unable to open file $in_rd_fn for reading ($!) on $host. Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        if ($line =~ m/^S3:/i) {
            $s3_in = 1;
        }
        push @in_rd_fns, $line;
    }
    close $fh;

    my @in_hit_fns;
    open $fh, '<', $in_hit_fn
      or die
      "Unable to open file $in_hit_fn for reading ($!) on $host. Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        push @in_hit_fns, $line;
    }
    close $fh;

    my @in_det_fns;
    open $fh, '<', $in_det_fn
      or die
      "Unable to open file $in_det_fn for reading ($!) on $host. Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        push @in_det_fns, $line;
    }
    close $fh;

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }

    if ($s3_in) {

        #copy them all down locally before merging
        my $local_rd_rep_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #Note that they need to have locally unique names!

        my @local_rd_fns;
        foreach my $rfn (@in_rd_fns) {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => 1,
                DIR    => $local_rd_rep_dn
            );
            close $tmp_fh;
            general_copy($rfn, "$local_rd_rep_dn/$tmp_fn");
            push @local_rd_fns, "$local_rd_rep_dn/$tmp_fn";
        }
        @in_rd_fns = @local_rd_fns;

        #Ditto for the hit based count files
        my $local_hit_rep_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #Note that they need to have locally unique names!

        my @local_hit_fns;
        foreach my $rfn (@in_hit_fns) {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => 1,
                DIR    => $local_hit_rep_dn
            );
            close $tmp_fh;
            general_copy($rfn, "$local_hit_rep_dn/$tmp_fn");
            push @local_hit_fns, "$local_hit_rep_dn/$tmp_fn";
        }
        @in_hit_fns = @local_hit_fns;

        #And Ditto for the read details files
        my $local_det_rep_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #Note that they need to have locally unique names!

        my @local_det_fns;
        foreach my $rfn (@in_det_fns) {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => 1,
                DIR    => $local_det_rep_dn
            );
            close $tmp_fh;
            general_copy($rfn, "$local_det_rep_dn/$tmp_fn");
            push @local_det_fns, "$local_det_rep_dn/$tmp_fn";
        }
        @in_det_fns = @local_det_fns;

    }

    my $local_ofn;
    my $local_Ofn;
    my $local_Dfn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;

        (undef, $odn, undef) = File::Spec->splitpath($opt_O);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Ofn = $opt_O;

        (undef, $odn, undef) = File::Spec->splitpath($opt_D);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Dfn = $opt_D;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmp2_fh, $tmp2_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp2_fh;
        $local_Ofn = $tmp2_fn;

        my ($tmp3_fh, $tmp3_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp3_fh;
        $local_Dfn = $tmp3_fn;
    }

#Scheme:
#   Read all the organism read counts files and record the total number of counts
#   per sample and batch. Also record all counts against all parent taxa.
#      Record counts for the required taxa, subtract their counts from
#      parents and mark their parents as 'other'
#      Repeat until done
#           Pick the leaf node in the tree with the highest pct_count. If this
#           is less than $org_pct_cutoff, remove this leaf node and check its
#           parent (If we get to the root we're done)
#           Record the counts at this node and subtract its counts from all
#           parents (and mark all parents as 'other')
#           $org_pt_cutoff for at least one sample

    #Now that we've added hit based counts we need to do this again for them
    #For now we're treating it as a separate parallel report.

    #Load summary_taxa from config file
    my %summary_taxa;
    if ($c_config{$opt_s}{summary_taxon}) {
        tie(%summary_taxa, 'Tie::IxHash');
        foreach my $item (@{ $c_config{$opt_s}{summary_taxon} }) {
            my ($id, $name) = split(/\,\s*/, $item);
            $summary_taxa{$id} = $name;
        }
    }

    my %read_std_counts;     #counts against taxa we always count
    my %read_final_counts;   #counts against all taxa that we see often enough
    my %read_id2total
      ;    #Number of queries producing a classification (by batch and sample)
    do_taxon_counts(\@in_rd_fns, $org_pct_cutoff, 0, \%tax2path,
        \%summary_taxa, \%read_std_counts, \%read_final_counts,
        \%read_id2total);

    my %hit_std_counts;      #counts against taxa we always count
    my %hit_final_counts;    #counts against all taxa that we see often enough
    my %hit_id2total
      ;    #Number of queries producing a classification (by batch and sample)
    my %hit_taxon2max_aln;    #Longest alignment length we saw against a taxon
    do_taxon_counts(
        \@in_hit_fns,       $org_pct_cutoff, $virus_taxid,
        \%tax2path,         \%summary_taxa,  \%hit_std_counts,
        \%hit_final_counts, \%hit_id2total,  \%hit_taxon2max_aln
    );

    #Load friendly names from config file
    my %just_names;
    if ($c_config{Taxonomy}{taxon_name}) {
        tie(%just_names, 'Tie::IxHash');
        foreach my $item (@{ $c_config{Taxonomy}{taxon_name} }) {
            my ($id, $name) = split(/\,\s*/, $item);
            $just_names{$id} = $name;
        }
    }

    write_org_report(
        $local_ofn,        1,
        \%just_names,      \%summary_taxa,
        \%taxid2name,      \%tax2path,
        \%read_std_counts, \%read_final_counts,
        \%read_id2total
    );
    write_org_report(
        $local_Ofn,       0,
        \%just_names,     \%summary_taxa,
        \%taxid2name,     \%tax2path,
        \%hit_std_counts, \%hit_final_counts,
        \%hit_id2total,   \%hit_taxon2max_aln
    );

#Add a sample name and readable taxon info to the read details files, concatenate and compress.
    open my $dfh, "|gzip -c>$local_Dfn"
      or die
"Unable to open file $local_Dfn for writing with gzip ($!) on $host. Stopped";
    print {$dfh} "Sample\tBatch\tReadID\tTaxonID\tTaxonName\tHitAlignment\n";
    foreach my $fn (@in_det_fns) {
        (my $smpl = $fn) =~ s/\/[^\/]*$//;
        $smpl =~ s/.*\///;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($batch, $rd, $taxon, $aln) = split(/\t/, $line);
            my $name = taxid2readable_name($taxon, \%just_names, \%taxid2name,
                \%tax2path);
            my @out = ($smpl, $batch, $rd, $taxon, $name, $aln);
            print {$dfh} join("\t", @out), "\n";
        }
        close $fh;
    }
    close $dfh;

    #move output file to final location
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!)\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }
    if ($local_Ofn ne $opt_O) {
        if (!$s3_out) {
            move($local_Ofn, $opt_O)
               or die "Unable to move to $opt_O ($!)\nStopped";
        }
        else {
            general_copy($local_Ofn, $opt_O);
        }
    }
    if ($local_Dfn ne $opt_D) {
        if (!$s3_out) {
            move($local_Dfn, $opt_D)
               or die "Unable to move to $opt_D ($!)\nStopped";
        }
        else {
            general_copy($local_Dfn, $opt_D);
        }
    }
    exit;
}    #final_org
elsif ($opt_T eq 'count_blast_matches') {

 #$0  count_blast_matches -o fn -D fn  -c cfg -s sel -S crit [n 1]  in_dn

    my $in_dn = shift;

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

        #copy them all down locally before reading
        my $local_merge_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        general_copy("$in_dn/", $local_merge_dn, 1);
        $in_dn = $local_merge_dn;
    }

    my $path_idx = $c_config{Taxonomy}{tax_db_paths};
    if (!$path_idx) {
        die "tax_db_paths must be specified in config file. Stopped";
    }

    my $local_ofn;
    my $local_Dfn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;

        (undef, $odn, undef) = File::Spec->splitpath($opt_D);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Dfn = $opt_D;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmp2_fh, $tmp2_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp2_fh;
        $local_Dfn = $tmp2_fn;
    }

    open my $dfh, '>', $local_Dfn
      or die
      "Unable to open file $local_Dfn for writing ($!) on $host. Stopped";

    #Record the ids of all hits and the number of times we hit them
    my %counts;

#Only count single top hit per query
#-outfmt '6 qseqid sseqid mismatch gaps pident length qcovhsp qstart qend qlen sstart send slen'
    my %seen;

    my (
        $min_abs_len,     $min_abs_pid,       $min_overlap_len,
        $min_overlap_pid, $min_shortest_plen, $min_shortest_pid
    );
    foreach my $sel (split(/;/, $opt_S)) {
        if ($sel =~ m/^ABSLEN=(\d+),(\d+)$/) {
            ($min_abs_len, $min_abs_pid) = ($1, $2);
        }
        elsif ($sel =~ m/^OVERLAP=(\d+),(\d+)$/) {
            ($min_overlap_len, $min_overlap_pid) = ($1, $2);
        }
        elsif ($sel =~ m/^SHORTEST=(\d+),(\d+)$/) {
            ($min_shortest_plen, $min_shortest_pid) = ($1, $2);
        }
        else {
            die "Unexpected criterion $sel from -S $opt_S\nStopped";
        }
    }
    #We've got blast+ results and we can use the new overlap ind shorter
    #identity options
    foreach my $fn (glob("$in_dn/*")) {
        open my $fh, '<', $fn
          or die
          "Unable to open file $fn for reading ($!) on $host. Stopped";
      LINE:
        while (my $line = <$fh>) {
            chomp $line;
            my (
                $q,       $s,       $mis, $gap, $pid,
                $aln_len, $qcovhsp, $q_s, $q_e, $q_len,
                $s_s,     $s_e,     $s_len
            ) = split(/\t/, $line);
            next LINE if ($seen{$q});
            $seen{$q} = 1;

            my $match = 0;
            if (    $min_abs_len
                and $aln_len >= $min_abs_len
                and $pid >= $min_abs_pid)
            {
                $match = 1;
            }
            elsif (
                    $min_overlap_len
                and $aln_len >= $min_overlap_len
                and $pid >= $min_overlap_pid
                and (  $q_e == $q_len and $s_s == 1
                    or $s_e == $s_len and $q_s == 1)
              )
            {
               $match = 1
            } elsif ($min_shortest_plen) {
                my $min_len = $min_shortest_plen/100 * min($s_len, $q_len);
                if ($aln_len >= $min_len and $pid >= $min_shortest_pid) {
                    $match = 1;
                }
            }

            if ($match) {
                my $batch = 'no_longer_used';

                #Parse multiplier out of query name and apply
                my $multiplier = 1;
                if ($q =~ m/_x(\d+)$/) {
                    $multiplier = $1;
                }
                $counts{$batch}{$s}{total} += $multiplier;
                $counts{$batch}{$s}{unique}++;

                ($s_e, $s_s) = ($s_s, $s_e) if ($s_e < $s_s);
                print {$dfh} "$batch\t$q\t$s:$s_s-$s_e\n";

            }
        }
        close $fh;
    }
    close $dfh;

    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";

    #Now what we do depends on the report format
    #For rrna we summarize by taxon, organelle and rRNA type
    my $report_style = $c_config{$opt_s}{report} || 'simple';
    if ($report_style eq 'rrna') {
        tie my %tax2path, 'CDB_File', $path_idx
          or die "Unable to tie to $path_idx ($!) on $host. Stopped";
        make_rrna_report($c_config{$opt_s}, \%counts, \%tax2path, $ofh);
    }
    else {
        #Simple count of hits
        foreach my $batch (keys %counts) {
            foreach my $hit (keys %{ $counts{$batch} }) {
                print {$ofh}
"$hit\t$counts{$batch}{$hit}{unique}\t$counts{$batch}{$hit}{total}\t$batch\n";
            }
        }
    }

    close $ofh;

    #move output files to final locations
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!)\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }

    if ($local_Dfn ne $opt_D) {
        if (!$s3_out) {
            move($local_Dfn, $opt_D)
               or die "Unable to move to $opt_D ($!)\nStopped";
        }
        else {
            general_copy($local_Dfn, $opt_D);
        }
    }
    exit;

}
elsif ($opt_T eq 'poly_report') {

    #$0  poly_report -o fn -D fn -s fn -c cfg -C cfg in_dn
    my $in_dn = shift;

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

        #copy them all down locally before reading
        my $local_data_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        general_copy("$in_dn/", $local_data_dn, 1);
        $in_dn = $local_data_dn;
    }

    #-s fn (fetch_stats file) may be S3 based, check and localize if necessary
    my $local_fetch_stats_fn;
    if ($opt_s =~ m/^s3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        general_copy($opt_s, $tmp_fn);
        $local_fetch_stats_fn = $tmp_fn;
    }
    else {
        $local_fetch_stats_fn = $opt_s;
    }

    my $local_ofn;
    my $local_Dfn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;

        (undef, $odn, undef) = File::Spec->splitpath($opt_D);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Dfn = $opt_D;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmp2_fh, $tmp2_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp2_fh;
        $local_Dfn = $tmp2_fn;
    }

    #Read in appropriate fetch_stats so that we can calculate percentages
    my %smpl_batch2fetched;
    {
        my $fn = $local_fetch_stats_fn;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        my $title_str = <$fh>;
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, $batch, $uniq, $tot) = split(/\t/, $line);
            if ($opt_u) {
                $smpl_batch2fetched{$smpl}{$batch} = $tot;
            }
            else {
                $smpl_batch2fetched{$smpl}{$batch} = $uniq;
            }
        }
    }

    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";

    my @titles;
    foreach my $fn (glob("$in_dn/*")) {
        next if ($fn =~ m/read_details.txt/);
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        my $title_str = <$fh>;
        if (!@titles) {
            chomp $title_str;
            $title_str =~ s/^#//;
            @titles = ('#Sample', split(/\t/, $title_str));
            push @titles, 'CountPercentage';
            print {$ofh} join("\t", @titles), "\n";
        }
        (my $smpl = $fn) =~ s/.*\///;
        while (my $line = <$fh>) {
            chomp $line;
            my ($batch, $rec_type, $base, $value, $cnt) =
              split(/\t/, $line);
            my $total = $smpl_batch2fetched{$smpl}{$batch};
            my $pct   = 0;
            if ($total) {
                $pct = ($cnt / $total) * 100;
            }
            print {$ofh}
              "$smpl\t$batch\t$rec_type\t$base\t$value\t$cnt\t$pct\n";
        }
        close $fh;
    }
    close $ofh;

    open my $dfh, "|gzip -c >$local_Dfn"
      or die
"Unable to open file $local_Dfn for writing with gzip ($!) on $host. Stopped";

    @titles = ();
    foreach my $fn (glob("$in_dn/*_read_details.txt")) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        my $title_str = <$fh>;
        if (!@titles) {
            chomp $title_str;
            $title_str =~ s/^#//;
            @titles = ('#Sample', split(/\t/, $title_str));
            print {$dfh} join("\t", @titles), "\n";
        }
        (my $smpl = $fn) =~ s/.*\///;
        while (my $line = <$fh>) {
            print {$dfh} "$smpl\t$line";
        }
        close $fh;
    }
    close $dfh;

    #move output files to final location
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!)\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }
    if ($local_Dfn ne $opt_D) {
        if (!$s3_out) {
            move($local_Dfn, $opt_D)
               or die "Unable to move to $opt_D ($!)\nStopped";
        }
        else {
            general_copy($local_Dfn, $opt_D);
        }
    }
    exit;
}
elsif ($opt_T eq 'final_id_report') {

    #$0  final_id_report -o fn -c cfg -s fn [-t] in_fn det_fn
    my $in_fn     = shift;
    my $det_in_fn = shift;

    my $path_idx = $c_config{Taxonomy}{tax_db_paths};
    if (!$path_idx) {
        die "tax_db_paths must be specified in config file. Stopped";
    }
    my $tax_nm_cdb = $c_config{Taxonomy}{tax_db_names};
    if (!$tax_nm_cdb) {
        die "tax_db_names must be specified in config file. Stopped";
    }
    my $t2p_cdb_obj = tie my %tax2path, 'CDB_File', $path_idx
      or die "Unable to tie to $opt_p ($!) on $host. Stopped";
    my $t2n_cdb_obj = tie my %taxid2name, 'CDB_File', $tax_nm_cdb
      or die "Unable to tie to $opt_n ($!) on $host. Stopped";

    #in_fn is a file that is (currently) guaranteed to be FS accessible. The
    #filenames it contains, however, may be S3 based. We require, however,
    #that either all the input files be S3 based, or none of them.

    #Read the input file, and, if necessary, transfer all the files locally
    #(from S3).
    #
    my $s3_in = 0;
    my @in_fns;
    open my $fh, '<', $in_fn
      or die "Unable to open file $in_fn for reading ($!) on $host. Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        if ($line =~ m/^S3:/i) {
            $s3_in = 1;
        }
        push @in_fns, $line;
    }

    my @in_det_fns;
    open my $ifh, '<', $det_in_fn
      or die
      "Unable to open file $det_in_fn for reading ($!) on $host. Stopped";
    while (my $line = <$ifh>) {
        chomp $line;
        push @in_det_fns, $line;
    }

    my $s3_out = 0;
    if ($opt_o =~ m/^S3:/i) {
        $s3_out = 1;
    }

    if ($s3_in) {

        #copy them all down locally before merging
        my $local_rep_dn = tempdir(DIR => $local_dn, CLEANUP => 1);

        #Note that they need to have locally unique names!

        my @local_fns;
        foreach my $rfn (@in_fns) {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => 1,
                DIR    => $local_rep_dn
            );
            close $tmp_fh;
            general_copy($rfn, "$local_rep_dn/$tmp_fn");
            push @local_fns, "$local_rep_dn/$tmp_fn";
        }
        @in_fns = @local_fns;

        my @local_det_fns;
        foreach my $rfn (@in_det_fns) {
            my ($tmp_fh, $tmp_fn) = tempfile(
                UNLINK => 1,
                DIR    => $local_rep_dn
            );
            close $tmp_fh;
            general_copy($rfn, "$local_rep_dn/$tmp_fn");
            push @local_det_fns, "$local_rep_dn/$tmp_fn";
        }
        @in_det_fns = @local_det_fns;

    }

    #-s fn (fetch_stats file) may be S3 based, check and localize if necessary
    my $local_fetch_stats_fn;
    if ($opt_s =~ m/^s3:/i) {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        general_copy($opt_s, $tmp_fn);
        $local_fetch_stats_fn = $tmp_fn;
    }
    else {
        $local_fetch_stats_fn = $opt_s;
    }

    my $local_ofn;
    my $local_Dfn;
    if (!$s3_out) {

        #If we're not S3 based, make sure the output location exists.
        my (undef, $odn, undef) = File::Spec->splitpath($opt_o);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_ofn = $opt_o;

        (undef, $odn, undef) = File::Spec->splitpath($opt_D);
        if (!-d $odn) {
            mkpath($odn);
        }
        $local_Dfn = $opt_D;
    }
    else {
        my ($tmp_fh, $tmp_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp_fh;
        $local_ofn = $tmp_fn;

        my ($tmp2_fh, $tmp2_fn) = tempfile(
            UNLINK => 1,
            DIR    => $local_dn
        );
        close $tmp2_fh;
        $local_Dfn = $tmp2_fn;
    }

    #Read in appropriate fetch_stats so that we can calculate percentages
    my %smpl_batch2fetched;
    {
        my $fn = $local_fetch_stats_fn;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        my $title_str = <$fh>;
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, $batch, $uniq, $tot) = split(/\t/, $line);
            $smpl_batch2fetched{$smpl}{$batch}{unique} = $uniq;
            $smpl_batch2fetched{$smpl}{$batch}{total}  = $tot;
        }
    }

    #Scheme:
    #   Read all the counts files and record the total number of counts
    #   for each class.
    #   Translate any with a 'Taxon:' key into readable names.
    my %counts_by_class;
    my %all_samples;

    foreach my $fn (@in_fns) {
        (my $id = $fn) =~ s/.*\///;
        $id =~ s/\.counts//;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($class_str, $uniq_cnt, $tot_cnt, $batch) = split(/\t/, $line);
            if ($class_str =~ m/^([^:]+):(.*)/) {
                my ($class, $sub_class) = ($1, $2);
                $sub_class ||= 'null';
                $counts_by_class{$class}{$sub_class}{$id}{$batch}{unique} +=
                  $uniq_cnt;
                $counts_by_class{$class}{$sub_class}{$id}{$batch}{total} +=
                  $tot_cnt;
            }
            else {
                #Here we've just got hit ids that we are counting, no
                #class:sub-class
                $counts_by_class{Hits}{$class_str}{$id}{$batch}{unique} +=
                  $uniq_cnt;
                $counts_by_class{Hits}{$class_str}{$id}{$batch}{total} +=
                  $tot_cnt;
            }
            $all_samples{$id}{$batch} = 1;
        }
        close $fh;
    }

    #Load friendly names from config file
    my %just_names;
    if ($c_config{Taxonomy}{taxon_name}) {
        tie(%just_names, 'Tie::IxHash');
        foreach my $item (@{ $c_config{Taxonomy}{taxon_name} }) {
            my ($id, $name) = split(/\,\s*/, $item);
            $just_names{$id} = $name;
        }
    }

    #We only want to report the top N, hits as likely to be the most
    #informative, so we go through all the samples and batches and pick the
    #top N from each sample/batch. Anything other than this is summarized as
    #'Other'. Of course, if something is already 'Other' it can't be one of
    #our top hits.
    #All prioritization is based on unique counts (should it be?)
    my %top_n_class_subclass;
    my $top_n = 10;
    foreach my $sample (keys %all_samples) {
        foreach my $batch (keys %{ $all_samples{$sample} }) {
            my @all_cnts;
            foreach my $class (keys %counts_by_class) {
                foreach my $sub_class (keys %{ $counts_by_class{$class} }) {
                    if ($sub_class ne 'Other') {
                        push @all_cnts,
                          $counts_by_class{$class}{$sub_class}{$sample}
                          {$batch}{unique} || 0;
                    }
                }
            }
            my $min_value;
            if ($#all_cnts >= $top_n) {
                $min_value = (sort { $a <=> $b } @all_cnts)[ -$top_n ];
            }
            else {
                $min_value = min(@all_cnts);
            }
            foreach my $class (keys %counts_by_class) {
                foreach my $sub_class (keys %{ $counts_by_class{$class} }) {
                    if (
                        $sub_class ne 'Other'
                        and (
                            (
                                $counts_by_class{$class}{$sub_class}{$sample}
                                {$batch}{unique} || 0
                            ) >= $min_value
                        )
                      )
                    {
                        $top_n_class_subclass{$class}{$sub_class} = 1;
                    }
                }
            }
        }
    }

    open my $ofh, '>', $local_ofn
      or die
      "Unable to open file $local_ofn for writing ($!) on $host. Stopped";

    print {$ofh} "Sample\tBatch\tClass\tSubClass\t"
      . "UniqueSeqCounts\tUniqueSeqPercent\t"
      . "TotalSeqCounts\tTotalSeqsPercent\n";
    foreach my $sample (keys %all_samples) {
        foreach my $batch (keys %{ $all_samples{$sample} }) {
            my @out          = ($sample, $batch);
            my $unique_total = $smpl_batch2fetched{$sample}{$batch}{unique};
            my $total_total  = $smpl_batch2fetched{$sample}{$batch}{total};
            foreach my $class (keys %counts_by_class) {
                my $other_unique = 0;
                my $other_total  = 0;
              SUBCLASS:
                foreach my $sub_class (keys %{ $counts_by_class{$class} }) {
                    my $uniq_cnt =
                      ($counts_by_class{$class}{$sub_class}{$sample}{$batch}
                          {unique} || 0);
                    my $tot_cnt =
                      ($counts_by_class{$class}{$sub_class}{$sample}{$batch}
                          {total} || 0);
                    next SUBCLASS if (!$uniq_cnt);
                    if (!$top_n_class_subclass{$class}{$sub_class}) {
                        $other_unique += $uniq_cnt;
                        $other_total  += $tot_cnt;
                        next SUBCLASS;
                    }
                    my $sub_class_name = $sub_class;
                    if ($sub_class eq 'null') {
                        $sub_class_name = 'None';
                    }
                    #elsif ($class eq 'Taxon') {
                    #    $sub_class_name = $taxid2name{$sub_class};
                    #    $sub_class_name =~ s/\t.*//;
                    #    if ($just_names{$sub_class}) {

                            #Override name with common name if we can
                    #        $sub_class_name = $just_names{$sub_class};
                    #    }
                    #    if ($sub_class_name) {
                    #        $sub_class_name = "$sub_class_name($sub_class)";
                    #    }
                    #    else {
                    #        $sub_class_name = "unknown($sub_class)";
                    #    }
                    #}
                    my ($uniq_pct, $tot_pct) = (0, 0);
                    if ($unique_total) {
                        $uniq_pct = 100 * $uniq_cnt / $unique_total;
                    }
                    if ($total_total) {
                        $tot_pct = 100 * $tot_cnt / $total_total;
                    }
                    print {$ofh} "$sample\t$batch\t$class\t$sub_class_name\t"
                      . "$uniq_cnt\t$uniq_pct\t$tot_cnt\t$tot_pct\n";
                }
                if ($other_unique) {
                    my ($uniq_pct, $tot_pct) = (0, 0);
                    if ($unique_total) {
                        $uniq_pct = 100 * $other_unique / $unique_total;
                    }
                    if ($total_total) {
                        $tot_pct = 100 * $other_total / $total_total;
                    }
                    print {$ofh} "$sample\t$batch\t$class\tOther\t"
                      . "$other_unique\t$uniq_pct\t$other_total\t$tot_pct\n";
                }
            }
        }
    }
    close $ofh;

    #Concatenate all the read detail files, adding sample as an initial column
    open my $dfh, "|gzip -c >$local_Dfn"
      or die
"Unable to open file $local_Dfn for writing with gzip ($!) on $host. Stopped";
    print {$dfh} "Sample\tBatch\tReadID\tHitAlignment\n";

    foreach my $fn (@in_det_fns) {
        (my $id = $fn) =~ s/.*\///;
        $id =~ s/\..*//;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            print {$dfh} "$id\t$line";
        }
        close $fh;
    }
    close $dfh;

    #move output files to final locations
    if ($local_ofn ne $opt_o) {
        if (!$s3_out) {
            move($local_ofn, $opt_o)
               or die "Unable to move to $opt_o ($!)\nStopped";
        }
        else {
            general_copy($local_ofn, $opt_o);
        }
    }

    if ($local_Dfn ne $opt_D) {
        if (!$s3_out) {
            move($local_Dfn, $opt_D)
               or die "Unable to move to $opt_D ($!)\nStopped";
        }
        else {
            general_copy($local_Dfn, $opt_D);
        }
    }
    exit;
}
else {
    die "Impossible to get here. Stopped";
}
exit;

sub make_rrna_report {
    my ($c_href, $cnt_href, $t2p_href, $ofh) = @_;

    #Load summary_taxa from config
    my %summary_taxa;
    if ($c_href->{summary_taxon}) {
        tie(%summary_taxa, 'Tie::IxHash');
        foreach my $item (@{ $c_href->{summary_taxon} }) {
            my ($id, $name) = split(/\,\s*/, $item);
            $summary_taxa{$id} = $name;
        }
    }

    tie my %gi2info, 'CDB_File', $c_href->{db_idx}
      or die "Unable to tie to $c_href->{db_idx} ($!) on $host. Stopped";

    foreach my $batch (keys %$cnt_href) {
        my %tax_cnts;
        my %org_cnts;
        my %type_cnts;
        foreach my $id (keys %{ $cnt_href->{$batch} }) {
            my $uniq_cnt = $cnt_href->{$batch}{$id}{unique};
            my $tot_cnt  = $cnt_href->{$batch}{$id}{total};
            my $info     = $gi2info{$id};
            my ($taxa_lref, $organelle, $r_type) =
              id2classes($info, \%summary_taxa, $t2p_href);
            foreach my $tax (@$taxa_lref) {
                $tax_cnts{$tax}{unique} += $uniq_cnt;
                $tax_cnts{$tax}{total}  += $tot_cnt;
            }
            $org_cnts{$organelle}{unique} += $uniq_cnt if ($organelle);
            $org_cnts{$organelle}{total}  += $tot_cnt  if ($organelle);
            $type_cnts{$r_type}{unique}   += $uniq_cnt if ($r_type);
            $type_cnts{$r_type}{total}    += $tot_cnt  if ($r_type);
        }

        foreach my $tax (keys %tax_cnts) {
            print {$ofh}
"Taxon:$tax\t$tax_cnts{$tax}{unique}\t$tax_cnts{$tax}{total}\t$batch\n";
        }
        foreach my $org (keys %org_cnts) {
            print {$ofh}
"Organelle:$org\t$org_cnts{$org}{unique}\t$org_cnts{$org}{total}\t$batch\n";
        }
        foreach my $type (keys %type_cnts) {
            print {$ofh}
"rRNA Type:$type\t$type_cnts{$type}{unique}\t$type_cnts{$type}{total}\t$batch\n";
        }
    }
}

#Look up an id's taxon(s), organelle, and rna_type and return
sub id2classes {
    my ($info, $sum_tax_href, $t2p_href) = @_;

    my %ret_taxa      = ();
    my $ret_organelle = '';
    my $ret_r_type    = '';
    if ($info) {
        my ($m_type, $target_tax, $tax, $organelle, $r_type) =
          split(/\t/, $info);
        $ret_organelle = $organelle if ($organelle);
        $ret_r_type    = $r_type    if ($r_type);

        my @full_path = reverse split(/\t/, $t2p_href->{$target_tax} || '');
        my $found = 0;
        foreach my $tax (keys %$sum_tax_href) {
            if (grep { $tax == $_ } @full_path) {
                $ret_taxa{$tax} = 1;
                $found = 1;
            }
        }
        if (!$found) {
            $ret_taxa{Other} = 1;
        }
    }
    return ([ keys %ret_taxa ], $ret_organelle, $ret_r_type);
}

#Return true if the second taxon id is included within the first
#That is, human is included within primate but rodent is not.
sub taxonomy_includes {
    my ($class, $test, $t2p_href) = @_;

    my @test_path = split(/\t/, $t2p_href->{$test} || '');
    if (grep { $_ == $class } @test_path) {
        return 1;
    }
    else {
        return 0;
    }
}

sub reconcile_taxonomies {
    my ($rec_meth, $target_taxon, @leaf_taxa, $t2p_href) = @_;

    my @shared_path;

    #First check if one of the possibilities is the target taxon
    if ($target_taxon and $target_taxon ne 'NONE') {

        #Is it a leaf?
        if (grep { $_ == $target_taxon } @leaf_taxa) {
            return $target_taxon;
        }

        #Or maybe it's one of our ancestral taxa?
        foreach my $tax (@leaf_taxa) {
            my @path = split(/\t/, $t2p_href->{$tax} || '');
            next if (!@path);
            if (grep { $_ == $target_taxon } @path) {
                return $target_taxon;
            }
        }
    }

    #Not our target taxon, fall back on other methods.
    if ($rec_meth eq 'random') {

        #Pick randomly
        my $i = int(rand($#leaf_taxa));
        return $leaf_taxa[$i];
    }

  TAXON:
    foreach my $tax (@leaf_taxa) {
        my @path = split(/\t/, $t2p_href->{$tax} || '');
        next if (!@path);
        next
          if (grep { $_ == $unclassified_taxid or $_ == $other_seqs_taxid }
            @path);

        if (!@shared_path) {
            @shared_path = @path;
            next TAXON;
        }

        my @new_shared;
      SHARED:
        foreach my $i (0 .. $#shared_path) {
            if ($path[$i] and $path[$i] == $shared_path[$i]) {
                push @new_shared, $path[$i];
            }
            else {
                last SHARED;
            }
        }
        @shared_path = @new_shared;
    }

    return $shared_path[-1];
}

sub do_taxon_counts {
    my (
        $in_fns_lref,   $org_pct_cutoff, $always_keep_tax_id,
        $tax2path_href, $sum_tax_href,   $std_cnt_href,
        $fin_cnt_href,  $id2total_href,  $id2max_len_href
    ) = @_;

    my %tree;

#We need to keep track of leaves, but something that is a leaf in one sample
#may be internal in another. We mark a node as a leaf if it is terminal in any
#sample and later we remove the mark if it is internal to any of the other potential
#leaves.
    my %leaves;

   #Record the total number of counts for each sample and the number of counts
   #for every counted taxon. We record counts against both the node where they
   #were reported and against all parent nodes.
    foreach my $fn (@$in_fns_lref) {
        (my $id = $fn) =~ s/\/[^\/]*$//;
        $id =~ s/.*\///;
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading ($!) on $host. Stopped";
        while (my $line = <$fh>) {
            chomp $line;
            my ($uniq_cnt, $tot_cnt, $tax, $max_len, $batch);

            #If we're given id2max_len_href then we're reading a hit based
            #file and have a max aln len column. Otherwise it is read based
            #and does not have this column
            #Also, read based has unique and total counts, hit has just unique
            #counts.
            if ($id2max_len_href) {
                ($uniq_cnt, $tax, $max_len, $batch) = split(/\t/, $line);
            }
            else {
                ($uniq_cnt, $tot_cnt, $tax, $batch) = split(/\t/, $line);
            }
            $batch ||= 'unknown';

        #We do our counts in two different ways. First, we count against a set
        #of standard categories. These are all those in summary_taxa and
        #the target taxon and not the target taxon. Second, we count in a
        #general tree based way that allows for emergent detail.

            my @full_path = reverse split(/\t/, $tax2path_href->{$tax} || '');

            #Standard Counts
            if ($opt_t and $opt_t ne 'NONE') {
                if (grep { $opt_t == $_ } @full_path) {
                    $std_cnt_href->{$id}{$batch}{target}{unique} += $uniq_cnt;
                    $std_cnt_href->{$id}{$batch}{target}{total}  += $tot_cnt
                      if ($tot_cnt);

                    if ($max_len) {
                        $id2max_len_href->{$id}{$batch}{target} =
                          max(($id2max_len_href->{$id}{$batch}{target} || 0),
                            $max_len);
                    }

                }
                else {
                    $std_cnt_href->{$id}{$batch}{not_target}{unique} +=
                      $uniq_cnt;
                    $std_cnt_href->{$id}{$batch}{not_target}{total} +=
                      $tot_cnt
                      if ($tot_cnt);
                    if ($max_len) {
                        $id2max_len_href->{$id}{$batch}{not_target} = max(
                            ($id2max_len_href->{$id}{$batch}{not_target}
                                  || 0),
                            $max_len
                        );
                    }
                }
            }
            foreach my $tax (keys %$sum_tax_href) {
                if (grep { $tax == $_ } @full_path) {
                    $std_cnt_href->{$id}{$batch}{$tax}{unique} += $uniq_cnt;
                    $std_cnt_href->{$id}{$batch}{$tax}{total}  += $tot_cnt
                      if ($tot_cnt);
                    if ($max_len) {
                        $id2max_len_href->{$id}{$batch}{$tax} =
                          max(($id2max_len_href->{$id}{$batch}{$tax} || 0),
                            $max_len);
                    }
                }
            }

            #Tree based counts
            $leaves{$tax} = 1;

            #Note that the path includes the leaf node
            my %children = ($tax, 1);
            foreach my $parent (@full_path) {
                $tree{$parent}{unique_counts}{$id}{$batch} += $uniq_cnt;
                $tree{$parent}{total_counts}{$id}{$batch}  += $tot_cnt
                  if ($tot_cnt);
                if ($max_len) {
                    $tree{$parent}{max_len}{$id}{$batch} =
                      max(($tree{$parent}{max_len}{$id}{$batch} || 0),
                        $max_len);
                }
                next if ($parent == $tax);
                foreach my $child (keys %children) {
                    $tree{$parent}{children}{$child} = 1;
                }

# warn "Leaf $tax: Children for $parent are ", join(',', keys %children), "\n";
                $children{$parent} = 1;
            }
            $id2total_href->{$id}{$batch}{unique_counts} += $uniq_cnt;
            $id2total_href->{$id}{$batch}{total_counts}  += $tot_cnt
              if ($tot_cnt);
        }
        close $fh;
    }

   #Now we need to remove any leaves that turned out to be internal in another
   #sample. That is, they have children.
    foreach my $leaf (keys %leaves) {
        if ($tree{$leaf}{children}) {
            delete $leaves{$leaf};
        }
    }

 #Once we've reported on a child taxon, we mark all its parents as 'other',
 #then if we report counts on one of the parents it will be reported as 'other
 #X' to record that it is not a count for the entire sub-tree.
    my %other_taxa;

#Repeatedly find the leaf node with the highest max counts (by sample). If this
#is big enough to meet our minimum or is in the required list report it. Otherwise,
#delete it
    my $done = 0;
    while (!$done) {
        my $max_global_pct = 0;
        my $max_leaf;
        foreach my $leaf (keys %leaves) {
            my @all_samples = keys %{ $tree{$leaf}{unique_counts} };
            my $max_pct     = 0;
            foreach my $sample (@all_samples) {
                my $max_batch_pct = max(
                    map {
                        $tree{$leaf}{unique_counts}{$sample}{$_} /
                          $id2total_href->{$sample}{$_}{unique_counts}
                      }
                      keys %{ $tree{$leaf}{unique_counts}{$sample} }
                );
                $max_pct = $max_batch_pct if ($max_batch_pct > $max_pct);
            }

            #warn "max_pct for $leaf is $max_pct\n";
            if ($max_pct > $max_global_pct) {
                $max_global_pct = $max_pct;
                $max_leaf       = $leaf;
            }
        }
        if (!$max_leaf) {

            #No leaves left
            $done = 1;
        }
        else {

        #We have the biggest leaf, but it may not make our cut-off requirement
            my @parents = split(/\t/, $tax2path_href->{$max_leaf} || '');

            #For hit based analysis of very small genomes (Viruses) we don't
            #want to require the org_pct_cutoff because we will usually cover
            #the entire genome and hence have a single, long 'hit alignment'
            #which is unlikely to meet our pct_cutoff. Special case this.
            if (   !$always_keep_tax_id
                or !(grep { $_ == $always_keep_tax_id } @parents))
            {
                #Climb the tree until we do exceed the cut-off
                my $p_index = -2;
                while ($max_leaf and $max_global_pct < $org_pct_cutoff) {
                    $max_leaf = $parents[ $p_index-- ];
                    if ($max_leaf) {
                        my @all_samples =
                          keys %{ $tree{$max_leaf}{unique_counts} };
                        foreach my $sample (@all_samples) {
                            my $max_batch_pct = max(
                                map {
                                    $tree{$max_leaf}{unique_counts}{$sample}
                                      {$_} /
                                      $id2total_href->{$sample}{$_}
                                      {unique_counts}
                                  }
                                  keys %{
                                    $tree{$max_leaf}{unique_counts}{$sample}
                                  }
                            );
                            $max_global_pct = $max_batch_pct
                              if ($max_batch_pct > $max_global_pct);
                        }
                    }
                }
            }
        }

        if (!$max_leaf) {
            $done = 1;

            #Climbed to root without exceeding our reporting requirement.
        }
        else {
      #Now we have a node that we want to report on, record it in final_counts
      #and then remove it from our tree.
            $fin_cnt_href->{$max_leaf} = {
                unique_counts => $tree{$max_leaf}{unique_counts},
                total_counts  => $tree{$max_leaf}{total_counts},
                max_len       => $tree{$max_leaf}{max_len},
                max_pct       => $max_global_pct,
                other         => $other_taxa{$max_leaf} || 0,
            };
            my @children = keys %{ $tree{$max_leaf}{children} };
            delete @leaves{@children};
            delete $leaves{$max_leaf};
            delete @tree{@children};

         #We also need to delete its counts from all parent nodes and mark all
         #of them as 'other' nodes
            my @parents = split(/\t/, $tax2path_href->{$max_leaf} || '');
            pop @parents;    #discard current node
            foreach my $parent (@parents) {
                foreach my $id (keys %$id2total_href) {
                    foreach my $batch (keys %{ $id2total_href->{$id} }) {
                        $tree{$parent}{unique_counts}{$id}{$batch} -=
                          ($tree{$max_leaf}{unique_counts}{$id}{$batch} || 0);
                        $tree{$parent}{total_counts}{$id}{$batch} -=
                          ($tree{$max_leaf}{total_counts}{$id}{$batch} || 0);
                    }
                }
                $other_taxa{$parent} = 1;
            }

            #now we can finally delete this node
            delete $tree{$max_leaf};
        }
    }
}

sub write_org_report {
    my (
        $ofn,               $read_based,      $names_href,
        $summary_taxa_href, $taxid2name_href, $tax2path_href,
        $std_cnts_href,     $final_cnts_href, $id2total_href,
        $id2max_len_href
    ) = @_;

    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!) on $host. Stopped";

    if ($read_based) {

        #read based
        print {$ofh} join("\t",
            'Sample',                  'Batch',
            'CountClass',              'TaxonID',
            'OrganismName',            'UniqueSequencesClassified',
            'UniquePercentClassified', 'TotalReadsClassified',
            'TotalPercentClassified',  'AllUniqueSeqsClassified',
            'AllReadsClassified'),
          "\n";
    }
    else {
        #hit based
        print {$ofh} join("\t",
            'Sample',            'Batch',        'CountClass',
            'TaxonID',           'OrganismName', 'NumberClassified',
            'PercentClassified', 'MaxAlnLength', 'TotalUniqueHits'),
          "\n";
    }
    foreach my $sample (keys %$id2total_href) {
        foreach my $batch (keys %{ $id2total_href->{$sample} }) {
            my @out = ($sample, $batch);
            my $unique_seqs_total =
              $id2total_href->{$sample}{$batch}{unique_counts};
            my $total_seqs_total =
              $id2total_href->{$sample}{$batch}{total_counts};

            #Target and NotTarget
            if ($opt_t and $opt_t ne 'NONE') {

                #get readable name w/out full classification path
                my $name =
                  taxid2readable_name($opt_t, $names_href, $taxid2name_href);
                my $uniq_num =
                  $std_cnts_href->{$sample}{$batch}{target}{unique} || 0;
                my $uniq_pct =
                  sprintf('%.2f', 100 * $uniq_num / $unique_seqs_total);
                my @t_out =
                  (@out, 'Target', $opt_t, $name, $uniq_num, $uniq_pct);
                if ($read_based) {
                    my $tot_num =
                      $std_cnts_href->{$sample}{$batch}{target}{total} || 0;
                    my $tot_pct =
                      sprintf('%.2f', 100 * $tot_num / $total_seqs_total);
                    push @t_out, $tot_num, $tot_pct, $unique_seqs_total,
                      $total_seqs_total;
                }
                else {
                    my $max_len =
                      $id2max_len_href->{$sample}{$batch}{target} || 0;
                    push @t_out, $max_len, $unique_seqs_total;
                }
                print {$ofh} join("\t", @t_out), "\n";

                $uniq_num =
                  $std_cnts_href->{$sample}{$batch}{not_target}{unique} || 0;
                $uniq_pct =
                  sprintf('%.2f', 100 * $uniq_num / $unique_seqs_total);
                @t_out = (@out, 'Target', -$opt_t, "Not $name", $uniq_num,
                    $uniq_pct);
                if ($read_based) {
                    my $tot_num =
                      $std_cnts_href->{$sample}{$batch}{not_target}{total}
                      || 0;
                    my $tot_pct =
                      sprintf('%.2f', 100 * $tot_num / $total_seqs_total);
                    push @t_out, $tot_num, $tot_pct, $unique_seqs_total,
                      $total_seqs_total;
                }
                else {
                    my $max_len =
                      $id2max_len_href->{$sample}{$batch}{not_target} || 0;
                    push @t_out, $max_len, $unique_seqs_total;
                }
                print {$ofh} join("\t", @t_out), "\n";
            }

            #SummaryTaxa
            foreach my $sum_tax (keys %$summary_taxa_href) {

                #use the name specified in summary_taxa
                my $name = "All $summary_taxa_href->{$sum_tax}";
                my $uniq_num =
                  $std_cnts_href->{$sample}{$batch}{$sum_tax}{unique} || 0;
                my $tot_num =
                  $std_cnts_href->{$sample}{$batch}{$sum_tax}{total} || 0;
                next if (!$uniq_num);
                my $uniq_pct =
                  sprintf('%.2f', 100 * $uniq_num / $unique_seqs_total);
                my @t_out = (@out, 'SummaryTaxa', $sum_tax, $name, $uniq_num,
                    $uniq_pct);
                if ($read_based) {
                    my $tot_pct =
                      sprintf('%.2f', 100 * $tot_num / $total_seqs_total);
                    push @t_out, $tot_num, $tot_pct, $unique_seqs_total,
                      $total_seqs_total;
                }
                else {
                    my $max_len =
                      $id2max_len_href->{$sample}{$batch}{$sum_tax} || 0;
                    push @t_out, $max_len, $unique_seqs_total;
                }
                print {$ofh} join("\t", @t_out), "\n";

            }

            #Individual taxa that exceed the minimum (default 1%)
            my @ordered_taxa = sort {
                $final_cnts_href->{$b}{max_pct}
                  <=> $final_cnts_href->{$a}{max_pct}
              }
              keys %$final_cnts_href;
            foreach my $taxon (@ordered_taxa) {

                #get readable name with full classification path
                my $name =
                  taxid2readable_name($taxon, $names_href, $taxid2name_href,
                    $tax2path_href);
                if ($final_cnts_href->{$taxon}{other}) {
                    $name = "Other $name";
                }
                my $uniq_num =
                  $final_cnts_href->{$taxon}{unique_counts}{$sample}{$batch}
                  || 0;
                my $uniq_pct =
                  sprintf('%.2f', 100 * $uniq_num / $unique_seqs_total);
                my @t_out = (@out, 'ProminentTaxa', $taxon, $name, $uniq_num,
                    $uniq_pct);
                if ($read_based) {
                    my $tot_num =
                      $final_cnts_href->{$taxon}{total_counts}{$sample}
                      {$batch} || 0;
                    my $tot_pct =
                      sprintf('%.2f', 100 * $tot_num / $unique_seqs_total);
                    push @t_out, $tot_num, $tot_pct, $unique_seqs_total,
                      $total_seqs_total;
                }
                else {
                    my $max_len =
                      $final_cnts_href->{$taxon}{max_len}{$sample}{$batch}
                      || 0;
                    push @t_out, $max_len, $unique_seqs_total;
                }
                print {$ofh} join("\t", @t_out), "\n";

            }
        }
    }
    close $ofh;
}

sub taxid2readable_name {
    my ($taxid, $names_href, $taxid2name_href, $tax2path_href) = @_;

    my $name = $taxid2name_href->{$taxid} || '';
    $name =~ s/\t.*//;
    if ($names_href->{$taxid}) {

        #Override name with common name if we can
        $name = $names_href->{$taxid};
    }
    if ($taxid == 1) {

        #root taxon
        $name = 'Other';
    }

    #If we're given a path hash, add taxonomic classification
    if ($tax2path_href) {
        my @sum_names;
        my @path = split(/\t/, $tax2path_href->{$taxid} || '');
        pop @path;    #don't double name on the end
        foreach my $tax (keys %$names_href) {
            if (grep { $tax == $_ } @path) {
                push @sum_names, $names_href->{$tax};
            }
        }
        if (@sum_names) {
            $name = join(':', @sum_names, $name);
        }
    }
    return $name || 'unknown';
}

#
#Given a sequence and a minimum length, return a set of triples where each
#triple is:
#   -Base,
#   -The proportion of the full sequence length for the longest homo-polymer of this base
#      Proportion is reported to single decimal point resolution (.1,.2,.3, etc)
#   -The length of this longest homopolymer
#Only report if the length is greater than min_homo_polymer_length (currently
#5)
sub find_homo_polymers {
    my $seq = shift;
    my $min_length =
      shift;    #Don't report at all if the min length is < min_length

    my $total_len = length($seq);
    my @results;
    foreach my $base ('N', 'A', 'T', 'C', 'G') {
        if ($seq =~ m/(${base}{$min_length,})/) {
            my $len = length($1);
            my $prop = sprintf('%.1f', $len / $total_len);
            push @results, [ $base, $prop, $len ];
        }
    }
    return @results;
}

#Same thing as find_homo_polymers except that we find internal stretches of
#low quality bases (not stretches at the end) We define this as having at
#least 3 high quality bases after the low quality stretch
#triple is:
#   -n  (signifier for low quality bases),
#   -The proportion of the full sequence length for the longest internal low
#   quality stretch
#      Proportion is reported to single decimal point resolution (.1,.2,.3, etc)
#   -The length of this longest stretch
#Only report if the length is greater than min_homo_polymer_length (currently
#5)
##NOTE: Currently only deal with baseq based on 33 (sanger), can't handle the
#older 64 based qualities.
sub find_lowq_stretches {
    my $qual = shift;
    my $min_length =
      shift;    #Don't report at all if the min length is < min_length

    my $total_len = length($qual);
    my @results   = ();
    if ($qual =~ m/(${low_bq_chars}\{$min_length,\})${not_low_bq_chars}\{3,/) {
        my $len = length($1);
        my $prop = sprintf('%.1f', $len / $total_len);
        @results = ('n', $prop, $len);
    }
    return @results;
}
