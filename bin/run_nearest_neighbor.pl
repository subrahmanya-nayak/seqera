#!/bin/env perl
#===============================================================================
#
#         FILE:  run_nearest_neighbor.pl
#
#        USAGE:  ./run_nearest_neighbor.pl
#
#  DESCRIPTION: Run Xiwen's nearest neighbor analysis on one or more sets of
#  quant files.
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  9/1/2014 11:55:34 AM EST
#     REVISION:  ---
#     REVISION HISTORY:
# 0.40 James Scherschel 2024-02-01
#    --Added requirement for AWS_COSTCENTER env var
# 0.39 John Calley 10/24/23
#    --Minor change to make lack of a job for a sample with a faux.fq.gz fastq
#    file non-fatal
# 0.38 John Calley 2/16/23
#    --Minor mod to avoid now fatal warning
# 0.37 John Calley 1/27/23
#    --Moved sub_edit to util/condor
# 0.36 John Calley 11/8/21
#    --Minor error message improvements.
# 0.35 John Calley 1/30/20
#    --Added a reassuring message about complaints of missing sample level
#    metadata.
# 0.34 John Calley 9/4/19
#    --New version of DAGMan does not allow '.' in job names.
# 0.33 John Calley 6/10/19
#    --I screwed up the fix below and it was always dying.
# 0.32 John Calley 5/29/19
#    --We had an infinite loop if there were 0 heterozygous variants in all
#    samples. This seems to be the case for Tempus RWE data. We now check for
#    this and die.
# 0.31 John Calley 3/29/18
#    --quant_report was assuming its input was gzipped if the file name
#    contained '.gz'. Now correctly looks for the file name ending in '.gz.
# 0.30 John Calley 10/17/18
#   --Added bash pipefail mechanism for increased robustness.
# 0.29 John Calley 7/28/18
#   --Added -t as a start at allowing single result directory calling against
#     non-quant results. Not fully implemented.
# 0.28 John Calley 7/24/18
#    --Fixed a crash due to a typo in a die message.
#    --Made RNASeq be a synonym for type 'quant' for consistency with the -b
#    files expected by basic_fp_reports.pl.
#    --Removed the old ethnicity checking code. Use James Scherschel's method.
#    --Added retrieval of SNP chip data via new genotype_calls directory vcf
#    file.
#    --Changed the input directory to be a results directory, not the 'quant'
#    directory. I probably didn't get all of this fixed.
# 0.27 John Calley 5/3/18
#    --Switched a dependency on assay2info to assay2sample. Really should just
#    use get_meta and check for the results.
# 0.26 John Calley 11/10/16
#    --Commented out the MDS job generation as we've had some recent failures
#    with it and we have not used the results for a long time so I have zero
#    motivation to figure out the problem. It does seem to be related to
#    single cell data sets, so I assume it has something to do with too much
#    missing data.
# 0.25 John Calley 6/13/16
#    --Continued removing log_dn as it was causing problems under SGE.
# 0.24 John Calley 6/10/16
#    --Fixed a typo in the fix below.
# 0.23 John Calley 6/8/16
#    --Made every JOB have a DIR and define job_name to support SGE bridge
#    --Removed no longer needed log files
#    --Added reminder to run sub_edit if appropriate.
# 0.22 John Calley 1/27/16
#    --Upped the retry count for pdist from 2 to 5 to make the isilon
#    disappearing file issue less prominent.
# 0.21 John Calley 11/5/15
#   --More work to ensure that no cleanup happens by default to avoid problems
#   with dagman restarts.
# 0.20 John Calley 10/28/15
#   --Recent changes in NFS caching have meant that file created by earlier
#   tasks are sometimes not available to all nodes when a later task starts
#   up. This shows up here in frequent pdist failures. Adding RETRY 2 to pdist
#   tasks to lessen the frequency of this.
# 0.19 John Calley 9/15/15
#   --eval_pos was dying from lack of memory for very large SNP data (Lieber).
#   Hacked this a bit to use an array instead of a hash. May or may not be
#   enough. Really need to rethink this...
#   --Changed default -K to -1 (from 1) to avoid issues with dagman restarts.
# 0.18 John Calley 7/8/15
#   --Added fallback to sample2bam if no sample2fq file exists in order to
#   identify future locations for hapmap_quant files.
#   --It was a fatal error if a quant file described in sample2fq did not
#   exist. This was a pain so I made it a warning. Could be smarter about
#   this. 
# 0.17 John Calley 6/29/15
#   --Changed to using dagman std variable JOB in submit files. Needed by SGE
#   bridge.
# 0.16 John Calley 3/30/15
#   --We do have a few projects with only a single sample. We can't run NN
#   within the project, but we still want to run it across projects and allow
#   these. This was causing problems because we were not generating anything
#   from merge_report in these circumstances. Fixed this.
#   --Found that there are some sample2qfn files with relative pathnames. We
#   weren't dealing with this properly.
#   --We were making every pdist job depend on every pos_limit job. This
#   simplified the logic, but resulted in a combinatorial explosion with large
#   numbers of samples (blew up to 3.5 million Parent Child dependencies for
#   TCGA 10K samples (110 million pairwise comparisons). Recorded which
#   samples are covered by which pos_limit jobs so we could narrow this focus.
#   Now we have 504K parent child dependencies. Still large, but manageable.
# 0.15 John Calley 3/27/15
#    --Finally implemented -S for sample level comparisons.
# 0.14 John Calley 3/25/15
#    --Relaxed the requirement that the quant/snp files exist at the time that
#    prep is run (need this so we can set it up when initiating a pipeline
#    run).
#    --Made the -b file compatible between this script and basic_nn_reports.
#    That is, the directory for a quant project is the results directory. Note
#    that the SNP6 situation is in some flux still. For the moment I am saying
#    that this is the directory containing the snp6 results.
# 0.13 John Calley 2/13/15
#    --Added the set name to the assay id so that we can deal with different
#      sets that have identical assay ids.
# 0.12 John Calley 2/5/15
#    --Fixed a problem with mixed snp, quant comparisons where the number of
#    one type was < quant_batch.
# 0.11 John Calley 11/21/14
#    --Initial attempt to allow comparisons with SNP6 data as well as quant
#    files. Changed the format of the -b file from just Set Dir to include a
#    type field. Now require this file to have three columns.
#    --Added snp_report
#    --Changed name of merge_quant to merge_report
# 0.10 John Calley 10/17/14
#    --Fixed a problem when we need to do an analysis of sets of quant files
#    that already have ranked_positions but we need to generate the combined
#    set of positions (pick_pos). We weren't correctly recognizing this
#    situation.
# 0.09 John Calley 10/16/14
#    --Removed Sample-Sample_Shared_Vars counts for the position_report
#    generated by eval_pos as these were proving very
#    slow to compute for reasonable sized data sets and were just
#    informational. If they become more important we could implement
#    based on arrays, parallelize, or perhaps use netezza for this.
# 0.08 John Calley 10/15/14
#    --switched tail -n|head way of getting range of lines to 'sed' based
#    solution to avoid a confusing warning (tail:Write error, due to head
#    finishing while tail is still running).
#    --I was skipping the first quant file in all_quant_files.txt for the
#    quant_rep task.
#    --Switched default to -e NONE.
# 0.07 John Calley 10/14/14
#    --Added host information to selected 'die's
# 0.06 John Calley 9/29/14
#    --I was opening far more file handles than I needed to. Fixed this.
# 0.05 John Calley 9/29/14
#    --pairwise was trying to compute distances with empty quant files. Fixed
#      this to silently ignoring these (as documented).
# 0.04 John Calley 9/26/14
#    --Fixed an issue that caused us to pick more than the requested number of
#      positions. Fixed an issue with changed parameters for the pick_pos
#      task.
# 0.03 John Calley 9/23/14
#    -Radical re-orgainization necessitated by the need to limit large numbers
#    of quick accesses of small files (the individual position limited quant
#    files). Instead, we put these together into a small number of larger
#    indexed files.
# 0.02 John Calley 9/16/14
#    -Attempted to add -S for sample level comparisons.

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
use CDB_File;
use FindBin;
use lib "$FindBin::Bin/../lib";
use Benchmark;
#use meta_data qw(get_meta);

our (
    $opt_o, $opt_T, $opt_l, $opt_K, $opt_r, $opt_m, $opt_P, $opt_c,
    $opt_b, $opt_N, $opt_w, $opt_q, $opt_M, $opt_d, $opt_p,
    $opt_O, $opt_n, $opt_i, $opt_S, $opt_s, $opt_t, $opt_v,
);
my $abs_bin = abs_path($0);
(my $bin_root = $abs_bin) =~ s/\/[^\/]*$//;
my $DEBUG = 0;

#if (!$ENV{AWS_COSTCENTER} or $ENV{AWS_COSTCENTER} eq '') {
#    die
#      "AWS_COSTCENTER environment variable must be set to run this pipeline.\n";
#}

my $prep_usage = <<"END_USAGE";
Usage:
$0 -T prep  -o fn -c cfg -b fn [-e dn] [-S] -p fn -N dn [-w dn] [-l dn] [-P #] [-K #] res_dn
     -o dn    Output directory for final results. Result files are:
                   pairwise_distances.txt  --file of all pairwise distances by all four metrics
                   MDS_2D_<metric>.txt     --for each metric requested
                   MDS_3D_<metric>.txt     --for each metric requested
               Note: Once assay2sample.txt and meta_data.txt exist, run
               basic_nn_reports.pl to annotated these files.
     -c cfg   Required HPC environment config file. Customized for Amazon
              cloud or brainiac, etc. 
     -b fn    File mapping set names to type and directories. This is not
              required if there is only a single results directory with a hapmap_quant
              directory and it is provided as the res_dn argument. The directory
              provided is a results directory. Quant files will be looked for
              in the hapmap_quant sub-directory of this directory.
              Example:
                  ClinicalExomes\tquant\t.../clinical_exomes_results
                  PDXExomes\tquant\t.../pdx_exome_results
                  ClinicalRNASeq\tquant\t.../clinical_rnaseq_results
                  SNP6\tsnp\t.../SNP6_bird_suite

              Exome and RNASeq are synonyms for 'quant'
              Currently there are two possible forms for SNP chip data:
             *Old Style: 
                The data is assumed to be Bird Suite results
                including confidence values that look like the following:
                #optional comment lines are ignored
                #
                Probe Set ID	Call Codes	Confidence	Forward Strand Base Calls	dbSNP RS ID	Chromosome	Chromosomal Position	Affy SNP ID
                SNP_A-2131660	BB	0.012	TT	rs2887286	1	1156131	
                SNP_A-1967418	BB	0.003	GG	rs1496555	1	2234251	

                Required columns are 'Forward Strand Base Calls', Chromosome, and
                'Chromosomal Position'. The order shown above must be preserved.
                A column labelled 'Confidence' will be used to enforce a maximum
                Confidence (note that Confidence is inverted from what the name
                implies. A smaller number reflects higher confidence in the
                genotype.) Confidence max may be set with as [snp]max_confidence in the
                config file.
                For the SNP data type the directory is the actual directory
                containing the results. SNP data files are assumed to have names
                of the form '/*.birdseed-v2.txt'. Where '*' is the assay name. If
                they do not have this form the directory must contain a
                sample2qfn.txt file.
                If provided, meta_data directory should be a sub-directory of this.

            *New Style:
                A directory called genotype_calls in the results directory will have a
                multi-sample vcf file called *-genotypes.vcf.gz (where the '*' part 
                specifies the genome and dbSNP builds) We assume there is only one of 
                these and it's for the relevant genome build.

                meta_data is retrieved by get_meta from all standard locations (meta_data 
                directory, etc).
    [-t type] Without -b, when a single result file is used, the default is to assume that 
              this is or will be a hapmap_quant containing result directory. If it is a snp or DNA_chip
              directory set that here.
     -N dn    Path to location where dagman/condor files will be placed. End
              of path is a name that will be used to identify the dag jobs.
              This will also be a directory at the indicated location which
              contains all the submit scripts and accessory files. Temporary
              files created as the job runs will also live here.  Currently
              this must be file system addressable. It cannot be S3 based.
     -p fn    File of locations to report on
              File format is the following:
               Chr\tPos       
              If not provided this will be generated dynamically from a set of
              positions that are well covered and have high levels of
              heterozygosity in the input quant files.
     [-S]     Do the pair-wise comparisons at the sample level, not the assay
              level. This is appropriate primarily for multi-set comparisons
              where we've already done the assay-sample comparisons within
              the set and all we care about is sample to sample comparisons
              between sets. It also keeps the pairwise comparison number
              manageable for large numbers of samples.
              This option requires that the set of comparisons be specified by
              the -b mechanism, where each entry in the file (for quant)
              points to a standard results directory which contains a
              meta_data directory with an assay2sample.txt file to map assays to
              samples. If this file does not exist the comparisons will be
              done (for that project) at the assay level. This will usually be
              the case, for example, for exome projects. There is no
              assay/sample dicotomy for SNP data.
              NOTE: Currently this option does not affect position picking,
              just pairwise comparisons.
     [-M nm]  One or more legal distance names separated by '_'. The legal distance
              metrics are:
                 HE    --Hellinger
                 Manh  --Manhattan
                 KL    --Symetric Kullback Leibler Divergence
                 Chi2  --Chi-Square Divergence
              The default is -M HE for the Hellinger distance.
              Note: All pairwise distances are created by all four metrics but
              the summary reports are only generated for the indicated
              metrics.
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

    res_dn    Results directory containing quant files to be compared. Use this if
              there is only one set. Use -b if there are multiple sets. One of
              the two is required. If this directory does not yet exist
              (because we're setting up the pipeline that will create it), the
              results directory must contain a sample2fq.txt file.

      NOTE: The sample name is the final file name of the quant file with an
      optional '_quant.txt' suffix' removed.
END_USAGE

my $quant_report_usage = <<"END_USAGE";
$0  -T quant_report [-d #] [-r #,#] -o fn fn
-o fn     output file.
          Reports on number of reads for the most common and second most
          common variants for all positions that meet the depth criteria for
          all the quant files.
          Data for the same variant in multiple samples is on consecutive
          lines of the output file.
[-r N,M]  Report on a subset of the quant files listed in the input file.
          Start at line N and continue for M lines. So, for example,
          -r 1,100     -read the first 100 lines
          -r 101,100   -read the second 100 lines
          By default we report on all the quant files listed.
[-d #]    Only report on a variant from a quant file if it is covered by at
          least this many reads (for the top two alleles).
          Default is 20

fn      Path to file containing quant file information.
        Column 1 is the set name, column 2 ist the type (must be quant),
        column 3 is the sample name, column 4
        is the raw, input quant file path (may be compressed), column #5 is
        the position limited output file (always uncompressed).
        For this task we only use column 4.
          

Consolidate information from a set of quant files for decently covered
positions. This does two things. First, it speeds things up, since reading
quant files is a slow step for large projects. This allows us to parallelize
the raw reading. Second, we reorganize the data so that all the information
for a single variant is consecutive in a small number of files.

Note: This is specific for 'quant' file inputs. See snp_report for SNP chip
files.

Note that column 4 may contain a comma separated list of quant files for
multiple assays from the same sample. These will be summed at each position
before processing.
END_USAGE

my $snp_report_usage = <<"END_USAGE";
$0  -T snp_report [-d #] [-r #,#] -o fn fn
-o fn     output file.
          Reports on genotypes for all the positions that meet the confidence
          criteria for all input snp files.

          Data for the same variant in multiple samples is on consecutive
          lines of the output file.
[-r N,M]  Report on a subset of the snp files listed in the input file.
          Start at line N and continue of M lines. So, for example,
          -r 1,100     -read the first 100 lines
          -r 101,100   -read the second 100 lines
          By default we report on all the snp files listed.
[-d #]    Only report on a variant from a snp file if its confidence value <=
          to this value. (note that <= is not a typo, less is better).
          Default is .1

fn      Path to file containing snp/quant file information.
        Column 1 is the set name, column 2 is the type (must be snp)
        column 3 is the sample name, column 4 is the raw, birdseed output
        file.
        For this task we only use column 4.
          

Consolidate information from a set of snp files for decent confidence
positions. This does two things. First, it speeds things up, since reading
input files is a slow step for large projects. This allows us to parallelize
the raw reading. Second, we reorganize the data so that all the information
for a single variant is consecutive in a small number of files.

Note: This is specific for 'snp' file inputs. See quant_report for quant
files.
END_USAGE

my $dna_chip_report_usage = <<"END_USAGE";
$0  -T dna_chip_report -r #,# -m # -o fn fn
-o fn     output file.
          Reports on genotypes for all the positions that meet the confidence
          criteria for all input snp files.

          Data for the same variant in multiple samples is on consecutive
          lines of the output file.
-r N,M    Report on a subset of the snp files listed in the input file.
          Start at line N and continue of M lines. So, for example,
          -r 1,100     -read the first 100 lines
          -r 101,100   -read the second 100 lines
          NOTE: This is a left-over from old ways of doing things. There is always 
          only a single line. M==1.
-m #      Only report on a variant that shows up in at least # samples.

fn      Path to file containing snp/quant file information.
        Column 1 is the set name, column 2 is the type (must be DNA_chip)
        column 3 is unused, column 4 is the all sample genotypes.vcf file.
        file.
        For this task we only use column 4.
          

Produce a merged snp report file comparable to what we get from the merge step 
from quant or snp input data.
END_USAGE

my $merge_report_usage  = <<"END_USAGE";
$0  -T merge_report -o fn -m #  dn
-o fn     --Output file
-m #      --Minimum required number of samples

dn        --directory containing ONLY a set of quant_report files

Merge the quant report files in the indicated directory and also suppress any
variants in them that occur in fewer than -m samples.
END_USAGE

my $eval_pos_usage = <<"END_USAGE";
$0  -T eval_pos -o fn -O fn -t type -d # -m # -n # -i # fn
-o fn     --Output file name.
            Set of variant positions that are well covered and have high levels
            of heterozygosity in the source dataset. Ordered by desirability.
-O fn     --Report file that describes the variant coverage for all picked
            variants.
-t type   --quant or snp. Required.
-d #      --For type quant:
               Require at least this read depth for a position to be considered
               covered.
            For type snp:
               Require confidence <= to this value
-m #      --For type quant:
               Positions with MAF >= to this are considered to be heterozygous.
            For type snp:
               Ignored.
-i #      --Number of times to re-prioritize the variant list to make variants
            that occur in less well covered samples have higher weights.
             -i 1 would be a single iteration where all samples are equally
                  weighted.
-n #     --Number of positions to evaluate.

fn         File containing all the merged quant_report data (output of
           merge_report). Normally this will be just one 'set' of quant data.

Go through all the quant report data in the indicated file. Select positions
that meet the -d and -m specs and rank by the number of files they appear in.
If -i is > 1, this will be done in several iterations where at each iteration
after 1 the set of variants to choose from is re-sorted to prioritize variants
which occur in less well covered samples.
END_USAGE

my $pick_pos_usage = <<"END_USAGE";
$0  -T pick_pos -o fn -O fn -n # fn1 [fn2 [...]]
-o fn     --Output file name.
            Set of variant positions that are well covered and have high levels
            of heterozygosity in the source datasets. Ordered by desirability.
-n        --Number of positions to choose.

fns        Paths to one or more ranked_positions files generated by eval_pos.

Choose ranked positions from one or more sets that are most likely to be
informative. Current procedure is the following.
    Rank positions that are in all sets by the sum of their ranks in the
    original lists. If we have enough positions, stop. If we need more
    positions choose them proportionally in rank order from the input lists.
END_USAGE

my $pos_limit_usage = <<"END_USAGE";
$0  -T pos_limit -p fn [-v fmt] [-r #,#] fn
-p fn     Position file.
          Must be unquoted and must have a trailing tab.
[-v fmt]  Input file format. One of quant, snp, or DNA_chip. The default is quant.
          quant    -Input is a quant file. Sample names derived from file names.
          DNA_chip -Input is a multi sample VCF file with the sample names 
                    derived from column headings.
          snp      -Currently treated just like quant.
[-r N,M]  Report on a subset of the quant files listed in the input file.
          Start at line N and continue of M lines. So, for example,
          -r 1,100     -read the first 100 lines
          -r 101,100   -read the second 100 lines
          By default we report on all the quant files listed.
[-v]      Input file is a multi-sample vcf file. Not a single sample quant
          file. Sample name retrieved from column heads instead of file name.
[-w fn]   Record the names of all samples/assays that have no data for the
          indicated positions.

fn      Path to file containing paths to input quant files and output quant
        files. Column 1 is the set name, column 2 is the sample name, column 3
        is the raw, input quant file path (may be compressed), column #4 is
        the position limited output file (always uncompressed).
        We will concatenate all the position limited quant files corresponding
        to an output file together and generate an icdb index into the
        concatenated file indexed by assay/sample name. The icdb index has the
        same name as the output file with a '.icdb' suffix.

Limit the contents of every quant file to just the positions specified in the
position file.
If there are no covered positions after limiting, record the sample name in a
file with the same name as the output file with s '.warn' suffix.
END_USAGE

my $pairwise_usage = <<"END_USAGE";
$0  -T pairwise  -o fn -i fn fn
-o fn    Output file of distances.
-i fn    Path to file that maps sample names (col 2) into positionally limited 
        quant files (col4) as produced by pos_limit (i.e., with a
        corresponding .icdb index file).

fn      Path to a file containing pairs of assays/samples to be compared. Each
        must be represented once in the -i file.

Compute all pairwise distances between the indicated samples via Xiwen's
nearest_neighbor analysis. Samples with no corresponding data in the position
limited quant file (because they had no overlap with the tested positions)
will be silently ignored.
END_USAGE

my $combine_usage = <<"END_USAGE";
$0  -T combine -o fn in_dn
-o fn  Output file for combined distance file with all pairwise distances.

in_dn is a directory containing a set of distance files.

Combine all the pairwise distance files into the indicated single result file.
END_USAGE

my $mds_usage = <<"END_USAGE";
$0  -T mds -o dn  fn
    
-o pref  Output directory for the MDS files. 
         A 2D and a 3D MDS file will be created for each distance metric in
         the pairwise distance file.

fn is the input combined pairwise distances file.

Produce 2D and 3D MDS results for each of the specified distance metrics. The
file names will be <dn>/MDS_2D_<metric>.txt and  <dn>/MDS_3D_<metric>.txt.
END_USAGE
my $usage = <<"END_USAGE";
Usage:
$0 -T task <args>

Tasks are:
    prep             --Create a dagman task to accomplish the entire workflow.
    quant_report     --Report on variant content of a batch of quant files 
    snp_report       --Report on variant content of a batch of snp chip files 
    merge_report     --Merge quant/snp report files
    dna_chip_report  --Report on variant content of a DNA_chip genotypes.vcf file
                       result is comparable to the result of a merge_report for
                       quant/snp reports.
    eval_pos         --Evaluate a set of informative positions to use for the
                       distance measurements. Usually this is done for a
                       single 'set' and then a final set of variants are
                       picked across all sets in the analysis.
    pick_pos         --Pick an overall set of variants from those evaluated
                       for each of the input sets.
    pos_limit        --Limit a set of quant or vcf files to just a specified
                       set of positions.
    pairwise         --Run a set of pairwise distance comparisons via Xiwen's
                       nnlite.
    combine          --Combine a set of pairwise distances into a single
                       result file.
    mds              --Use the pairwise distances to generate 2D and 3D MDS
                       plots

For detail on an individual subtask:
 $0 -T <task>

END_USAGE

if (!getopts('c:o:O:T:l:K:b:P:N:w:qm:r:e:M:d:p:i:n:St:v:')) {
    die $usage;
}
if (!$opt_T) {
    die "$usage\n\n-T is required.\n";
}
$opt_K ||= -1;
$opt_M ||= 'HE';
my %legal_metrics = (
    'HE'   => 1,
    'Manh' => 1,
    'KL'   => 1,
    'Chi2' => 1,
);
foreach my $m (split(/_/, $opt_M)) {
    if (!$legal_metrics{$m}) {
        die "Method $m is not a legal distance metric. Legal metrics are: ",
          join(', ', keys %legal_metrics), "\n";
    }
}

my $host = `hostname`;
chomp $host;

my %config;
my $dat_bin;
my $cdbmake_bin;
if ($opt_c) {
    $opt_c = abs_path($opt_c);
    read_config($opt_c, %config);
    $dat_bin = $config{Global}{dat_bin};
    $cdbmake_bin = $config{Global}{cdbmake_bin};
}

if ($opt_T eq 'prep') {

#$0 -T prep  -o fn -c cfg -b fn [-e dn] -p fn -N dn [-m #] [-w dn] [-l dn] [-P #] [-K #] res_dn
    if (   !defined $opt_o
        or !defined $opt_N
        or (!defined $opt_b and $#ARGV != 0)
        or (defined $opt_b  and $#ARGV != -1))
    {
        die
          "$prep_usage\n\nFor -T prep, -o, -N, and -b or dn are required.\n";
    }
}
elsif ($opt_T eq 'quant_report') {

    #$0  -T quant_report [-d #] [-r #,#] -o fn spec
    if (!$opt_o or $#ARGV != 0) {
        die
"$quant_report_usage\n\nFor -T quant_report, -o and a file name are required.\n";
    }
}
elsif ($opt_T eq 'snp_report') {

    #$0  -T snp_report [-d #] [-r #,#] -o fn spec
    if (!$opt_o or $#ARGV != 0) {
        die
"$snp_report_usage\n\nFor -T snp_report, -o and a file name are required.\n";
    }
}
elsif ($opt_T eq 'dna_chip_report') {

    #$0  -T dna_chip_report -m # -r #,# -o fn spec
    if (!$opt_o or !$opt_m or !$opt_r or $#ARGV != 0) {
        die
"$snp_report_usage\n\nFor -T dna_chip_report, -o, -m, -r,  and a file name are required.\n";
    }
}
elsif ($opt_T eq 'merge_report') {
#$0  -T merge_report -o fn -m #  dn

    if (!$opt_o or $#ARGV != 0) {
        die "$merge_report_usage\n\nFor -T merge_report, -o, -m, and a directory name are required.\n";
    }
}
elsif ($opt_T eq 'eval_pos') {

    #$0  -T eval_pos -o fn -d # -m # -n # -i #  -t tp fn
    if (!$opt_o or !$opt_d or !defined $opt_n or !$opt_t or !$opt_m or !$opt_i or $#ARGV != 0) {
        die "$eval_pos_usage\n\nFor -T eval_pos, -o, -d, -m, -t, -i, -n, and an input file are required.\n";
    }
}
elsif ($opt_T eq 'pick_pos') {

    #$0  -T pick_pos -o fn -n # fn(s)
    if (!$opt_o or !$opt_n  or $#ARGV < 0) {
        die "$pick_pos_usage\n\nFor -T pick_pos, -o, -n, and one or more input files are required.\n";
    }
}
elsif ($opt_T eq 'pos_limit') {

    #$0  -T pos_limit  -p fn [-v fmt] [-w fn] [-r #,#] fn
    if (!$opt_p or $#ARGV != 0) {
        die
"$pos_limit_usage\n\nFor -T pos_limit, -p and a file are required.\n";
    }
}
elsif ($opt_T eq 'pairwise') {

    #$0  -T pairwise  -o fn -i fn fn
    if (!$opt_o or !$opt_i or $#ARGV != 0) {
        die
"$pairwise_usage\n\nFor -T pairwise, -o, -i and a filename are required.\n";
    }
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn in_dn
    if (!$opt_o or $#ARGV != 0) {
        die
"$combine_usage\n\nFor -T combine, -o, and one directory name are required.\n";
    }
}
elsif ($opt_T eq 'mds') {

    #$0  -T mds -o pref fn
    if (!$opt_o or $#ARGV != 0) {
        die "$mds_usage\n\nFor -T mds, -o, and one file name are required.\n";
    }
}
else {
    die
"$usage\n\nExpected -T to be one of: prep, quant_report, snp_report, merge_report, pos_limit, pairwise, mds, or combine. "
      . "Got $opt_T\n";
}

if (!$opt_c) {
    die "-c argument is always required.\n";
}

my $pr_out_char_limit = $config{piperun}{pr_out_char_limit}
  or die "Error: PR_OUT_CHAR_LIMIT not defined";
my $pr_out_too_big = $config{piperun}{pr_out_too_big}
  or die "Error: PR_OUT_TOO_BIG not defined.";
my $local_dn  = $config{Global}{local_dn} || '';
my $local_tmp = $ENV{_CONDOR_SCRATCH_DIR} || '';
$opt_l ||= $config{Global}{log_dn} || '';

my $s3cmd_bin = $config{Global}{s3cmd_bin} || '';
my $s3cmd_cfg = $config{Global}{s3cmd_cfg} || '';

my $r_bin    = $config{nn}{r_bin};
my $dist_bin = $config{nn}{distance};
#if ($dist_bin !~ m/^\//) {
#    $dist_bin = "$FindBin::Bin/../$dist_bin";
#}
my $mds_bin = $config{nn}{mds};
#if ($mds_bin !~ m/^\//) {
#    $mds_bin = "$FindBin::Bin/../$mds_bin";
#}

my $quant_batch     = $config{pick_positions}{quant_batch}   ||= 100;
my $pos_quant_batch = $config{pos_limit}{pos_quant_batch}    ||= 100;
my $num_eval_positions   = $config{pick_positions}{num_eval_positions} ||= 100_000;
my $num_pick_positions   = $config{pick_positions}{num_pick_positions} ||= 1000;
my $min_reads       = $config{pick_positions}{min_reads}     ||= 20;
my $min_maf         = $config{pick_positions}{min_maf}       ||= .25;
my $pick_iterations = $config{pick_positions}{iterations}    ||= 3;
my $min_pairwise    = $config{pairwise}{min_pairwise}        ||= 10;
my $max_pairwise    = $config{pairwise}{max_pairwise}        ||= 1000;
my $num_pairwise    = $config{pairwise}{num_pairwise}        ||= 10;
my $snp_max_conf   = $config{snp}{max_confidence}          ||= .1;

my $cur_priority = $opt_P || 0;

if ($opt_T eq 'quant_report') {

    #$0  -T quant_report [-d #] [-r #,#] -o fn fn

    my $fn = shift;
    $fn = abs_path($fn);
    if (!-s $fn) {
        die "No input file specified on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    $opt_d ||= 0;

   #Get the portion of the input file that contains the quant files we need to
   #work on.
    my ($start_line, $num_lines) = (0, 0);
    my $cat_cmd;
    if ($opt_r) {
        ($start_line, $num_lines) = split(/,/, $opt_r);
        if (!$start_line or !$num_lines) {
            die "Unexpected range in $opt_r on $host. Stopped";
        }
        ##Note: The following will produce a 'broken pipe' error sometimes
        #because the 'head' finishes and closes its input while tail is still
        #writing. Using slightly slower 'sed' instead for this reason. 
        #$cat_cmd = "tail -n +$start_line $fn |head -$num_lines";
        my $end_line = $start_line + $num_lines - 1;
        $cat_cmd = "sed -n $start_line,${end_line}p $fn";
    }
    else {
        $cat_cmd = "cat $fn";
    }

    my %var_info;
    my %all_smpls;
    open my $fh, "$cat_cmd|"
      or die "Unable to open $fn with $cat_cmd($!) on $host. Stopped";
    while (my $qfn_line = <$fh>) {
        chomp $qfn_line;
        my ($set, $type, $smpl, $qfn_str, $lfn) = split(/\t/, $qfn_line);
        if ($type ne 'quant') {
            die "Unexpected type $type for -r $opt_r from $fn. Expected "
              . "'quant'. Stopped";
        }
        $all_smpls{$smpl} = 1;
        #For assay level processing there's only one quant file, for sample
        #level there may be many.
        my %smpl_vars;
        foreach my $qfn (split(/,/, $qfn_str)) {
            my $cat_cmd = 'cat';
            if ($qfn =~ m/\.gz$/) {
                $cat_cmd = 'zcat';
            }
            open my $qfh, "$cat_cmd $qfn|"
              or die "Unable to open quant file $qfn with $cat_cmd($!) on $host. Stopped";
            while (my $line = <$qfh>) {
                next if ($line =~ m/^#/);
                $line =~ s/\s+$//;
                my (
                    $chr,   $pos,   $w,     $dpth,  $al, $ref,
                    $a_cnt, $g_cnt, $t_cnt, $c_cnt, $com
                ) = split(/\t/, $line);
                $smpl_vars{$chr}{$pos}{a} += $a_cnt;
                $smpl_vars{$chr}{$pos}{g} += $g_cnt;
                $smpl_vars{$chr}{$pos}{t} += $t_cnt;
                $smpl_vars{$chr}{$pos}{c} += $c_cnt;
            }
            close $qfh;
         }

         while (my ($chr, $r1) = each %smpl_vars) {
             while (my ($pos, $r2) = each %$r1) {
                my ($minor_cnt, $major_cnt) =
                  (sort { $a <=> $b } $r2->{a}, $r2->{g}, $r2->{t}, $r2->{c})[ 2, 3 ];
                my $real_depth = $minor_cnt + $major_cnt;
                next if ($real_depth < $opt_d);
                $var_info{"$chr:$pos"}{$smpl} = "$minor_cnt:$major_cnt";
            }
        }
    }
    close $fh;

    #Generate the combined file.
    open my $ofh, '>', $opt_o
      or die "Unable to open file $opt_o for writing ($!) on $host. Stopped";
    while (my ($var_key, $r) = each %var_info) {
        my ($chr, $pos) = split(/:/, $var_key);
        foreach my $smpl (keys %$r) {
            print {$ofh} "$chr\t$pos\t$smpl\t$r->{$smpl}\n";
        }
    }
    close $ofh;
    exit;
}
elsif ($opt_T eq 'snp_report') {

    #$0  -T snp_report [-d #] [-r #,#] -o fn fn

    my $fn = shift;
    $fn = abs_path($fn);
    if (!-s $fn) {
        die "No input file specified on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    $opt_d ||= 0;

   #Get the portion of the input file that contains the quant files we need to
   #work on.
    my ($start_line, $num_lines) = (0, 0);
    my $cat_cmd;
    if ($opt_r) {
        ($start_line, $num_lines) = split(/,/, $opt_r);
        if (!$start_line or !$num_lines) {
            die "Unexpected range in $opt_r on $host. Stopped";
        }
        ##Note: The following will produce a 'broken pipe' error sometimes
        #because the 'head' finishes and closes it's input while tail is still
        #writing. Using slightly slower 'sed' instead for this reason. 
        #$cat_cmd = "tail -n +$start_line $fn |head -$num_lines";
        my $end_line = $start_line + $num_lines - 1;
        $cat_cmd = "sed -n $start_line,${end_line}p $fn";
    }
    else {
        $cat_cmd = "cat $fn";
    }

    my %var_info;
    my %all_smpls;
    open my $fh, "$cat_cmd|"
      or die "Unable to open $fn with $cat_cmd($!) on $host. Stopped";
    while (my $qfn_line = <$fh>) {
        chomp $qfn_line;
        my ($set, $type, $smpl, $qfn, $lfn) = split(/\t/, $qfn_line);
        #warn "FILE: $set $type $smpl $qfn\n";
        if ($type ne 'snp') {
            die "Unexpected type $type for -r $opt_r from $fn. Expected "
              . "'snp'. Stopped";
        }
        my $cat_cmd = 'cat';
        if ($qfn =~ m/\.gz/) {
            $cat_cmd = 'zcat';
        }
        $all_smpls{$smpl} = 1;
        open my $qfh, "$cat_cmd $qfn|"
          or die "Unable to open quant file $qfn with $cat_cmd($!) on $host. Stopped";
        my ($conf_col, $gt_col, $chr_col, $pos_col);
        my $found_title;
        LINE:
        while (my $line = <$qfh>) {
            next LINE if ($line =~ m/^#/);
            $line =~ s/\s+$//;
            if (!$found_title) {
                my @titles = split(/\t/, $line);
                foreach my $i (0..$#titles) {
                    if ($titles[$i] eq 'Forward Strand Base Calls') {
                        $gt_col = $i;
                    } elsif ($titles[$i] eq 'Confidence') {
                        $conf_col = $i;
                    } elsif ($titles[$i] eq 'Chromosome') {
                        $chr_col = $i;
                    } elsif ($titles[$i] eq 'Chromosomal Position') {
                        $pos_col = $i;
                    }
                }
                if (!defined $gt_col) {
                    die "Did not find base col in title line $line for file $qfn. "
                      . "Stopped ";
                }
                if (!defined $chr_col or !defined $pos_col) {
                    die "Did not find chromosome and position in title line $line for file $qfn. "
                      . "Stopped ";
                }
                $found_title = 1;
                next LINE;
            }
            my @sp = split(/\t/, $line);
            my $chr = $sp[$chr_col];
            my $pos = $sp[$pos_col];
            my $gt = $sp[$gt_col];
            my $conf = 0;
            if (defined $conf_col) {
                $conf = $sp[$conf_col];
            }
            #warn "$chr:$pos\t$gt\t$conf\n";
            next if ($conf > $opt_d);
            next if ($gt !~ m/^[ACGT][ACGT]$/);
            $var_info{"$chr:$pos"}{$smpl} = $gt;
        }
        close $qfh;
    }
    close $fh;

    #Generate the combined file.
    open my $ofh, '>', $opt_o
      or die "Unable to open file $opt_o for writing ($!) on $host. Stopped";
    while (my ($var_key, $r) = each %var_info) {
        my ($chr, $pos) = split(/:/, $var_key);
        foreach my $smpl (keys %$r) {
            print {$ofh} "$chr\t$pos\t$smpl\t$r->{$smpl}\n";
        }
    }
    close $ofh;
    exit;
}
elsif ($opt_T eq 'dna_chip_report') {

    #$0  -T dna_chip_report -m # -r #,# -o fn fn

    my $fn = shift;
    $fn = abs_path($fn);
    if (!-s $fn) {
        die "No input file specified on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    $opt_d ||= 0;

   #Get the portion of the input file that contains the vcf file we need to
   #work on.
    my ($start_line, $num_lines) = (0, 0);
    my $cat_cmd;
    if ($opt_r) {
        ($start_line, $num_lines) = split(/,/, $opt_r);
        if (!$start_line or !$num_lines) {
            die "Unexpected range in $opt_r on $host. Stopped";
        }
    }
    else {
        die "-r is required. Stopped";
    }
    if ($num_lines != 1) {
        die "Unexpected multi-line input to dna_chip_report $fn($opt_r). Stopped";
    }
    my $line_cmd = "head -$start_line $fn|tail -1";
    $line_cmd = "/bin/bash -c \"set -o pipefail;$line_cmd\"";
    my $key_line = `$line_cmd`;
    if (my $rc = ($? >> 8)) {
        my $host = `hostname`; chomp $host;
        die "On $host Failed line command: $line_cmd\nStatus is $rc. Stopped";
    }
    $key_line =~ s/\R$//;
    my ($set, $type, $smpl, $qfn, $lfn) = split(/\t/, $key_line);
    if ($type ne 'DNA_chip') {
        die "Unexpected type $type for -r $opt_r from $fn. Expected "
          . "'DNA_chip'. Stopped";
    }
    open my $fh, "zcat $qfn|" 
        or die "Unable to open file $qfn for reading with zcat ($!). Stopped";
    open my $ofh, '>', $opt_o
      or die "Unable to open file $opt_o for writing ($!) on $host. Stopped";
    my @samples;
    LINE:
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        if (!@samples) {
            if ($line =~ m/^#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT/i) {
                my @heads = split(/\t/, $line);
                @samples = @heads[9..$#heads];
            } elsif ($line !~ m/^#/) {
                die "Badly formatted VCF file. No header line found among "
                  . "initial '#' lines. Stopped";
            }
            next LINE;
        }
        my ($chr, $pos, $id, $ref, $alt, $qual, $filt, $info, $format, @gt) 
           = split(/\t/, $line);
        my @gt2nuc = ($ref, split(/,/, $alt));
        my $cnt;
        my @nuc_gt;
        foreach my $i (0..$#gt) {
            if ($gt[$i] !~ m/\./) {
                my @num = split(/\//, $gt[$i]);
                my $nuc = $gt2nuc[$num[0]] . $gt2nuc[$num[1]];
                $cnt++;
                $nuc_gt[$i] = $nuc;
            }
       }
       if ($cnt >= $opt_m) {
           #Print it out
           foreach my $i (0..$#nuc_gt) {
               if ($nuc_gt[$i]) {
                    print {$ofh} "$chr\t$pos\t$samples[$i]\t$nuc_gt[$i]\n";
                }
            }
        }
    }
    close $ofh;
    close $fh;

    exit;
}
elsif ($opt_T eq 'merge_report') {

    #$0  -T merge_report -o fn -m #  dn

    my $dn = shift;
    $dn = abs_path($dn);
    if (!-d $dn) {
        die "No input directory specified on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }

    #We sort and merge all the component quant_report files and then discard
    #those that don't have enough coverage across at least -m samples
    my $cmd = "sort -T $local_dn $dn/*";
    open my $fh, "$cmd|"
       or die "Unable to open $cmd for reading on $host ($!). Stopped";
    open my $ofh, '>', $opt_o
       or die "Unable to open file $opt_o for writing on $host ($!). Stopped";
    my %cur_info;
    my $cur_chr;
    my $cur_pos;
    while (my $line = <$fh>) {
        chomp $line;
        my ($chr, $pos, $smpl, $reads) = split(/\t/, $line);
        if ($cur_chr and ($chr ne $cur_chr or $pos != $cur_pos) ) {
            #New variant, emit the current info.
            if (scalar keys %cur_info >= $opt_m) {
                foreach my $smpl (keys %cur_info) {
                    print {$ofh} "$cur_chr\t$cur_pos\t$smpl\t$cur_info{$smpl}\n";
                }
            }
            %cur_info = ();
        }
        $cur_chr = $chr;
        $cur_pos = $pos;
        $cur_info{$smpl} = $reads;
    }
    #emit the last one.
    if (scalar keys %cur_info >= $opt_m) {
        foreach my $smpl (keys %cur_info) {
            print {$ofh} "$cur_chr\t$cur_pos\t$smpl\t$cur_info{$smpl}\n";
        }
    }
    close $fh;
    close $ofh;
    exit;


}
elsif ($opt_T eq 'eval_pos') {

    #$0  -T eval_pos -o fn -O fn -d # -m # -i # fn

    my $fn = shift;
    $fn = abs_path($fn);
    if (!$fn) {
        die "No input file specified on $host. Stopped";
    } elsif (!-e $fn) {
        die "Input file specified ($fn) does not exist on $host. Stopped";
    } elsif (!-s $fn) {
        die "Input file specified ($fn) is empty on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    if ($opt_O =~ m{/}) {
        (my $odn = $opt_O) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }

    #Read all quant_rep files and record for each variant, which samples are
    #heterozygous. Using array of hashes here instead of more straightforward
    #hash of hashes so as to save memory. We run into memory problems with
    #large data sets. Note that we rely on the input file being ordered by
    #variant location for this to work.
    my @var2het_sample;
    my %smpl2idx;
    my $cur_var_idx  = 0;
    my $cur_var_key;
    my @var_idx2var;
    my $het_smpl_var_cnt = 0;
    my %all_het_vars;
    warn "Begin reading quant files\n" if ($DEBUG);
    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading on $host ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\s+$//;
        my ($chr, $pos, $smpl, $reads) = split(/\t/, $line);
        if ($chr =~ m/^[0-9]+$/) {
            $chr = 'chr' . $chr;
        }
        my $var_key = "$chr:$pos";
        if ($cur_var_key and $cur_var_key ne $var_key) {
            $cur_var_idx++;
        }
        $cur_var_key = $var_key;
        $var_idx2var[$cur_var_idx] = $var_key;
        
        if ($opt_t eq 'quant') {
            my ($minor, $major) = split(/:/, $reads);
            my $depth = $minor + $major;
            my $maf = $minor/$major;
            if ($depth >= $opt_d) {
                if ($maf >= $opt_m) {
                    $var2het_sample[$cur_var_idx]{$smpl} = 1;
                    $het_smpl_var_cnt++;
                    $all_het_vars{$cur_var_idx} = 1;
                }
            }
        } else {  #type is snp
            my ($al1, $al2) = split(//, $reads);
            if ($al1 ne $al2) {
                $var2het_sample[$cur_var_idx]{$smpl} = 1;
                $het_smpl_var_cnt++;
                $all_het_vars{$cur_var_idx} = 1;
            }
        }
    }
    close $fh;

    if (!$het_smpl_var_cnt) {
        die "No heterozygous variants at all in $fn. Cannot procede. Stopped";
    }


    warn "Done reading quant files\n" if ($DEBUG);

    #How many variants do we want to pick per iteration?
    my $total_var_cnt = $cur_var_idx + 1;;
    #Total number of variants that are heterozygous in at least one sample.
    my $total_het_var_cnt = scalar keys %all_het_vars;
    my $target_var_cnt = min($opt_n, $total_var_cnt, $total_het_var_cnt) || $total_var_cnt;
    my $num_var_per_iteration = int($target_var_cnt/$opt_i + .99);
    if ($num_var_per_iteration == 0) {
        $num_var_per_iteration = 1;
    }
    warn "TotalVarCount=$total_var_cnt TargetVarCnt=$target_var_cnt NumVarPerIteration=$num_var_per_iteration\n" if ($DEBUG);
    warn "Writing to $opt_o\n" if ($DEBUG);

    open my $ofh, '>', "$opt_o"
        or die "Unable to open file $opt_o for writing on $host ($!). Stopped";
    print {$ofh} "chr\tpos\t\n";

    my $var_cnt = 1;
    my %sample_coverage;
    my %var_pos;
    while ($var_cnt < $target_var_cnt) {
        my $num_var = scalar @var2het_sample;
        warn "VarCnt=$var_cnt NumVar=$num_var\n" if ($DEBUG);
        my @var_list_idx_set = (order_var_list (\@var2het_sample, \%sample_coverage, $target_var_cnt))
                                       [0..$num_var_per_iteration-1];
        foreach my $var_idx (@var_list_idx_set) {
            my ($chr, $pos) = split(/:/, $var_idx2var[$var_idx] );
            $var_pos{$chr}{$pos} = 1;
            print {$ofh} "$chr\t$pos\t\n"; #Trailing tab is needed for pos_limit
            foreach my $smpl (keys %{$var2het_sample[$var_idx]}) {
                $sample_coverage{$smpl}++;
            }
            $var2het_sample[$var_idx] = {};
            last if (++$var_cnt > $target_var_cnt);
        }
    }
    close $ofh;

    #Now print the variant report
    report_variants ($fn, $opt_t, $opt_O, $opt_d, $opt_m, \%var_pos);
    exit;
}
elsif ($opt_T eq 'pick_pos') {

    #$0  -T pick_pos -o fn -n # fn(s)

    my @in_fns = @ARGV;

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }


    my %var2rank;
    my $var_cnt = 1;

    #Reading the smallest input file first, make a list of variants that
    #are in all input files.
    my $file_num = 0;
    my %file2count;
    foreach my $fn (sort {-s $a <=> -s $b} @in_fns) {
        $file_num++;
        open my $fh, '<', $fn
            or die "Unable to open file $fn for reading on $host ($!). Stopped";
        my $title_str = <$fh>;
        my $rank = 0;
        while (my $line = <$fh>) {
            chomp $line;
            $rank++;
            $file2count{$fn}++;
            my ($chr, $pos) = split(/\t/, $line);
            my $key = "$chr:$pos";
            if ($file_num == 1) {
                $var2rank{$key} =  {
                    summed_ranks => $rank,
                    file_cnt => 1,
                }
            } elsif ($var2rank{$key}) {
                $var2rank{$key}{summed_ranks} += $rank;
                $var2rank{$key}{file_cnt}++;
            }
        }
    }

    #Delete variants that were not in all input files
    foreach my $key (keys %var2rank) {
        if ($var2rank{$key}{file_cnt} < $file_num) {
            delete $var2rank{$key};
        }
    }

    #Do we have enough variants in our interesecting list? If not, we'll pick
    #more from each of the input sets, as fairly as possible.
    my $have_var_cnt = scalar keys %var2rank;
    my %supp_vars;
    if ($have_var_cnt < $opt_n) {
        my $want_vars = ($opt_n - $have_var_cnt);
        my $vars_per_file = int($want_vars/$file_num + .9);

        my $read_files = 0;
        foreach my $fn (@in_fns) {
            $read_files++;
            open my $fh, '<', $fn
                or die "Unable to open file $fn for reading on $host ($!). Stopped";
            my $title_str = <$fh>;
            my $var_cnt = 0;
            while (defined (my $line = <$fh>) and $var_cnt < $vars_per_file) {
                chomp $line;
                my ($chr, $pos) = split(/\t/, $line);
                my $key = "$chr:$pos";
                if (!$var2rank{$key}) {
                    $supp_vars{$key} = 1;
                    $var_cnt++;
                }
            }
            close $fh;
            if ($read_files < $file_num) {
                $have_var_cnt = (scalar keys %var2rank) + (scalar keys %supp_vars);
                $want_vars = ($opt_n - $have_var_cnt);
                $vars_per_file = int($want_vars/($file_num-$read_files) + .9);
            }
        }
    }
    #Now print them out


    open my $ofh, '>', $opt_o
        or die "Unable to open file $opt_o for writing on $host ($!). Stopped";
    print {$ofh} "chr\tpos\t\n";

    my $cnt = 0;
    foreach my $key (keys %var2rank) {
        last if (++$cnt> $opt_n);
        my ($chr, $pos) = split(/:/, $key);
        print {$ofh} "$chr\t$pos\t\n";
    }

    foreach my $key (keys %supp_vars) {
        last if (++$cnt> $opt_n);
        my ($chr, $pos) = split(/:/, $key);
        print {$ofh} "$chr\t$pos\t\n";
    }

    close $ofh;
    exit;
}
elsif ($opt_T eq 'pos_limit') {

    #$0  -T pos_limit  -p fn [-v fmt] [-r #,#] fn

    $opt_v ||= 'quant';
    if ($opt_v eq 'snp') {
        $opt_v = 'quant';
    }

    my $pos_fn = $opt_p;
    $pos_fn = abs_path($pos_fn);
    if (!-s $pos_fn) {
        die "No position file specified on $host. Stopped";
    }

   #Get the portion of the input file that contains the quant files we need to
   #work on.
    my $path_fn = shift;
    my ($start_line, $num_lines) = (0, 0);
    my $cat_cmd;
    if ($opt_r) {
        ($start_line, $num_lines) = split(/,/, $opt_r);
        if (!$start_line or !$num_lines) {
            die "Unexpected range in $opt_r on $host. Stopped";
        }
        ##Note: The following will produce a 'broken pipe' error sometimes
        #because the 'head' finishes and closes its input while tail is still
        #writing. Using slightly slower 'sed' insted for this reason. 
        #$cat_cmd = "tail -n +$start_line $fn |head -$num_lines";
        my $end_line = $start_line + $num_lines - 1;
        $cat_cmd = "sed -n $start_line,${end_line}p $path_fn";
    }
    else {
        $cat_cmd = "cat $path_fn";
    }

    #For quant (and snp) input files we've got an input file for each
    #sample. Usually they'll all go to a single output file but sometimes
    #there may be more than one.
    #For DNA_chip input files we've got a single input file that has data for
    #all the samples and a single output file.

    if ($opt_v eq 'quant') {
        #Read this section of the file and gather the input quant files for every
        #output file. Usually we've just got one output file and a bunch of inputs.
        my %out2in;
        my %in2sample;
        my %in2type;
        open my $fh, "$cat_cmd|"
          or die "Unable to open $cat_cmd for reading ($!) on $host. Stopped";
        while (my $qfn_line = <$fh>) {
            chomp $qfn_line;
            my ($set, $type, $smpl, $qfn, $lfn) = split(/\t/, $qfn_line);
            push @{$out2in{$lfn}}, $qfn;
            $in2sample{$qfn} = $smpl;
            $in2type{$qfn} = $type;
        }
        close $fh;
        pos_limit_quant ($pos_fn, \%out2in, \%in2sample, \%in2type);
    } elsif ($opt_v eq 'DNA_chip') {
        my $key_line = `$cat_cmd`;
        $key_line =~ s/\R$//;
        my ($set, $type, $smpl, $qfn, $lfn) = split(/\t/, $key_line);
        if ($type ne 'DNA_chip') {
            die "Unexpected type $type for -r $opt_r from $path_fn. Expected "
              . "'DNA_chip'. Stopped";
        }
        pos_limit_dna_chip ($set, $type, $pos_fn, $qfn, $lfn);

    } else {
        die "Unknown pos_limit format $opt_v. Stopped";
    }


    exit;
}
elsif ($opt_T eq 'pairwise') {

    #$0  -T pairwise  -o fn -i fn fn
    my $DEBUG = 0;

    my $fn = shift;
    $fn = abs_path($fn);
    if (!-s $fn) {
        die "No pairwise comparisons file specified on $host. Stopped";
    }

    $opt_i = abs_path($opt_i);
    if (!-s $opt_i) {
        die "No -i option specified on $host. Stopped";
    }

    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    if ($opt_o !~ m/^\//) {
        $opt_o = cwd() . "/$opt_o";
    }

    #We need to go through our set of pairwise comparisons, look up
    #their locations in the index file, and generate two concatenated quant
    #files for input to the perl wrapper around Xiwen's R scripts.

    #Read our set of pairwise comparisons and make a list of each unique
    #sample and where its pos_limited quant file is located.
    my %all_pairs;
    my %all_samples;
    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading on $host ($!). Stopped";
    while (my $line = <$fh>) {
        chomp $line;
        my ($smpl1, $smpl2) = split(/\t/, $line);
        $all_pairs{$smpl1}{$smpl2} = 1;
        $all_pairs{$smpl2}{$smpl1} = 1;
        $all_samples{$smpl1}{count}++;
        $all_samples{$smpl2}{count}++;
    }
    close $fh;


    #Read our index file and store the locations of the composite quant file
    #for each sample;
    open my $ifh, '<', $opt_i
        or die "Unable to open file $opt_i for reading on $host ($!). Stopped";
    my %smpl2type;
    my %dna_project2lfn;
    while (my $line = <$ifh>) {
        chomp $line;
        my ($set, $type, $smpl, $qfn, $lfn) = split(/\t/, $line);
        if ($all_samples{$smpl}) {
            #This is a real sample id
            $all_samples{$smpl}{file} = $lfn;
        } else {
            #This isn't a sample id. It's the DNA_chip project and the value
            #is actually the 'DNA_chip.<project_name>' and theirs only one
            #file for the whole project.
            $dna_project2lfn{$smpl} = $lfn;
        }
        $smpl2type{$smpl} = $type;
    }
    close $ifh;

    #Go through all the samples and use the icdb index to look up the range of
    #lines that correspond to the data for this sample.
    my %files;
    foreach my $smpl (keys %all_samples) {
        my $file = $all_samples{$smpl}{file};
        if (!$file) {
            #This must be a DNA_chip project. Strip off the sample ID and fnd
            #the file in %dna_project2lfn and add the type under the full
            #sample id. Yuck.
            my ($type, $pname, $raw_smpl);
            if ($smpl =~ m/^([^.]+)\.([^.]+)\.(.*)$/) {
                ($type, $pname, $raw_smpl) = ($1, $2, $3);
            } else {
                die "Expected id of the form <Type>.<ProjectName>.<SampleName> Got $smpl. Stopped";
            }
            $file = $dna_project2lfn{"$type.$pname"};
            $smpl2type{$smpl} = $type;
            $all_samples{$smpl}{file} = $file;
        }
        my $href = $files{$file}{cdb_href};
        if (!$href) {
            my $cdb_fn = $file . '.icdb';
            my $cdb_obj = tie my %cdb_index, 'CDB_File', $cdb_fn
               or die "Unable to tie to $cdb_fn with CDB_File on $host ($!). Stopped";
            $href = \%cdb_index;
            $files{$file}{cdb_href} = $href;
        }
        my $data = $href->{$smpl};
        if ($data) {
            my ($loc, $lines) = split(/\t/, $data);
            if ($lines) {
                $all_samples{$smpl}{location} = $loc;
                $all_samples{$smpl}{lines} = $lines;
            }
        } else {
            warn "No data for $smpl\n" if ($DEBUG);
        }
    }

    #Go through and clear out all the cdb objects and open the corresponding
    #files
    foreach my $smpl (keys %all_samples) {
        my $file = $all_samples{$smpl}{file};
        delete $files{$file}{cdb_href};
        my $fh = $files{$file}{fh};
        if (!$fh) {
            open $fh, $file
               or die "Unable to open file $file on $host ($!).  Stopped";
            $files{$file}{fh} = $fh;
        }
    }

    #Create a temp directory in local scratch
    my $wdn = tempdir(DIR => $local_dn, CLEANUP=>!$DEBUG);
    my $host = `hostname`;
    chomp $host;
    warn "Working directory for pdist is $wdn on $host\n" if ($DEBUG);

    #Now we will go through our sets of samples in what I hope is a reasonably
    #rational way. We're going to order our pairs by the most commonly
    #occuring samples and deal with each commonly occuring sample first.
    my @sorted_samples = sort {scalar keys %{$all_pairs{$b}} <=> scalar keys %{$all_pairs{$a}}}
                               keys %all_pairs;

    my @out1;
    my @out2;
    foreach my $smpl1 (@sorted_samples) {
        #we may have already finished with this sample
        if ($all_pairs{$smpl1} and %{$all_pairs{$smpl1}}) {
            foreach my $smpl2 (keys %{$all_pairs{$smpl1}}) {
                if ($all_pairs{$smpl2}) {
                    if ($all_samples{$smpl1}{lines} and
                        $all_samples{$smpl2}{lines}) {
                        push @out1, $smpl1;
                        push @out2, $smpl2;
                    }
                    delete $all_pairs{$smpl1}{$smpl2};
                    delete $all_pairs{$smpl2}{$smpl1};
                }
            }
        }
    }

    #retrieve and print the data with appropriate counts;
    my $qfn1 = "$wdn/in_quant1.txt";
    my $qfn2 = "$wdn/in_quant2.txt";
    foreach my $sel (1..2) {
        my ($ofn, @out);
        if ($sel == 1) {
            $ofn = $qfn1;
            @out = @out1;
        } else {
            $ofn = $qfn2;
            @out = @out2;
        }
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing on $host ($!). Stopped";

        while (my $smpl = shift @out) {
            warn "Doing $smpl\n" if ($DEBUG);
            my $count = 1;
            my $qdata = get_quant_data($files{$all_samples{$smpl}{file}}{fh},
                                       $smpl2type{$smpl},
                                       $all_samples{$smpl}{location},
                                       $all_samples{$smpl}{lines});
            if (!$qdata) {
                die "No location information for sample $smpl in "
                  . "$all_samples{$smpl}{file} from $opt_i\n"
                  . "loc=$all_samples{$smpl}{location} lines=$all_samples{$smpl}{lines} on $host\n";
            }
            while ($out[0] and $out[0] eq $smpl) {
                shift @out;
                $count++;
            }
            print {$ofh} "->START $smpl $count\n";
            print {$ofh} $qdata;
        }
    }
    #call the perl wrapper for Xiwen's pairwise distance code
    if (-s $qfn1 and -s $qfn2) {
        my $cmd = "$dist_bin -o $opt_o -w $wdn $qfn1 $qfn2";
        (system($cmd) == 0)
          or die "Unable to run cmd $cmd on host $host($!). Stopped";
    } 

    exit;
}
elsif ($opt_T eq 'combine') {

    #$0  -T combine -o fn in_dn

    my $in_dn = shift;

    my @in_fns = glob("$in_dn/*");

    my $heads = 0;
    if ($opt_o =~ m{/}) {
        (my $odn = $opt_o) =~ s{\/[^\/]*$}{};
        mkpath($odn);
    }
    open my $ofh, '>', $opt_o
      or die "Unable to open file $opt_o for writing on $host ($!). Stopped";
    foreach my $fn (@in_fns) {
        open my $fh, '<', $fn
          or die "Unable to open file $fn for reading on $host ($!). Stopped";
        my $title_str = <$fh>;
        $title_str =~ s/\s+$//;
        my @titles = split(/\t/, $title_str);

        #We only care about some of the columns
        if (   $titles[0] ne 'NAME_1'
            or $titles[1] ne 'NAME_2'
            or $titles[5] ne 'SIZE')
        {
            die "Unexpected file format for file $fn on $host. Stopped";
        }

        if (!$heads) {
            print {$ofh} join("\t", @titles[ 0, 1, 5, 6 .. $#titles ]), "\n";
            $heads = 1;
        }
        while (my $line = <$fh>) {
            $line =~ s/\s+$//;
            my @sp = split(/\t/, $line);
            print {$ofh} join("\t", @sp[ 0, 1, 5, 6 .. $#titles ]), "\n";
        }
    }
    close $ofh;

    exit;
}
elsif ($opt_T eq 'mds') {

    #$0  -T mds -o pref in_fn

    my $fn = shift;

    #call mds wrapper script
    my $cmd = "$mds_bin -o $opt_o $fn";
    (system($cmd) == 0)
      or die "Unable to run cmd $cmd on $host ($!). Stopped";

    exit;
}
else {
    die "Impossible to get here. Stopped";
}
exit;

sub order_var_list {
    my ($v2s_lref, $s2c_href, $total_wanted) = @_;

    #First iteration we just order by the  total number of samples
    if (!%$s2c_href) {
        return sort {scalar keys %{$v2s_lref->[$b]} 
                              <=> 
                     scalar keys %{$v2s_lref->[$a]}}
                0..$#$v2s_lref;
    } else {
        my @var_idx2weight;
        foreach my $var_idx (0..$#$v2s_lref) {
            my $weight = sum(map {$total_wanted - ($s2c_href->{$_}||0)} keys %{$v2s_lref->[$var_idx]});
            $var_idx2weight[$var_idx] = $weight//0;
        }
        return sort {$var_idx2weight[$b] <=> $var_idx2weight[$a]} 0..$#$v2s_lref;
    }
}
sub report_variants {
    my ($fn, $type, $ofn, $min_depth, $min_maf, $v_href) = @_;

    my %var2cov_sample;
    my %var2het_sample;
    my %sample2var;

    open my $fh, '<', $fn
        or die "Unable to open file $fn for reading on $host ($!). Stopped";
    while (my $line = <$fh>) {
        $line =~ s/\s+$//;
        my ($chr, $pos, $smpl, $reads) = split(/\t/, $line);
        next if (!$v_href->{$chr}{$pos});
        my $var_key = "$chr:$pos";
        if ($type eq 'quant') {
            my ($minor_cnt, $major_cnt) = split(/:/, $reads);
            my $depth = $minor_cnt + $major_cnt;
            my $maf = $minor_cnt/$major_cnt;
            if ($depth >= $min_depth) {
                $var2cov_sample{$var_key}{$smpl} = 1;
                $sample2var{$smpl}{$var_key} = 1;
                if ($maf >= $min_maf) {
                    $var2het_sample{$var_key}{$smpl} = 1;
                }
            }
        } else { #type is snp
            my ($al1, $al2) = split(//, $reads);
            $var2cov_sample{$var_key}{$smpl} = 1;
            $sample2var{$smpl}{$var_key} = 1;
            if ($al1 ne $al2) {
                $var2het_sample{$var_key}{$smpl} = 1;
            }
        }
    }
    my $total_cov_vars = scalar keys %var2cov_sample;
    my $total_het_vars = scalar keys %var2het_sample;
    my $total_samples = scalar keys %sample2var;

    open my $ofh, '>', $ofn
        or die "Unable to open file $ofn for writing on $host ($!). Stopped";
    print {$ofh} "Class\tName\tCount\tTotal\tPercent\n";
    while (my ($var, $r) = each %var2cov_sample) {
        my $smpl_cnt = scalar keys %$r;
        my $pct = sprintf('%.2f', 100 * $smpl_cnt/$total_samples);
        print {$ofh} "Samples/CoveredVar\t$var\t$smpl_cnt\t$total_samples\t$pct\n";
    }
    undef %var2cov_sample;
    while (my ($var, $r) = each %var2het_sample) {
        my $smpl_cnt = scalar keys %$r;
        my $pct = sprintf('%.2f', 100 * $smpl_cnt/$total_samples);
        print {$ofh} "Samples/HetVar\t$var\t$smpl_cnt\t$total_samples\t$pct\n";
    }
    undef %var2het_sample;

    while (my ($smpl, $r) = each %sample2var) {
        my $var_cnt = scalar keys %$r;
        my $pct = sprintf('%.2f', 100 * $var_cnt/$total_cov_vars);
        print {$ofh} "Vars/Sample\t$smpl\t$var_cnt\t$total_cov_vars\t$pct\n";
    }

    #Below report is nice to have, but current implementation is way too slow.
    #Hours for a relatively small set of 12,000 variants across 1300 samples.
    #I'm just killing it for now pending a more efficient implementation
    #and/or a compelling need for the information.
##    my %smpl2smpl;
##    my $tim_cnt = 0;
##    foreach my $smpl1 (keys %sample2var) {
##        my @smpl1_vars = keys %{$sample2var{$smpl1}};
###        warn "var count is ", scalar @smpl1_vars, "\n";
###        my $t0 = Benchmark->new();
##        foreach my $smpl2 (keys %sample2var) {
##            next if ($smpl1 eq $smpl2);
##            next if (exists $smpl2smpl{$smpl2}{$smpl1});
##            ###Below takes 5-10 sec per smpl1 (for about 1300 smpl2s and 12,900 variants)
##                #my @common_var = grep {$sample2var{$smpl2}{$_}} @smpl1_vars;
##                #$smpl2smpl{$smpl1}{$smpl2} = scalar @common_var;
##            ###Below also takes 5-10 sec per count 
##            my $cnt = 0;
##            my $r = $sample2var{$smpl2};
##            foreach my $var (@smpl1_vars) {
##                $cnt++ if ($r->{$var});
##            }
##            $smpl2smpl{$smpl1}{$smpl2} = $cnt;
##        }
###        my $t1 = Benchmark->new();
###        warn "Time1 = ", timestr(timediff($t1, $t0)), "\n";
##    }
##
##    #Record numbers of samples with equal numbers of shared covered variants and
##    #record pairs of samples with very low numbers of shared covered variants.
##    #Definition of very low is less than 10% of the variant total.
##    my %shared_counts;
##    my $num_pairs = 0;
##    foreach my $smpl1 (keys %sample2var) {
##        foreach my $smpl2 (keys %sample2var) {
##            next if ($smpl1 eq $smpl2);
##            $num_pairs++;
##            my $cnt = $smpl2smpl{$smpl1}{$smpl2}||$smpl2smpl{$smpl2}{$smpl1};
##            if (!defined $cnt) {
##                warn "No defined value for $smpl1 vs $smpl2\n";
##                next;
##            }
##            my $pct = sprintf('%.2f', 100 * $cnt/$total_cov_vars);
##            $shared_counts{$cnt}++;
##            if ($cnt/$total_cov_vars < .1) {
##                print {$ofh} "Sample-Sample_Low_Shared-Vars\t$smpl1-$smpl2\t$cnt\t$total_cov_vars\t$pct\n";
##            }
##        }
##    }
##
##    foreach my $shared_cnt (sort {$a <=> $b} keys %shared_counts) {
##        my $cnt = $shared_counts{$shared_cnt};
##        my $pct = sprintf('%.2f', 100 * $cnt/$num_pairs);
##        print {$ofh} "Sample-Sample_Shared-Var\_Counts\t$shared_cnt\t$cnt\t$num_pairs\t$pct\n";
##    }

    close $ofh;
}

#If type is SNP we need to reformat the data from:
#Sample Genotype Chrom Pos
# To:
#Sample Chrom  Pos     Warnings        Depth   Alleles RefBase AReads  GReads  TReads CReads  Comments
sub get_quant_data {
    my ($fh, $type, $loc, $lines) = @_;
    seek($fh, $loc, 0);

    my $data;
    while ($lines) {
        my $line = <$fh>;
        if ($type eq 'snp' or $type eq 'DNA_chip') {
            chomp $line;
            my ($smpl, $gt, $chr, $pos);
            if ($type eq 'snp') { 
                ($smpl, $gt, $chr, $pos) = split(/\t/, $line);
            } elsif ($type eq 'DNA_chip') {
                #Same idea but input order is different.
                ($smpl, $chr, $pos, $gt) = split(/\t/, $line);
            }
            my ($acnt,$gcnt,$tcnt,$ccnt) = (0,0,0,0);
            my @alleles = split(//, $gt);
            my $all_cnt = 1;
            if ($alleles[0] ne $alleles[1]) {
                $all_cnt = 2;
            }
            foreach my $al (@alleles) {
                if ($al eq 'A') {
                    $acnt += 50;
                } elsif ($al eq 'G') {
                    $gcnt += 50;
                } elsif ($al eq 'T') {
                    $tcnt += 50;
                } elsif ($al eq 'C') {
                    $ccnt += 50;
                }
            }
            $line = "$smpl\t$chr\t$pos\t\t100\t$all_cnt\tN\t$acnt\t$gcnt\t$tcnt\t$ccnt\t\n";
        } elsif ($type ne 'quant') { 
            die "Unexpected type $type. Stopped";
        }
        $data .= $line;
        $lines--;
    }
    return $data;
}

sub pos_limit_quant {
    my ($pos_fn, $out2in_href, $in2smpl_href, $in2type_href) = @_;

    foreach my $ofn (keys %$out2in_href) {
        
        my %empty_samples;
        my $tmp_fn = "${ofn}.tmp";

        if ($ofn =~ m{/}) {
            (my $odn = $ofn) =~ s/\/[^\/]+$//;
            mkpath($odn);
        }
        my $icdb_fn = "$ofn.icdb";
        open my $cfh, "|$dat_bin|$cdbmake_bin $icdb_fn $icdb_fn.tmp"
           or die "Unable to open $dat_bin and $cdbmake_bin ($!) on $host. Stopped";

        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing on $host ($!). Stopped";

        my $multiple = 0;
        foreach my $fn (@{$out2in_href->{$ofn}}) {
            #$fn may be a comma delimited list of quant files, change to space
            #so we can run through cat
            my $cmd_fn = $fn;
            if ($cmd_fn =~ m/,/) {
                $cmd_fn =~ s/,/ /g;
                $multiple = 1;
            }
            my $cat_cmd = "cat $cmd_fn";
            if ($cmd_fn =~ m/\.gz/) {
                $cat_cmd = "zcat $cmd_fn";
            }
            my $smpl = $in2smpl_href->{$fn};
            if ($in2type_href->{$fn} eq 'snp') {
                #figure out which columns contain the chr and position
                if ($multiple) {
                    die "Can't handle combining multiple SNP files.  Stopped";
                }
                my $title_ln = `head $fn`;
                $title_ln =~ s/\s+$//;
                my @titles = split(/\t/, $title_ln);
                my ($chr_col, $pos_col, $gt_col);
                foreach my $i (0..$#titles) {
                    if ($titles[$i] eq 'Chromosome') {
                        $chr_col = $i + 1;
                    } elsif ($titles[$i]  eq 'Chromosomal Position') {
                        $pos_col = $i + 1;
                    } elsif ($titles[$i] eq 'Forward Strand Base Calls') {
                        $gt_col = $i + 1;
                    }
                }
                if (!$chr_col or !$pos_col or !$gt_col) {
                    die "Unexpected column heads for SNP input file $fn.  Stopped";
                }
                $cat_cmd .= "|cut -f $chr_col,$pos_col,$gt_col|sed 's/\\t/\\tchr/'|sed 's/\$/\\t/'";
            }
            #use fgrep to do a quick compression to just the positions wanted.
            my $cmd = "$cat_cmd |fgrep -f $pos_fn >$tmp_fn";
            #If we've got multiple quant input files we need to sort by
            #chr and position.
            if ($multiple) {
               $cmd = "$cat_cmd |fgrep -f $pos_fn |sort -k1,1 -k2,2n >$tmp_fn";
            }
            #warn "CMD=$cmd\n";
            $cmd = "/bin/bash -c \"set -o pipefail;$cmd\"";
            my $status = system($cmd);
            if ($status/256 == 1) {
                #fgrep found nothing, record this.
                $empty_samples{$smpl} = 1;
            } elsif ($status != 0) {
                die "Unable to execute $cmd ($!) on $host. Stopped";
            } else {
                #read in the temporary file, add the sample name column, 
                #combine lines from separate assay level quant files to a
                #single sample level (if required) and
                #concatenate it with the final output file and record where it
                #starts and the number of lines.
                my $start = tell($ofh);
                my $num_lines = 0;
                #If we don't have multiple quant files to combine, just spew
                #things out.
                if (!$multiple) {
                    open my $fh, '<', $tmp_fn
                        or die "Unable to open file $tmp_fn for reading ($!) on $host.  Stopped";
                    while (my $line = <$fh>) {
                        $num_lines++;
                        print {$ofh} "$smpl\t$line";
                    }
                    close $fh;
                } else {
                    #combine data from multiple quants into a single sample
                    #level.
                    my ($cur_chr, $cur_pos, %info);
                    open my $fh, '<', $tmp_fn
                        or die "Unable to open file $tmp_fn for reading ($!) on $host.  Stopped";
                    while (my $line = <$fh>) {
                        my ($chr, $pos, $w, $dpth, $al, $ref,
                            $a_cnt, $g_cnt, $t_cnt, $c_cnt) 
                           = split(/\t/, $line);
                        if (    $cur_chr
                            and ( ($chr ne $cur_chr)
                                 or ($pos ne $cur_pos) ) ) {
                            print {$ofh} join("\t", $smpl, $cur_chr, $cur_pos,
                                              $info{warn}, $info{depth},
                                              $info{alleles}, $info{ref},
                                              $info{a}||0, $info{g}||0,
                                              $info{t}||0, $info{c}||0,
                                              ''), "\n";
                            $num_lines++;
                            %info = ();
                        }
                        $cur_chr = $chr;
                        $cur_pos = $pos;
                        $info{warn} = $w;
                        $info{depth} += $dpth;
                        $info{ref} = $ref;
                        $info{alleles} = $al;  ##could be wrong. Not currently used
                        $info{a} += $a_cnt;
                        $info{g} += $g_cnt;
                        $info{t} += $t_cnt;
                        $info{c} += $c_cnt;
                    }
                    if (%info) {
                        #flush the last one
                        print {$ofh} join("\t", $smpl, $cur_chr, $cur_pos,
                                          $info{warn}, $info{depth},
                                          $info{alleles}, $info{ref},
                                          $info{a}||0, $info{g}||0,
                                          $info{t}||0, $info{c}||0,
                                          ''), "\n";
                        $num_lines++;
                    }
                    close $fh;
                }
                print {$cfh} "$smpl\t$start\t$num_lines\n";
            }
        }
        unlink $tmp_fn;
        close $ofh;
        close $cfh;
        if (%empty_samples) {
            my $wfn = "$ofn.warn";
            open my $wfh, '>', $wfn
                or die "Unable to open file $wfn for writing on $host ($!). Stopped";
            foreach my $smpl (keys %empty_samples) {
                print {$wfh} "$smpl\n";
            }
            close $wfh;
        }
    }
}

sub pos_limit_dna_chip {
    my ($set, $type, $pos_fn, $in_vcf, $ofn) = @_;

    #Read the first few lines of the VCF file to get the sample name to column
    #mapping.
    #Then, use fgrep to limit to just the variant positions of interest
    #Then, read the file and emit genotypes in sample major order.

    open my $fh, "zcat $in_vcf|" 
        or die "Unable to open file $in_vcf for reading with zcat ($!). Stopped";
    my @samples;
    LINE:
    while (my $line = <$fh>) {
        $line =~ s/\R$//;
        if (!@samples) {
            if ($line =~ m/^#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT/i) {
                my @heads = split(/\t/, $line);
                @samples = @heads[9..$#heads];
                last LINE;
            } elsif ($line !~ m/^#/) {
                die "Badly formatted VCF file. No header line found among "
                  . "initial '#' lines. Stopped";
            }
            next LINE;
        }
    }
    close $fh;

    my $tmp_fn = "${ofn}.tmp";

    if ($ofn =~ m{/}) {
        (my $odn = $ofn) =~ s/\/[^\/]+$//;
        mkpath($odn);
    }

    my $cmd = "zcat $in_vcf|fgrep -f $pos_fn >$tmp_fn";
    (system ($cmd) == 0 or !-s $tmp_fn)
       or die "Unable to $cmd ($!). Stopped";
  


   #Reat in all the data (not that much since we fgrepped out just want we
   #need.
    my %info;
    open $fh, '<', $tmp_fn
        or die "Unable to open file $tmp_fn for reading ($!). Stopped";
    while (my $line = <$fh>) {
        my ($chr, $pos, $id, $ref, $alt, $qual, $filt, $info, $format, @gt) 
           = split(/\t/, $line);
        my @gt2nuc = ($ref, split(/,/, $alt));
        foreach my $i (0..$#gt) {
            if ($gt[$i] !~ m/\./) {
                my @num = split(/\//, $gt[$i]);
                my $nuc = $gt2nuc[$num[0]] . $gt2nuc[$num[1]];
                $info{$samples[$i]}{$chr}{$pos} = $nuc;
            }
        }
    }
    close $fh;
    unlink($tmp_fn);

    my %empty_samples;
    my $icdb_fn = "$ofn.icdb";
    open my $cfh, "|$dat_bin|$cdbmake_bin $icdb_fn $icdb_fn.tmp"
       or die "Unable to open $dat_bin and $cdbmake_bin ($!) on $host. Stopped";
    open my $ofh, '>', $ofn
      or die "Unable to open file $ofn for writing ($!) on $host. Stopped";
     foreach my $smpl (@samples) {
         my $long_smpl = "$set.$smpl";
         if (!$info{$smpl}) {
             $empty_samples{$smpl} = 1;
             next;
         }
         my $start = tell($ofh);
         my $num_lines = 0;
         foreach my $chr (sort keys %{$info{$smpl}}) {
             foreach my $pos (sort {$a<=>$b} keys %{$info{$smpl}{$chr}}) {
                 print {$ofh} join("\t", $long_smpl, $chr, $pos, $info{$smpl}{$chr}{$pos}), "\n";
                 $num_lines++;
             }
         }
         print {$cfh} "$long_smpl\t$start\t$num_lines\n";
      }
      close $ofh;
      close $cfh;
      if (%empty_samples) {
          my $wfn = "$ofn.warn";
          open my $wfh, '>', $wfn
              or die "Unable to open file $wfn for writing on $host ($!). Stopped";
          foreach my $smpl (keys %empty_samples) {
              print {$wfh} "$smpl\n";
          }
          close $wfh;
      }
}
