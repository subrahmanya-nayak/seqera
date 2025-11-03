#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  generate_base_quality_note_warn.pl
#
#        USAGE:  ./generate_base_quality_note_warn.pl
#
#  DESCRIPTION:
#       Generate QC_Note_Warn warnings and exclusions for
#           base quality
#
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  James Scherschel
#      VERSION:  0.01
#      CREATED:  04/18/18
#     REVISION:  ---
#     REVISION HISTORY:
#     0.05 John Calley 10/13/2020
#       --Added fastq_QC/combined_fastx.txt as a required input file.
#     0.04 John Calley 10/12/2020
#       --Changed group bioinfo to bioinfo-unxgds
#     0.03 John Calley 12/12/2018
#       --I missed changing key-value-pairs in the output to new standard
#       'details'
#     0.02 John Calley 11/29/2018
#       --Added this header section and 'john-ized' the script significantly
#       --Adapted to the new qc_note_warn standards.
#===============================================================================
use strict;
use warnings FATAL => 'all'; 
use Getopt::Std;
use File::Basename;
use Cwd qw(abs_path);

use FindBin;
use lib $FindBin::Bin;
use qc_warn_util qw(initial_processing newer_inputs output_writable);



#Reference thresholds (circa Jan 2016)
my @requiredColumns = ('assayId', 'meanNormQualityAbsDelta', 'SSE', 'maxBaseNumber', 'meanBaseQualityReadIC', 'fractionalAreaUnderMaxQuality', 'fractionalAreaUnder20');
my $meanNormQualityAbsDeltaWarnGE = 0.015;
my $ssePerBaseWarnGE = 0.001;
my $meanBaseQualityReadICWarnLE = 40.0;
my $fractionalAreaUnderMaxQualityWarnLE = 0.80;
my $fractionalAreaUnderMaxQualityNoteLE = 0.84;
my $fractionalAreaUnder20WarnLE = 0.95;
my $fractionalAreaUnder20NoteLE = 0.99;

my $bubbleUpAssayFraction = 0.95;
my $noNoteWarnReported = 1;

my @not_project_types = qw(DNA_chip);

our ($opt_v, $opt_t, $opt_f, $opt_p, $opt_x);
my $usage = <<"END_USAGE";
$0 [-t] [-f] [-v] [-p] [-x] <results_dir>
[-t]     --Run in test mode. Check to see if it makes sense/is possible to run the script.
           Write one of the following to stdout:
              UpToDate         --output is newer than inputs. There's no reason to run.
              NotRunnable<tab><Reason>  --The script cannot or should not run for reasons 
                                          described by the Reason string after the tab character.
                                          Reasons include:CannotWriteResults,InappropriateProject,
                                          MissingInputFiles(listed)
              Runnable         --Script can and should be run.
[-p]     --Print to stdout a space delimited list of the project types for which this script 
           is not appropriate. Results dir is not required for -p.
[-f]     --Force the script to run and update all final and intermediate results.
[-v]     --Report progress info.
[-x]     --Honor assay.exclude='T' and sample.exclude='T' flags (ignored by default)
[-g gn]  --Override the automatically detemined genome with this one. Appropriate particularly 
           for older projects where the automatic determination doesn't work.
               Legal values are: human_37 or human_38

<results_dir> A valid genomic results directory.

Default behavior is to 'do the right thing'. Update if possible and
appropriate. Do nothing if there is nothing to be done. Fail if it appears
that an update is needed and appropriate but it cannot be accomplished for
some reason.

NOTE: If run on old TCGA projects there may be an assay naming problem that
needs to be addressed by updating the assay names in
fastq_QC/combined_fastx.txt and in expression_qc/fastq/.
END_USAGE

if (!getopts('vtfpx')) {
    die $usage, "\n";
}
if ($opt_p) {
    print join(' ', @not_project_types), "\n";
    exit;
}
elsif ($#ARGV != 0) {
    die "$usage\n";
}
$opt_x||=0;

my $rdn = abs_path(shift);

my $odn           = "$rdn/meta_data";
my $bq_metrics_fn = "$rdn/expression_qc/fastq/assay2baseQualityQCMetrics.txt";
my $ofn           = "$odn/QC_basequality_results.txt";
my $fastx_fn      = "$rdn/fastq_QC/fastx_report.txt";
my @input_fns     = ($bq_metrics_fn, $fastx_fn);

my (%a2s, %s2m, %a2m);
my ($status, $benign) =
  initial_processing($rdn, \@not_project_types, \@input_fns, $ofn,
                     $opt_v, \%a2s, \%s2m, \%a2m);

#Initial processing only checks to see if the bq_metricsfile is newer than the
#qc_note_warn file. We need to check to see if the bq_metrics file needs to be
#generated and if so, generate it and then run the qc_note_warn.
my ($run_metrics, $run_qc) = (0,0);

if ($status =~ m/^Runnable/ or $status =~ m/^UpToDate/ or $status =~ m/NotRunnable\tMissingInputFiles/) {
    if (-s $fastx_fn and ($opt_f or !-s $bq_metrics_fn)) {
        $run_metrics = 1;
        $status = 'Runnable'; #over-ride missing input files.
        $benign = 1;
    }
    if ($run_metrics or $status =~ m/^Runnable/) {
        $run_qc = 1;
    }
}

#Check that we can write intermediate file if we need to
if ($run_metrics) {
    my $ofn = $bq_metrics_fn;
    if (!output_writable($ofn)) {
        $status = "NotRunnable\tCannotWriteResults($ofn)\n";
    }
}


if ($opt_t) {
    print "$status\n";
    exit;
}

if (!$opt_f and $status =~ m/^UpToDate/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
}
elsif (!$benign) {
    die "$status";
}
elsif (!$run_metrics and !$run_qc and $status !~ m/^Runnable/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
}

#We're good to go.
if ($opt_v) {
    warn "Status\t$status\tExecuting\n";
}


# Create metric file if needed
#if ($run_metrics) {
#    #my $cmd = "generateBaseQualityQCMetrics.pl -r $rdn";
 #   my $cmd = "java -cp /fsx/home/l085649/nf-lly-human-gsnap-rnaseq/pipeline/lib/cfg/javacodes/util/qc_note_warn/fastq_qc BaseQualityQCCalculator results/fastq_QC/fastx_report.txt expression_qc/fastq/assay2baseQualityQCMetrics.txt 50 -1 -1";
#   warn "Executing command: $cmd \n" if ($opt_v);
#    (system($cmd) == 0)
#       or die "Unable to execute $cmd\n($!). Stopped";
#}


#Create sample2assay mapping
my %s2a = ();
foreach my $asy (keys %a2s)
{
    if (not exists $s2a{$a2s{$asy}})
    {
        $s2a{$a2s{$asy}} = [];
    }
    push @{$s2a{$a2s{$asy}}}, $asy;
}
my $expectedSampleCount = 0+(keys %s2a);
my $expectedAssayCount = 0+(keys %a2s);
if ($expectedSampleCount == 0 and $expectedAssayCount == 0)
{
    die("ERROR: No assay-to-sample and no metadata fetched via get_meta \n");
}
print "Expecting $expectedAssayCount assays for $expectedSampleCount samples based on get_meta...\n" if ($opt_v);


#we probably need to consider read 1/2...  Check to decide.
my $foundReadNbrSuffix = 0;
open(IFH, $bq_metrics_fn) or die("Could not open $bq_metrics_fn for reading \n");
{
    my $assayIdColIdx = -1;
    my $headerLine = readline(IFH);
    chomp $headerLine;
    my @arr = split(/\t/, $headerLine);
    for (my $i=0; $i<@arr; $i++)
    {
        if ($arr[$i] eq 'assayId')
        {
            $assayIdColIdx = $i;
            last;
        }
    }
    if ($assayIdColIdx == -1)
    {
        close(IFH);
        die "ERROR: Failed to find assayId column in $bq_metrics_fn \n";
    }
    my $splitFieldCount = ($assayIdColIdx == @arr-1)?(0+@arr):(1+@arr);
    my ($directAssayIdMatchCount, $sansSuffixAssayIdMatchCount) = (0,0);
    while(<IFH>)
    {
        chomp;
        @arr = split(/\t/, $_, $splitFieldCount);
        if (@arr > $assayIdColIdx)
        {
            my $assayId = $arr[$assayIdColIdx];
            if (exists $a2s{$assayId})
            {
                $directAssayIdMatchCount++;
            }
            #if ($assayId =~ /^(.+)-[12]$/)
            if ($assayId =~ /^(.+?)_([12])?_fastx\.txt$/)
            {
                my $sansSuffixAssayId = $1;
                if (exists $a2s{$sansSuffixAssayId})
                {
                    $sansSuffixAssayIdMatchCount++;
                }
            }
        }
    }
    close(IFH);
    if ($directAssayIdMatchCount == $expectedAssayCount)
    {
        #presume no suffix to strip
    }
    elsif ($sansSuffixAssayIdMatchCount == $expectedAssayCount)
    {
        $foundReadNbrSuffix = 1;
    }
    else
    {
        #not all matched either way, so go with the majority and let this be caught in fatal errors later in the code
        $foundReadNbrSuffix = ($sansSuffixAssayIdMatchCount >= $directAssayIdMatchCount)?1:0;
    }
}


#open the input file and verify required column headers
open(IFH, $bq_metrics_fn) or die("Could not open $bq_metrics_fn for reading \n");
my %requiredColumnToIdx = (); foreach my $requiredColumn (@requiredColumns) { $requiredColumnToIdx{$requiredColumn} = -1; }
my $maxRequiredColumnIdx = -1;
{
    my $headerLine = readline(IFH);
    chomp $headerLine;
    my @arr = split(/\t/, $headerLine);
    for (my $i=0; $i<@arr; $i++)
    {
        if (exists $requiredColumnToIdx{$arr[$i]})
        {
            $requiredColumnToIdx{$arr[$i]} = $i;
            $maxRequiredColumnIdx = $i;
        }
    }
    my @missingRequiredColumns = ();
    foreach my $requiredColumn (sort { $a cmp $b } keys %requiredColumnToIdx)
    {
        if ($requiredColumnToIdx{$requiredColumn} == -1)
        {
            push @missingRequiredColumns, $requiredColumn;
        }
    }
    if (@missingRequiredColumns > 0)
    {
        die "At least one required column not found in ".$bq_metrics_fn.': '.join(', ', @missingRequiredColumns)."\n";
    }
}

#Since we need results at three levels (assay, sample, and project) and the input files are expected to be fairly small,
#  load all data of interest from the input file...
#Expect to need to keep read-1/2 data for each assay.
my %sampleToAssayToReadToRequiredData = ();
my %mappedAssayReadToLineNbr = ();
my %mappedAssays = ();
my %unmappedAssays = ();
my $lineNbr = 1;
my $maxReadNbr = -1;
while(<IFH>)
{
    $lineNbr++;
    chomp;
    my @arr = split(/\t/);
    if (@arr > $maxRequiredColumnIdx)
    {
        my $assayId;
        my $assayReadId = $arr[$requiredColumnToIdx{'assayId'}];
        $mappedAssayReadToLineNbr{$assayReadId} = $lineNbr;

        #verify the assay-to-sample mapping exists
        # Might need to re-write assay ids to strip a read number suffix!!!
        my $readNbr = 1;
        if ($foundReadNbrSuffix)
        {
            if ($assayReadId =~ /^(.+?)_([12])?_fastx\.txt$/)
            {
                my $sansSuffixAssayId = $1;
                $readNbr = $2;
                if (exists $a2s{$sansSuffixAssayId})
                {
                    $assayId = $sansSuffixAssayId;
                    $maxReadNbr = (($maxReadNbr < $readNbr)?$readNbr:$maxReadNbr);
                }
                else
                {
                    $unmappedAssays{$sansSuffixAssayId."(-$readNbr)"} = 1;
                    next;
                }
            }
        }
        else
        {
            if (exists $a2s{$assayReadId})
            {
                $assayId = $assayReadId;
            }
            else
            {
                $unmappedAssays{$assayId} = 1;
                next;
            }
        }
        $mappedAssays{$assayId} = 1;

        my $sampleId = $a2s{$assayId};
        if (not exists $sampleToAssayToReadToRequiredData{$sampleId})
        {
            $sampleToAssayToReadToRequiredData{$sampleId} = {};
        }
        if (not exists $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId})
        {
            $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId} = {};
        }
        if (exists $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr})
        {
            die "Assay ID $assayId ".(($foundReadNbrSuffix==1)?"(read $readNbr) ":'')."on line $mappedAssayReadToLineNbr{$assayReadId} and repeated on line $lineNbr of $bq_metrics_fn\n";
        }
        $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr} = {};
        foreach my $requiredColumn (@requiredColumns)
        {
            if ($requiredColumn eq 'assayId') { next; }
            $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{$requiredColumn} = $arr[$requiredColumnToIdx{$requiredColumn}];
        }
    }
}
close(IFH);


#assay, sample, and read count checks
{
    my @fatalErrors = ();
    if ((0+(keys %unmappedAssays)) > 0)
    {
        push @fatalErrors, "ERROR: Not all assays were not mapped to samples.  Unmapped assays: ",join(', ',sort { lc($a) cmp lc($b) } keys %unmappedAssays),"\n";
    }
    if ($expectedSampleCount > 0+(keys %sampleToAssayToReadToRequiredData))
    {
        my @missingSamples = ();
        foreach my $expectedSampleId (sort { lc($a) cmp lc($b) } keys %s2a)
        {
            if (not exists $sampleToAssayToReadToRequiredData{$expectedSampleId})
            {
                push @missingSamples, $expectedSampleId;
            }
        }
        push @fatalErrors, "ERROR: Not all expected samples were found in $bq_metrics_fn.  Missing samples: ",join(", ",@missingSamples),"\n";
    }
    if ($expectedAssayCount > 0+(keys %mappedAssays))
    {
        my @missingAssays = ();
        foreach my $expectedAssayId (sort { lc($a) cmp lc($b) } keys %a2s)
        {
            if (not exists $mappedAssays{$expectedAssayId})
            {
                push @missingAssays, $expectedAssayId;
            }
        }
        push @fatalErrors, "ERROR: Not all expected assays were found in $bq_metrics_fn.  Missing assays: ",join(", ",@missingAssays),"\n";
    }
    if (@fatalErrors == 0)
    {
        my @missingAssayReads = ();
        foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleToAssayToReadToRequiredData)
        {
            foreach my $assayId (sort { lc($a) cmp lc($b) } keys %{$sampleToAssayToReadToRequiredData{$sampleId}})
            {
                for (my $readNbr=1; $readNbr<=$maxReadNbr; $readNbr++)
                {
                    if (not exists $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr})
                    {
                        push @missingAssayReads, $assayId.'-'.$readNbr;
                    }
                }
            }
        }
        if (@missingAssayReads > 0)
        {
            push @fatalErrors, "ERROR: Not all expected reads were found.  Missing reads: ".join(', ', @missingAssayReads)."\n";
        }
    }
    if (@fatalErrors > 0)
    {
        die join("\n", @fatalErrors)."\n";
    }
}


#create any necessary directories
my $outputDir = dirname($ofn);
if (not -e $outputDir)
{
    my @nonexistentDirs = ($outputDir);
    while (not -e $nonexistentDirs[0])
    {
        unshift @nonexistentDirs, dirname($nonexistentDirs[0]);
    }
    shift @nonexistentDirs;
    foreach my $dirToCreate (@nonexistentDirs)
    {
        system "mkdir ".(($opt_v)?'-v':'')." $dirToCreate";
        system "chown ".(($opt_v)?'-v':'')." :bioinfo-unxgds $dirToCreate";
        system "chmod ".(($opt_v)?'-v':'')." g+rxw $dirToCreate";
    }
}


#create and start writing the output file
open(OFH, '>'.$ofn) or die("Could not open $ofn for writing \n");
print OFH "sample\tassay\taction\treason\tdetails\n";


#Keep the check logic simple...
# Run each assay through each check and then
# bubble them up if they occur in >= 95% (or the $bubbleUpAssayFraction) of the assays
#Tally notes and warns independently to control how bubble-up occurs
#Loop over read numbers and flag assays then tally at sample and project levels
my %assayIdToNoteWarnToFlag = ();
my %sampleIdToNoteWarnToAssayTally = ();
my $totalAssayCountKey = 'total assay count';
my %projectNoteWarnToAssayTally = ($totalAssayCountKey,0);
my %noteWarnsEncountered = ();
foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleToAssayToReadToRequiredData)
{
    if ($opt_x and
        exists $s2m{$sampleId} and exists $s2m{$sampleId}->{'sample.exclude'} and $s2m{$sampleId}->{'sample.exclude'} eq 'T')
    {
        next;
    }
    $sampleIdToNoteWarnToAssayTally{$sampleId} = {};

    my $sampleAssayCount = 0;
    foreach my $assayId (sort { lc($a) cmp lc($b) } keys %{$sampleToAssayToReadToRequiredData{$sampleId}})
    {
        if ($opt_x and
            exists $a2m{$assayId} and exists $a2m{$assayId}->{'assay.exclude'} and $a2m{$assayId}->{'assay.exclude'} eq 'T')
        {
            next;
        }
        $assayIdToNoteWarnToFlag{$assayId} = {};
        $sampleAssayCount++;

        #loop over readNbrs and flag assay if any associated read trips a threshold
        for (my $readNbr=1; $readNbr<=$maxReadNbr; $readNbr++)
        {
            if (not exists $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}) { next; }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'meanNormQualityAbsDelta'} >= $meanNormQualityAbsDeltaWarnGE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'meanNormQualityAbsDeltaWarn'} = 1;
                $noteWarnsEncountered{'meanNormQualityAbsDeltaWarn'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'meanBaseQualityReadIC'} <= $meanBaseQualityReadICWarnLE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'meanBaseQualityReadICWarn'} = 1;
                $noteWarnsEncountered{'meanBaseQualityReadICWarn'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'SSE'} > 0 and $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'maxBaseNumber'} > 0 and
                $sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'SSE'}/$sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'maxBaseNumber'} >= $ssePerBaseWarnGE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'ssePerBaseWarn'} = 1;
                $noteWarnsEncountered{'ssePerBaseWarn'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'fractionalAreaUnderMaxQuality'} <= $fractionalAreaUnderMaxQualityWarnLE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityWarn'} = 1;
                $noteWarnsEncountered{'fractionalAreaUnderMaxQualityWarn'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'fractionalAreaUnderMaxQuality'} <= $fractionalAreaUnderMaxQualityNoteLE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'} = 1;
                $noteWarnsEncountered{'fractionalAreaUnderMaxQualityNote'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'fractionalAreaUnder20'} <= $fractionalAreaUnder20WarnLE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Warn'} = 1;
                $noteWarnsEncountered{'fractionalAreaUnder20Warn'} = 1;
            }
            if ($sampleToAssayToReadToRequiredData{$sampleId}->{$assayId}->{$readNbr}->{'fractionalAreaUnder20'} <= $fractionalAreaUnder20NoteLE)
            {
                $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'} = 1;
                $noteWarnsEncountered{'fractionalAreaUnder20Note'} = 1;
            }
        }

        #tally flags at project and sample levels
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'meanNormQualityAbsDeltaWarn'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'meanNormQualityAbsDeltaWarn'}++;
            $projectNoteWarnToAssayTally{'meanNormQualityAbsDeltaWarn'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'meanBaseQualityReadICWarn'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'meanBaseQualityReadICWarn'}++;
            $projectNoteWarnToAssayTally{'meanBaseQualityReadICWarn'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'ssePerBaseWarn'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'ssePerBaseWarn'}++;
            $projectNoteWarnToAssayTally{'ssePerBaseWarn'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityWarn'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnderMaxQualityWarn'}++;
            $projectNoteWarnToAssayTally{'fractionalAreaUnderMaxQualityWarn'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnderMaxQualityNote'}++;
            $projectNoteWarnToAssayTally{'fractionalAreaUnderMaxQualityNote'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Warn'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnder20Warn'}++;
            $projectNoteWarnToAssayTally{'fractionalAreaUnder20Warn'}++;
        }
        if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'})
        {
            $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnder20Note'}++;
            $projectNoteWarnToAssayTally{'fractionalAreaUnder20Note'}++;
        }
    }
    $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey} = $sampleAssayCount;
    $projectNoteWarnToAssayTally{$totalAssayCountKey} += $sampleAssayCount;
}
if (0+(keys %noteWarnsEncountered) > 0 and $projectNoteWarnToAssayTally{$totalAssayCountKey} > 0)
{
    my %projectLevelNoteWarnReported = ();
    my $projectAssayCount = $projectNoteWarnToAssayTally{$totalAssayCountKey};
    my $projectLevelAssayCountCutoff = $projectAssayCount*$bubbleUpAssayFraction;
    my $noteWarnEncountered;

    $noteWarnEncountered = 'meanNormQualityAbsDeltaWarn';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\twarn\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                            }
                        }
                    }
                }
            }
        }
    }

    $noteWarnEncountered = 'meanBaseQualityReadICWarn';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\twarn\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                            }
                        }
                    }
                }
            }
        }
    }

    $noteWarnEncountered = 'ssePerBaseWarn';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\twarn\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                            }
                        }
                    }
                }
            }
        }
    }

    $noteWarnEncountered = 'fractionalAreaUnderMaxQualityWarn';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
            #only say it once
            delete $noteWarnsEncountered{'fractionalAreaUnderMaxQualityNote'};
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                        #only say it once
                        delete $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnderMaxQualityNote'};
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'})
                            {
                                delete $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'};
                            }
                        }
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\twarn\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                                #only say it once
                                if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'})
                                {
                                    delete $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnderMaxQualityNote'};
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    $noteWarnEncountered = 'fractionalAreaUnder20Note';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\tnote\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\tnote\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\tnote\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                            }
                        }
                    }
                }
            }
        }
    }
    $noteWarnEncountered = 'fractionalAreaUnder20Warn';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
            #only say it once
            delete $noteWarnsEncountered{'fractionalAreaUnder20Note'};
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\twarn\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                        #only say it once
                        delete $sampleIdToNoteWarnToAssayTally{$sampleId}->{'fractionalAreaUnder20Note'};
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'})
                            {
                                delete $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'};
                            }
                        }
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\twarn\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                                #only say it once
                                if (exists $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'})
                                {
                                    delete $assayIdToNoteWarnToFlag{$assayId}->{'fractionalAreaUnder20Note'};
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    $noteWarnEncountered = 'fractionalAreaUnder20Note';
    if (exists $noteWarnsEncountered{$noteWarnEncountered})
    {
        if ($projectNoteWarnToAssayTally{$noteWarnEncountered} >= $projectLevelAssayCountCutoff)
        {
            print OFH "*\t*\tnote\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
            $noNoteWarnReported = 0;
        }
        else
        {
            foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %sampleIdToNoteWarnToAssayTally)
            {
                my $sampleLevelAssayCountCutoff = $sampleIdToNoteWarnToAssayTally{$sampleId}->{$totalAssayCountKey}*$bubbleUpAssayFraction;
                if (exists $sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered})
                {
                    if ($sampleIdToNoteWarnToAssayTally{$sampleId}->{$noteWarnEncountered} >= $sampleLevelAssayCountCutoff)
                    {
                        print OFH "$sampleId\t*\tnote\tBaseQuality: $noteWarnEncountered\tassay-fraction=".sprintf('%.4f',$projectNoteWarnToAssayTally{$noteWarnEncountered}/$projectAssayCount)."\n";
                        $noNoteWarnReported = 0;
                    }
                    else
                    {
                        foreach my $assayId (sort { lc($a) cmp lc($b) } @{$s2a{$sampleId}})
                        {
                            if (exists $assayIdToNoteWarnToFlag{$assayId}->{$noteWarnEncountered})
                            {
                                print OFH "$sampleId\t$assayId\tnote\tBaseQuality: $noteWarnEncountered\t\n";
                                $noNoteWarnReported = 0;
                            }
                        }
                    }
                }
            }
        }
    }
}


#close out the output file and set permissions
if ($noNoteWarnReported == 1)
{
    if ($projectNoteWarnToAssayTally{$totalAssayCountKey} == 0)
    {
        print OFH "*\t*\twarn\tBaseQuality: No assays\thonoredExcludeFlags=$opt_x\n";
    }
    else
    {
        print OFH "*\t*\tnote\tBaseQuality: No warnings\thonoredExcludeFlags=$opt_x\n";
        print "No issues identified\n" if ($opt_v);
    }
}
else
{
    print "At least one potential issue found\n" if ($opt_v);
}
close(OFH);
system "chown ".(($opt_v)?'-v':'')." :bioinfo-unxgds $ofn";
system "chmod ".(($opt_v)?'-v':'')." g+rw $ofn";


