#!/usr/bin/perl

#
#===============================================================================
#
#         FILE:  generateSampleLevelSexInferenceFile.pl
#
#  DESCRIPTION:
#                Goal:  Write a file of sample-level sex inference data 
#                       The column set might change over time, so column headers should be held immutable (and not of fixed order/index)
#
#        FILES:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  James E Scherschel (jes), <js@lilly.com>
#      COMPANY:  Eli Lilly & Co.
#      VERSION:  1.0
#      CREATED:  ---
#     REVISION:  ---
# Revision History:
#   0.06 John Calley 7/31/2019
#     --It was dying if it didn't recognize the project type. Changed this to
#     a warning and let it try anyway. Easiest way to deal with the parlous
#     state of Tempus derived data for the moment at least.
#   0.05 John Calley 7/13/2018
#     --Fixed capitalization of Exome project type.
#   0.04 James Scherschel 6/20/2018
#     --Switched chomps to trailing whitespace trim
#   0.03 James Scherschel 9/20/2017
#     --Added dependency on metadata.pm for get_project_type to make arg
#       warnings appropriate by project type
#   0.02 James Scherschel 5/2/17
#     --Revamped to include chrY fingerprints and CNP "gender" predictions

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use File::Basename;

use FindBin;
use lib "$FindBin::Bin";
use meta_data qw(get_project_type);


#Options:
# v:verbose / s:silent
# r:results root dir
# a:chrX-het-fingerprints-file
# b:simplistic-sample-level-RPM file (expression data for chrY)
#   c:pseudo-housekeeping non-pseudo-autosomal chrY entrez gene ids
# d:chrY fingerprint file
# e:Copy Number Pipeline gender predictions directory
# o:output-file
our %opts;
getopts('vsr:a:b:c:d:e:o:', \%opts);


my $outputFileHeaderLine = join("\t", ( 'SampleID',                             #  0
                                        'chrXFPLength',                         #  1
                                        'chrXFPCallCount',                      #  2
                                        'chrXFPHetCount',                       #  3
                                        'chrYSimplisticRPMGenesCount',          #  4
                                        'chrYSimplisticRPMGenesDetectedCount',  #  5
                                        'chrYSimplisticRPMCummRPM',             #  6
                                        'chrYFPLength',                         #  7
                                        'chrYFPCallCount',                      #  8
                                        'cnpGenderScore',                       #  9
                                        'cnpGenderPrediction',                  # 10
                                        'InferredSex' ) )."\n";                 # 11


#per John, remap some predictions to hopefully avoid confusion...
my %sexEvidenceRemap = ('..',  '.',
                        'XxO', 'Xx',
                        'XXO', 'XX',
                       );


#defaults
my $verbose = 1;
my $resultsRootDir = './';
my $chrXHetFPFile = './expression_qc/fingerprint/sample2chrXHetFingerprint.txt';
my $sampleLevelRPMFile = './raw_counts/simplistic_sample_level_rpm.txt';
my $chrYPseudoHousekeepingGenes = '7544,8653,9086,8284,7404,9087,8287,6192,64595,22829,246126,352887,5616,83869,246119,90665,83259,100873962,352896,10034,386691,10033,100419733,100506003,386729,643199,359793,100419726,286554,100128894,442479';
my $chrYFPFile = './expression_qc/fingerprint/sample2chrYFingerprint.txt';
my $cnpGenderPredictionsDir = './../../work/CNP/finaltable/'; #eg <rrd>/../../work/CNP/finaltable/<sample-id>-cnr-gender.txt';
my $outputFile = './expression_qc/sex/sample_level_sex_inference.txt';


sub contains
{
    my ($setRef, $value) = @_;
    my $retval = 0;
    foreach my $setMember (@{$setRef})
    {
        if ($setMember eq $value)
        {
            $retval = 1;
            last;
        }
    }
    return $retval;
}

sub areArgsValid
{
    my $validArgs = (@ARGV == 0 and (0+(keys %opts)) > 0)?1:0;

    my $verbose = (exists $opts{'v'})?1:0;
    my $opt;

    # -r
    $opt = 'r';
    my $resultsRootDir = './';
    if (exists $opts{$opt})
    {
        if (not -d $opts{$opt})
        {
            warn "Specified results root directory is not a directory: $opts{$opt}\n";
            $validArgs = 0;
        }
        else
        {
            $resultsRootDir = $opts{$opt};
            $resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');
        }
    }

    my $projectType = get_project_type($resultsRootDir);
    if ($validArgs == 1 and contains(['RiboProfiling','miRSeq','Exome','DNA_chip:snp6','DNA_chip','RNASeq'], $projectType) != 1)
    {
        warn "Unknown or invalid project type: $projectType. Things may or may not work appropriately.\n";
    }

    #Make sure that it looks like we have at least SOME info...
    my ($foundXInfo, $foundYInfo) = (0, 0);

    # -a <chrX-het-fingerprints-file>
    $opt = 'a';
    if (exists $opts{$opt})
    {
        if ($opts{$opt} =~ /^\.\//)
        {
            if (not -r $resultsRootDir.$opts{$opt})
            {
                warn "Cannot read specified chrX heterzygosity fingerprints file: $resultsRootDir$opts{$opt}\n";
            }
            else
            {
                $foundXInfo = 1;
            }
        }
        else
        {
            if (not -r $opts{$opt})
            {
                warn "Cannot read specified chrX heterzygosity fingerprints file: $opts{$opt}\n";
            }
            else
            {
                $foundXInfo = 1;
            }
        }
    }
    else
    {
        if (not -r $resultsRootDir.$chrXHetFPFile and contains(['exome','DNA_chip:snp6','DNA_chip','RNASeq'], $projectType) == 1)
        {
            warn "Cannot read default chrX heterzygosity fingerprints file: $resultsRootDir$chrXHetFPFile\n";
        }
        else
        {
            $foundXInfo = 1;
        }
    }

    # -b <simplistic-sample-level-RPM file (expression data for chrY)>
    $opt = 'b';
    if (exists $opts{$opt})
    {
        if ($opts{$opt} =~ /^\.\//)
        {
            if (not -r $resultsRootDir.$opts{$opt})
            {
                warn "Cannot read specified simplistic sample-level RPM file to obtain chrY expression: $resultsRootDir$opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
        else
        {
            if (not -r $opts{$opt})
            {
                warn "Cannot read specified simplistic sample-level RPM file to obtain chrY expression: $opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
    }
    else
    {
        if (not -r $resultsRootDir.$sampleLevelRPMFile and contains(['RNASeq'], $projectType) == 1)
        {
            warn "Cannot read default simplistic sample-level RPM file to obtain chrY expression: $resultsRootDir$sampleLevelRPMFile\n";
        }
        else
        {
            $foundYInfo = 1;
        }
    }

    # -c <pseudo-housekeeping non-pseudo-autosomal chrY entrez gene ids>
    $opt = 'c';
    if (exists $opts{$opt})
    {
        my @entrezIds = split(/,/, $opts{$opt});
        my $badId = 0;
        foreach my $entrezId (@entrezIds)
        {
            if ($entrezId !~ /^\d+$/)
            {
                $badId = 1;
                last;
            }
        }
        if (@entrezIds == 0)
        {
            warn "No Entrez Ids specified\n" if ($verbose == 1);
        }
        if ($badId)
        {
            warn "Bad Entrez Id specified: $opts{$opt}\n" if ($verbose == 1);
        }
    }

    # d:chrY fingerprint file
    $opt = 'd';
    if (exists $opts{$opt})
    {
        if ($opts{$opt} =~ /^\.\//)
        {
            if (not -r $resultsRootDir.$opts{$opt})
            {
                warn "Cannot read specified chrY fingerprints file: $resultsRootDir$opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
        else
        {
            if (not -r $opts{$opt})
            {
                warn "Cannot read specified chrY fingerprints file: $opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
    }
    else
    {
        if (not -r $resultsRootDir.$chrYFPFile and contains(['exome','DNA_chip:snp6','DNA_chip','RNASeq'], $projectType) == 1)
        {
            warn "Cannot read default chrY fingerprints file: $resultsRootDir$chrYFPFile\n";
        }
        else
        {
            $foundYInfo = 1;
        }
    }

    # e:Copy Number Pipeline gender predictions directory
    $opt = 'e';
    if (exists $opts{$opt})
    {
        if ($opts{$opt} =~ /^\.\//)
        {
            if (not -d $resultsRootDir.$opts{$opt})
            {
                warn "Specified CNP gender predictions directory is not a valid directory: $resultsRootDir$opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
        else
        {
            if (not -d $opts{$opt})
            {
                warn "Specified CNP gender predictions directory is not a valid directory: $opts{$opt}\n";
            }
            else
            {
                $foundYInfo = 1;
            }
        }
    }
    else
    {
        if (not -d $resultsRootDir.$cnpGenderPredictionsDir and contains(['exome'], $projectType) == 1)
        {
            warn "Default CNP gender predictions directory not found: $resultsRootDir$cnpGenderPredictionsDir\n";
        }
        else
        {
            $foundYInfo = 1;
        }
    }

    if ($foundXInfo == 0 and $foundYInfo == 0)
    {
        warn "Unable to proceed.  No chrX/chrY information found.\n";
        $validArgs = 0;
    }

    # -o: light-weight check that we can (probably) write the output...
    if (exists $opts{'o'})
    {
        if ($opts{'o'} =~ /^\.\//)
        {
            if ((not -e $resultsRootDir.$opts{'o'} and not -w $resultsRootDir)
                or (-e $resultsRootDir.$opts{'o'} and not -w $resultsRootDir.$opts{'o'}))
            {
                warn "Cannot write output file: $resultsRootDir$opts{'o'}\n";
                $validArgs = 0;
            }
        }
        else
        {
            if (-e $opts{'o'} and not -w $opts{'o'})
            {
                warn "Cannot write output file: $opts{'o'}\n";
                $validArgs = 0;
            }
        }
    }

    return $validArgs;
}

if (@ARGV != 0 or areArgsValid() == 0)
{
    die("SYNTAX: perl $0 [-v] [-s] [-r <results-root-directory>] [-x <sample-level-chrX-het-fingerprints-file>] [-y <simplistic-sample-level-rpm-file-for-chrY>] [-o <output-file>]\n".
        "        \n".
        "        Options:\n".
        "            -s specifies \"silent\" (silent by default)\n".
        "            -v specifies \"verbose\" and supersedes -s\n".
        "            -r defaults to $resultsRootDir\n".
        "            -a defaults to $chrXHetFPFile\n".
        "            -b defaults to $sampleLevelRPMFile\n".
        "            -c defaults to $chrYPseudoHousekeepingGenes\n".
        "            -d defaults to $chrYFPFile\n".
        "            -e defaults to $cnpGenderPredictionsDir\n".
        "            -o defaults to $outputFile\n".
        "\n".
        "        Notes:\n".
        "            At least one option must be specified. \n".
        "            Each option specified using -a, -b, -d, -e, and -o will be treated as relative to <results-root-directory> if it matches /^\\.\\// \n".
        "\n\n");
}


#overlay options on defaults
$resultsRootDir = (exists $opts{'r'})?$opts{'r'}:$resultsRootDir;
$resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');

$chrXHetFPFile = (exists $opts{'a'})?$opts{'a'}:$chrXHetFPFile;
$chrXHetFPFile = (($chrXHetFPFile =~ /^\.\//)?($resultsRootDir):'').$chrXHetFPFile;

$sampleLevelRPMFile = (exists $opts{'b'})?$opts{'b'}:$sampleLevelRPMFile;
$sampleLevelRPMFile = (($sampleLevelRPMFile =~ /^\.\//)?($resultsRootDir):'').$sampleLevelRPMFile;
$chrYPseudoHousekeepingGenes = (exists $opts{'c'})?$opts{'c'}:$chrYPseudoHousekeepingGenes;

$chrYFPFile = (exists $opts{'d'})?$opts{'d'}:$chrYFPFile;
$chrYFPFile = (($chrYFPFile =~ /^\.\//)?($resultsRootDir):'').$chrYFPFile;

#eg file name: <rrd>/../../work/CNP/finaltable/<sample-id>-cnr-gender.txt;
$cnpGenderPredictionsDir = (exists $opts{'e'})?$opts{'e'}:$cnpGenderPredictionsDir;
$cnpGenderPredictionsDir = (($cnpGenderPredictionsDir =~ /^\.\//)?($resultsRootDir):'').$cnpGenderPredictionsDir;
$cnpGenderPredictionsDir = $cnpGenderPredictionsDir.(($cnpGenderPredictionsDir =~ /\/$/)?'':'/');

$outputFile = (exists $opts{'o'})?$opts{'o'}:$outputFile;
$outputFile = (($outputFile =~ /^\.\//)?($resultsRootDir):'').$outputFile;

if ($verbose == 1)
{
    print "Using results root dir: $resultsRootDir\n";
    print "Using chrX heterozygosity fingerprints file: $chrXHetFPFile\n";
    print "Using simplistic sample-level RPM file: $sampleLevelRPMFile\n";
    print "Using RPM file chrY Entrez Ids: $chrYPseudoHousekeepingGenes\n";
    print "Using chrY fingerprints file: $chrYFPFile\n";
    print "Using CNP gender predictions dir: $cnpGenderPredictionsDir\n";
    print "Using output file: $outputFile\n\n";
}


#our %call2recode = ('./.',0, '0/0',1, '0/1',2, '1/1',3, '.|.',0, '0|0',1, '0|1',2, '1|0',2, '1|1',3 );
our $b64Charset = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
our @b64arr = split(//, $b64Charset);
our %b64toIdx = ();
for (my $i=0; $i<@b64arr; $i++)
{
    $b64toIdx{$b64arr[$i]} = $i;
}

sub convertFromBase64To0123
{
    my ($b64fingerprint) = @_;
    my @triples = split(//, $b64fingerprint);
    my $calls = '';
    for (my $i=0; $i<@triples; $i++)
    {
        my $var1 = ($b64toIdx{$triples[$i]} & 48) >> 4;
        my $var2 = ($b64toIdx{$triples[$i]} & 12) >> 2;
        my $var3 = ($b64toIdx{$triples[$i]} &  3) >> 0;
        $calls .= $var1.$var2.$var3;
    }
    return $calls;
}


my %chrXYSampleIds = ();

############################
##                        ##
## chrX FP heterozygosity ##
##                        ##
############################
my %sampleId2chrXFPCounts = (); #hash to [fp-length, call-count, het-count]
my $no_chrXFPCounts = "\t\t";

my $lineNbr = 0;
if (-r $chrXHetFPFile)
{
    open(IFH, $chrXHetFPFile) or die("Could not open $chrXHetFPFile for reading\n");
    while(<IFH>)
    {
        $lineNbr++;
        if (not /^#/)
        {
            s/\s+$//;
            my @arr = split(/\t/);
            if (@arr >= 2)
            {
                if ($arr[1] =~ /^[ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+\/]+$/)
                {
                    my $fp0123 = convertFromBase64To0123($arr[1]);
                    my @calls = split(//, $fp0123);

                    my ($noCallCnt, $hetCnt) = (0,0);
                    for (my $i=0; $i < @calls; $i++)
                    {
                        my $call = $calls[$i];
                        if ($call eq '0')
                        {
                            $noCallCnt++;
                        }
                        elsif ($call eq '2')
                        {
                            $hetCnt++;
                        }
                    }
                    
                    if (exists $sampleId2chrXFPCounts{$arr[0]})
                    {
                        warn "Found a duplicate sample id ($arr[0]) on line $lineNbr\n";
                    }
                    else
                    {
                        my $callCnt = @calls-$noCallCnt;
                        $sampleId2chrXFPCounts{$arr[0]} = [0+@calls, $callCnt, $hetCnt];
                        $chrXYSampleIds{$arr[0]} = 1;
                    }
                }
                else
                {
                    warn "Invalid fingerprint for sample $arr[0] on line $lineNbr: $arr[2]\n";
                }
            }
            else
            {
                warn "Skipped chrX het fingerprint file $chrXHetFPFile line #$lineNbr: $_\n";
            }
        }
    }
    close(IFH);
}
if ($verbose == 1)
{
    my $sampleCount = 0+(keys %sampleId2chrXFPCounts);
    print "Read $lineNbr lines from $chrXHetFPFile --> $sampleCount unique sample ids found\n\n";
}


#############################
##                         ##
##   chrY RPM expression   ##
##                         ##
#############################
my %sampleId2chrYRPMInfo = (); #hash to [checked-gene-count, detected-gene-count, cumm-rpm]
my $no_chrYRPMInfo = "\t\t";

my @chrYDiscriminatingGeneList = split(/,/,$chrYPseudoHousekeepingGenes);
if ($verbose == 1) { print "Using total RPM for the following Entrez gene ids to detect chrY expression:\n\t".join(', ',@chrYDiscriminatingGeneList)."\n"; }

my %chrYGeneHash = ();
foreach my $geneId (@chrYDiscriminatingGeneList)
{
    $chrYGeneHash{$geneId} = 1;
}
my %colIdx2sampleId = ();

if (-r $sampleLevelRPMFile)
{
    open(IFH, $sampleLevelRPMFile) or die("Could not read $sampleLevelRPMFile \n");
    my $header = readline(IFH);
    $header =~ s/\s+$//;
    my @arr = split(/\t/, $header);
    for (my $i=9; $i<@arr; $i++)
    {
        if (exists $sampleId2chrYRPMInfo{$arr[$i]})
        {
            warn "Found a duplicate sample id ($arr[$i]) in column ".($i+1)."\n";
        }
        $colIdx2sampleId{$i} = $arr[$i];
        $sampleId2chrYRPMInfo{$arr[$i]} = [0+@chrYDiscriminatingGeneList, 0, 0.0];
        $chrXYSampleIds{$arr[$i]} = 1;
    }
    my $expectedFieldCount = 0+@arr;
    if ($verbose == 1)
    {
        my $sampleCount = 0+(keys %sampleId2chrYRPMInfo);
        print "Found $sampleCount unique sample ids in $sampleLevelRPMFile\nChecking for chrY RPM gene expression...\n";
    }
    #if ((0+(keys %sampleId2chrXCounts)) != (0+(keys %sampleId2chrYCummRPM)))
    #{
    #    #could warn, but this might be "normal" based on exclude flags...
    #}

    while (<IFH>)
    {
        s/\s+$//;
        @arr = split(/\t/);
        if (@arr == $expectedFieldCount)
        {
            if (exists $chrYGeneHash{$arr[0]} and $arr[3] eq 'Unique')
            {
                $chrYGeneHash{$arr[0]}++;
                for (my $i=9; $i<@arr; $i++)
                {
                    $sampleId2chrYRPMInfo{$colIdx2sampleId{$i}}->[1]++;
                    $sampleId2chrYRPMInfo{$colIdx2sampleId{$i}}->[2] += (0.0+$arr[$i]);
                }
            }
        }
    }
    close(IFH);
}
if ($verbose)
{
    my $geneCount = 0;
    foreach my $geneId (keys %chrYGeneHash)
    {
        if ($chrYGeneHash{$geneId} > 1)
        {
            $geneCount++;
        }
    }
    print "Found $geneCount of ".(0+@chrYDiscriminatingGeneList)." possible chrY genes of interest\n\n";
}


#############################
##                         ##
##   chrY FP               ##
##                         ##
#############################
my %sampleId2chrYFPCounts = (); #hash to [fp-length, call-count]
my $no_chrYFPCounts = "\t";

$lineNbr = 0;
if (-r $chrYFPFile)
{
    open(IFH, $chrYFPFile) or die("Could not open $chrYFPFile for reading\n");
    while(<IFH>)
    {
        $lineNbr++;
        if (not /^#/)
        {
            s/\s+$//;
            my @arr = split(/\t/);
            if (@arr >= 2)
            {
                if ($arr[1] =~ /^[ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+\/]+$/)
                {
                    my $fp0123 = convertFromBase64To0123($arr[1]);
                    my @calls = split(//, $fp0123);

                    my $callCnt = 0;
                    for (my $i=0; $i < @calls; $i++)
                    {
                        if ($calls[$i] ne '0')
                        {
                            $callCnt++;
                        }
                    }
                    
                    if (exists $sampleId2chrYFPCounts{$arr[0]})
                    {
                        warn "Found a duplicate sample id ($arr[0]) on line $lineNbr\n";
                    }
                    else
                    {
                        $sampleId2chrYFPCounts{$arr[0]} = [0+@calls, $callCnt];
                        $chrXYSampleIds{$arr[0]} = 1;
                    }
                }
                else
                {
                    warn "Invalid fingerprint for sample $arr[0] on line $lineNbr: $arr[2]\n";
                }
            }
            else
            {
                warn "Skipped chrY fingerprint file $chrXHetFPFile line #$lineNbr: $_\n";
            }
        }
    }
    close(IFH);
}
if ($verbose == 1)
{
    my $sampleCount = 0+(keys %sampleId2chrYFPCounts);
    print "Read $lineNbr lines from $chrYFPFile --> $sampleCount unique sample ids found\n\n";
}


############################
##                        ##
## CNP gender predictions ##
##                        ##
############################
my %sampleId2cnpGenderPredictionInfo = (); #hash to [numeric-value, prediction]
my $no_cnpGenderPredictionInfo = "\t";

if (-d $cnpGenderPredictionsDir)
{
    print "Reading CNP gender predictions from $cnpGenderPredictionsDir ...\n" if ($verbose ==1);
    opendir(DH, $cnpGenderPredictionsDir) or die("Could not read file list for CNP gender predictions directory: $cnpGenderPredictionsDir \n");
    my @files = readdir(DH);
    @files = sort { lc($a) cmp lc($b) } @files;
    closedir(DH);

    foreach my $file (@files)
    {
        if ($file =~ /^(.+)-cnr-gender\.txt$/)   #eg <sample-id>-cnr-gender.txt
        {
            my $sampleId = $1;
            open(IFH, $cnpGenderPredictionsDir.$file) or die("Could not open CNP gender prediction file $cnpGenderPredictionsDir$file for reading \n");
            my $line = readline(IFH); #egs: COS-0924.cnr\tFemale\t+0.277 | COS-0925.cnr\tMale\t-0.511
            close(IFH);
            $line =~ s/\s+$//;

            my @arr = split(/\t/, $line);
            if (@arr != 3)
            {
                warn "Ignoring malformed CNP gender prediction file: $cnpGenderPredictionsDir$file\n";
            }
            else
            {
                if ($arr[0] =~ /^(.+)\.cnr$/)
                {
                    $arr[0] = $1;
                    if ($arr[0] ne $sampleId)
                    {
                        warn "Ignoring unexpected sample id ($arr[0]) in CNP gender prediction file $cnpGenderPredictionsDir$file \n";
                    }
                    elsif ($arr[1] ne 'Female' and $arr[1] ne 'Male')
                    {
                        warn "Ignoring unexpected sample id ($arr[0]) in CNP gender prediction file $cnpGenderPredictionsDir$file due to unexpected gender value: $arr[1] \n";
                    }
                    else
                    {
                        #file system chould ensure that we don't have any duplicate files/sampleIds
                        $sampleId2cnpGenderPredictionInfo{$sampleId} = [$arr[1], $arr[2]];
                        $chrXYSampleIds{$arr[0]} = 1;
                    }
                }
                else
                {
                    warn "Ignoring CNP gender prediction file due to unexpected sample id format: $cnpGenderPredictionsDir$file\n";
                }
            }
        }
    }
}
if ($verbose == 1)
{
    my $sampleCount = 0+(keys %sampleId2cnpGenderPredictionInfo);
    print "Read gender predictions from $cnpGenderPredictionsDir --> $sampleCount unique sample ids found\n\n";
}


##########################
##                      ##
## sex inference output ##
##                      ##
##########################

my $outputDir = dirname($outputFile);
if (not -d $outputDir)
{
    my @nonexistentDirs = ($outputDir);
    while (not -d $nonexistentDirs[0])
    {
        unshift @nonexistentDirs, dirname($nonexistentDirs[0]);
    }
    shift @nonexistentDirs;
    foreach my $dirToCreate (@nonexistentDirs)
    {
        system "mkdir ".(($verbose == 1)?'-v':'')." $dirToCreate";
        system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $dirToCreate";
        system "chmod ".(($verbose == 1)?'-v':'')." g+rxw $dirToCreate";
    }
}
open(OFH, '>'.$outputFile) or die("Could not open $outputFile for writing\n");
print OFH $outputFileHeaderLine;
my @allSampleIds = sort { $a cmp $b } keys %chrXYSampleIds;
my %predictionCount = ();
my @chrXCategories = ('.', 'X', 'Xx', 'XX', 'XX', 'XX'); #0-5  For now, simply allow each source of information to bump up the level of evidence
my @chrYCategories = ('.', 'O', 'O',  'y',  'y',  'Y' ); #0-5  For now, simply allow each source of information to bump up the level of evidence
foreach my $sampleId (@allSampleIds)
{
    my $chrXCategory = 0; #ie, no data
    my $chrYCategory = 0; #ie, no data

    print OFH $sampleId;

    ### chrX Het FP ###
    if (exists $sampleId2chrXFPCounts{$sampleId} and $sampleId2chrXFPCounts{$sampleId}->[1] > 0)
    {
        print OFH "\t",join("\t",@{$sampleId2chrXFPCounts{$sampleId}});
        if ($sampleId2chrXFPCounts{$sampleId}->[0] > 0)
        {
            my $hetCount = $sampleId2chrXFPCounts{$sampleId}->[2];
            my $hetFrac = 1.0*$sampleId2chrXFPCounts{$sampleId}->[2]/$sampleId2chrXFPCounts{$sampleId}->[1];
            #From exploratory work:
            if ($hetCount == 0)
            {
                $chrXCategory = 1;
            }
            elsif ($hetCount <= 2)
            {
                $chrXCategory = 2;
            }
            elsif ($hetFrac < 0.01 and $hetCount <= 4)
            {
                $chrXCategory = 3;
            }
            elsif ($hetFrac < 0.02 and $hetCount <= 6)
            {
                $chrXCategory = 4;
            }
            else
            {
                $chrXCategory = 5;
            }
        }
    }
    else
    {
        print OFH "\t",$no_chrXFPCounts;
    }

    ### chrY RPM ###
    if (exists $sampleId2chrYRPMInfo{$sampleId})
    {
        print OFH "\t",join("\t",@{$sampleId2chrYRPMInfo{$sampleId}});
        my $chrYCummRPM = $sampleId2chrYRPMInfo{$sampleId}->[2];
        #From exploratory work:
        if ($chrYCummRPM < 1.0)
        {
            $chrYCategory = 1;
        }
        elsif ($chrYCummRPM < 3.0)
        {
            $chrYCategory = 2;
        }
        elsif ($chrYCummRPM < 7.0)
        {
            $chrYCategory = 3;
        }
        elsif ($chrYCummRPM < 14.0)
        {
            $chrYCategory = 4;
        }
        else
        {
            $chrYCategory = 5;
        }
    }
    else
    {
        print OFH "\t",$no_chrYRPMInfo;
    }

    ### chrY FP ###
    if (exists $sampleId2chrYFPCounts{$sampleId})
    {
        print OFH "\t",join("\t",@{$sampleId2chrYFPCounts{$sampleId}});
        if ($sampleId2chrYFPCounts{$sampleId}->[0] > 0)
        {
            my $chrYFPCallCount = $sampleId2chrYFPCounts{$sampleId}->[1];
            my $category = 0;

            #TOTALLY UNVALIDATED:
            if ($chrYFPCallCount <= 2)
            {
                $category = 1;
            }
            elsif ($chrYFPCallCount <= 5)
            {
                $category = 2;
            }
            elsif ($chrYFPCallCount <= 10)
            {
                $category = 3;
            }
            elsif ($chrYFPCallCount <= 20)
            {
                $category = 4;
            }
            elsif ($chrYFPCallCount <= 30)
            {
                $category = 4;
            }
            else
            {
                $category = 5;
            }
            $chrYCategory = ($chrYCategory<$category)?$category:$chrYCategory;
        }
    }
    else
    {
        print OFH "\t",$no_chrYFPCounts;
    }

    ### CNP gender predictions ###
    my $cnpGenderPrediction = '';
    if (exists $sampleId2cnpGenderPredictionInfo{$sampleId})
    {
        print OFH "\t",join("\t",@{$sampleId2cnpGenderPredictionInfo{$sampleId}});

        #TOTALLY UNVALIDATED:
        if ($sampleId2cnpGenderPredictionInfo{$sampleId}->[1] eq 'Female')
        {
            $chrXCategory = ($chrXCategory<2)?2:$chrXCategory;
        }
        elsif ($sampleId2cnpGenderPredictionInfo{$sampleId}->[1] eq 'Male')
        {
            $chrYCategory = ($chrYCategory<3)?3:$chrYCategory;
        }
    }
    else
    {
        print OFH "\t",$no_cnpGenderPredictionInfo;
    }

    #convert to a "sex evidence code"
    my $predictedSexGenotype = $chrXCategories[$chrXCategory].$chrYCategories[$chrYCategory];

    #per John, remap some predictions to hopefully avoid confusion...
    if (exists $sexEvidenceRemap{$predictedSexGenotype}) { $predictedSexGenotype = $sexEvidenceRemap{$predictedSexGenotype}; }

    #tally the call
    if (not exists $predictionCount{$predictedSexGenotype})
    {
        $predictionCount{$predictedSexGenotype} = 0;
    }
    $predictionCount{$predictedSexGenotype}++;

    #close out the line of output  :-)
    print OFH "\t",$predictedSexGenotype,"\n";
}
close(OFH);
if ($verbose == 1)
{
    print "Wrote $outputFile -- Predictions: \n";
    foreach my $predictedSexGenotype (sort { lc($a) cmp lc($b) } keys %predictionCount)
    {
        print "\t",$predictedSexGenotype,': ',$predictionCount{$predictedSexGenotype},"\n";
    }
}

system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $outputFile";
system "chmod ".(($verbose == 1)?'-v':'')." g+w $outputFile";

