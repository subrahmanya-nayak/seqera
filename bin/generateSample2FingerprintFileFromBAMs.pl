#!/bin/env perl

#
#===============================================================================
#
#         FILE:  generateSample2FingerprintFileFromBAMs.pl
#
#  DESCRIPTION:
#                Goal:  Generate sample-level fingerprints from (assay-level) BAMs
#                       Take something like ./sample2bam.txt (for assay-to-BAM) and get_meta (for assay-to-sample) and generate a fingerprint for each sample derived from all BAMs for the sample
#                
#                       Tested by comparing output for/against /lrlhps/genomics/prod/Oncology/tcga/user_data/rnaseq_oct2014/new_samples/read_PE/expression_qc/fingerprint/sample2fingerprint.txt
#                       using callFPCliquesForLargeSet.pl; All FP were exact matches to the HapMap quant derived FPs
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
#   0.05 John Calley 3/18/2020
#     -- Added some error checking.
#   0.04 James Scherschel 10/5/2017
#     -- Added logic to skip the first assay if reading it from an assay2sample file and it's called "AssayID"
#   0.03 James Scherschel 9/19/2017
#     -- No longer honoring sample.exclude flag
#        If all assays for a sample are excluded, a "no calls" fingerprint will be generated
#   0.02 James Scherschel 8/28/17
#     -- Added samtools executable option
#   0.01 James Scherschel 5/2/17
#     --Initial check-in...
#

use strict;
use warnings FATAL => 'all'; # FATAL => 'all';
use Getopt::Std;
use File::Basename;

use FindBin;
use lib "$FindBin::Bin";
use meta_data qw(get_meta make_assay2meta);


our %opts; #v:verbose; b:build_37/38; f:fingerprint-definition-file; r:results-root-dir; e: samtools-executable; l:list-of-assay-to-bam; m:assay.id-to-sample.id; d:min-read-depth-for-call; i:read-imbalance-limit; o:output-file
getopts('vsb:f:r:e:l:m:d:i:o:', \%opts);


my $verbose = 0;
my $genomeBuild = 'human_37';
my $fingerprintDir = '/lrlhps/apps/rnaseq/util/fingerprint/';
my $fingerprintDfn = $fingerprintDir.'fingerprint001-b37.txt';
my $resultsRootDir = './';
# my $samtoolsExecutable = '/lrlhps/apps/bioinfo/samtools/samtools-0.1.19/bin/samtools';
my $samtoolsExecutable = 'samtools';
my $assayToBamFile = '';
my $assayIdToSampleIdFile = '';
my $outputFile = './expression_qc/fingerprint/sample2fingerprint.txt';

my $maxImbalance = 0.18; #AA: [1.0-maxImbalance, 1.0] A reads; AB: [0.5-maxImbalance, 0.5+maxImbalance] each A reads and B reads; BB [1.0-maxImbalance, 1.0] B reads
my $minReadDepth = 5; # At 0.18 imbalance, a read depth of 5 is approximately the same as guessing for imbalanced expression of het variants...


sub areArgsValid
{
    my $validArgs = (@ARGV == 0 and (0+(keys %opts)) > 0)?1:0;

    # -b
    if (exists $opts{'b'})
    {
        if ($opts{'b'} !~ /^human_3[78]$/)
        {
            warn "Invalid genome build option: $opts{'b'}\n";
            $validArgs = 0;
        }
    }

    # -f
    if (exists $opts{'f'})
    {
        if (not -r $opts{'f'})
        {
            warn "Cannot read specified fingerprint definition file: $opts{'f'}\n";
            $validArgs = 0;
        }
    }

    # -r
    my $resultsRootDir = './';
    if (exists $opts{'r'})
    {
        if (not -d $opts{'r'})
        {
            warn "Specified results root directory is not a directory: $opts{'r'}\n";
            $validArgs = 0;
        }
        else
        {
            $resultsRootDir = $opts{'r'};
            $resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');
        }
    }

    # -e
    my $samtoolsExecutable = $samtoolsExecutable;
    if (exists $opts{'e'})
    {
        $samtoolsExecutable = $opts{'e'};
        if ($samtoolsExecutable eq '')
        {
            my $whichSamtools = `which samtools`;
            if (not $whichSamtools)
            {
                warn "samtools executable not accessible -- try: module load samtools\n";
                $validArgs = 0;
            }
        }
        elsif (!-x $samtoolsExecutable)
        {
            warn "samtools executable is not executable: $samtoolsExecutable\n";
            $validArgs = 0;
        }
    }
    elsif ($samtoolsExecutable eq '')
    {
        my $whichSamtools = `which samtools`;
        if (not $whichSamtools)
        {
            warn "samtools executable not accessible -- try: module load samtools\n";
            $validArgs = 0;
        }
    }
    elsif (!-x $samtoolsExecutable)
    {
        warn "samtools executable is not executable: $samtoolsExecutable\n";
        $validArgs = 0;
    }

    # -l
    if (exists $opts{'l'})
    {
        if ($opts{'l'} =~ /^\.\//)
        {
            if (not -r $resultsRootDir.$opts{'l'})
            {
                warn "Cannot read specified assay-to-BAM mapping file: $resultsRootDir$opts{'l'}\n";
                $validArgs = 0;
            }
        }
        else
        {
            if (not -r $opts{'l'})
            {
                warn "Cannot read specified assay-to-BAM mapping file: $opts{'l'}\n";
                $validArgs = 0;
            }
        }
    }

    # -m
    if (exists $opts{'m'})
    {
        my $mappingFile = $opts{'m'};
        if ($mappingFile ne '')
        {
            if ($mappingFile =~ /^\.\//)
            {
                if (not -r $resultsRootDir.$mappingFile)
                {
                    warn "Cannot read specified assay.id-to-sample.id mapping file: $opts{'m'}\n";
                    $validArgs = 0;
                }
            }
        }
    }

    # -d
    if (exists $opts{'d'})
    {
        if ($opts{'d'} !~ /^\d+$/ or $opts{'d'}<5)
        {
            warn "Malformed or invalid minimum read depth: $opts{'d'}\n";
            $validArgs = 0;
        }
    }

    # -i
    if (exists $opts{'i'})
    {
        if ($opts{'i'} !~ /^0?\.[12]?\d+$/ || $opts{'i'} < 0.1 || $opts{'i'} > 0.25)
        {
            warn "Malformed or invalid maximum allele imbalance: $opts{'i'}\n";
            $validArgs = 0;
        }
    }

    # -o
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

if (areArgsValid() == 0)
{
    die("\n".
        "SYNTAX: perl $0 [-v] [-s] [-b <human_37|human_38>] [-f <fingerprint-definition-file>]\n".
        "                [-r <results-root-directory>] [-e <samtools-executable>] [-l <assay-to-BAM-file>] \n".
        "                [-m <assay.id/AssayID-to-sample.id/SampleID-file>|\"\"] [-d <min-read-depth>]\n".
        "                [-i <max-allele-imbalance->] [-o <output-file>]\n".
        "        \n".
        "        Options:\n".
        "            -s specifies \"silent\" ".(($verbose == 1)?'':'(silent by default)')."\n".
        "            -v specifies \"verbose\" ".(($verbose == 0)?'':'(verbose by default) ')."and supersedes -s\n".
        "            -b defaults to $genomeBuild and is equivalent to \"-f $fingerprintDfn\" (\"-b human_38\" is equivalent to \"-f ".$fingerprintDir."fingerprint001-b38.txt\")\n".
        "            -f defaults to $fingerprintDfn and supersedes -b\n".
        "            -r defaults to $resultsRootDir\n".
        "            -e defaults to $samtoolsExecutable (use '' to use samtools from the current path)\n".
        "            -l defaults to $assayToBamFile \n".
        "            -m defaults to ".(($assayIdToSampleIdFile eq '')?'"" (ie, relies on get_meta)':$assayIdToSampleIdFile)." \n".
        "            -d defaults to $minReadDepth must be >=5\n".
        "            -i defaults to $maxImbalance must be [0.1, 0.25]\n".
        "            -o defaults to $outputFile\n".
        "        \n".
        "        Notes:\n".
        "            At least one option must be set. \n".
        "            Each file specified using -l, -m, and -o will be treated as relative to <results-root-directory> if it matches /^\\.\\// \n".
        "            The first assay.id-to-sample.id file found will be used; assay.exclude will be honored if present but sample.exclude WILL NOT.\n".
        "        \n");
}


#overlay opts on defaults
$verbose = (exists $opts{'v'})?1:0;
$genomeBuild = (exists $opts{'b'})?$opts{'b'}:$genomeBuild;
$fingerprintDfn = (exists $opts{'f'})?$opts{'f'}:(($genomeBuild eq 'human_37')?$fingerprintDir.'fingerprint001-b37.txt':$fingerprintDir.'fingerprint001-b38.txt');
$minReadDepth = (exists $opts{'d'})?$opts{'d'}:$minReadDepth;
$maxImbalance = (exists $opts{'i'})?$opts{'i'}:$maxImbalance;

$resultsRootDir = (exists $opts{'r'})?$opts{'r'}:'./';
$resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');

$samtoolsExecutable = (exists $opts{'e'})?$opts{'e'}:$samtoolsExecutable;
if ($samtoolsExecutable eq '')
{
    $samtoolsExecutable = `which samtools`;
    $samtoolsExecutable =~ s/\s+$//;
}

$assayToBamFile = (exists $opts{'l'})?$opts{'l'}:$assayToBamFile;
$assayToBamFile = (($assayToBamFile =~ /^\.\//)?($resultsRootDir):'').$assayToBamFile;

$assayIdToSampleIdFile = (exists $opts{'m'})?$opts{'m'}:$assayIdToSampleIdFile;
if ($assayIdToSampleIdFile =~ /^\.\// and $resultsRootDir ne './')
{
    $assayIdToSampleIdFile = $resultsRootDir.$assayIdToSampleIdFile;
}

$outputFile = (exists $opts{'o'})?$opts{'o'}:$outputFile;
$outputFile = (($outputFile =~ /^\.\//)?($resultsRootDir):'').$outputFile;


our $NULL_VARIANT = 'NULL_VARIANT';
our $b64Charset = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
our @b64arr = split(//, $b64Charset);
sub convertFrom0123Tobase64
{
    my ($fingerprint) = @_;
    my $b64calls = '';
    my @calls = split(//, $fingerprint);
    for (my $i=0; $i<@calls; $i+=3)
    {
        my $b64Idx = $calls[$i]*16+$calls[$i+1]*4+$calls[$i+2];
        $b64calls .= $b64arr[$b64Idx];
    }
    return $b64calls;
}


print "Reading fingerprint definition from $fingerprintDfn ...\n" if ($verbose);
my @chrPosList = ();
my %chrPos2variantInfo = ();
open(IFH, $fingerprintDfn) or die;
while(<IFH>)
{
    next if (/^#/);
    s/\s+$//;
    if ($_ ne $NULL_VARIANT)
    {
        my @arr = split(/\t/);
        if (@arr != 4)
        {
            die("Malformed variant definition:\n".$_."\n\n");
        }
        my $chrPos = $arr[0].':'.$arr[1];
        push @chrPosList, $chrPos;
        $chrPos2variantInfo{$chrPos} = \@arr;
    }
    else
    {
        push @chrPosList, $NULL_VARIANT;
    }
}
close(IFH);
#pad the fingerprint and warn if necessary
if ($#chrPosList % 3 != 2)
{
    warn "Fingerprint definition was an unexpected length; padding to a multiple of three. \n";
    while ($#chrPosList % 3 != 2)
    {
        push @chrPosList, $NULL_VARIANT;
    }
}


#Load the assay-to-BAM mapping for the assays of interest...
print "Loading assay-to-bam mapping from $assayToBamFile ...\n" if ($verbose);
my %assay2bam = ();
open(IFH, $assayToBamFile) or die("Could not read $assayToBamFile \n");
while(<IFH>)
{
    s/\s+$//;
    my @arr = split(/\t/);
    if (@arr == 2 and -r $arr[1])
    {
        if (exists $assay2bam{$arr[0]} and $assay2bam{$arr[0]} ne $arr[1])
        {
            warn("Found assay \"$arr[0]\" mapped to more than one quantfile: \"$arr[1]\" and \"$assay2bam{$arr[0]}\" -- using \"$arr[0]\" --> \"$arr[1]\" \n");
        }
        $assay2bam{$arr[0]} = $arr[1];
    } elsif (!-r $arr[1]) {
        warn "$arr[1] is not readable\n";
    } else {
        warn "Badly formatted line in $assayToBamFile\n";
    }
}
close(IFH);
print "Found ".(0+(keys %assay2bam))." unique assay(s) in $assayToBamFile \n" if ($verbose);


#load assay-to-sample mapping (from file or via get_meta)
print "Loading assay-to-sample mapping ".(($assayIdToSampleIdFile eq '')?'via get_meta':'from '.$assayIdToSampleIdFile)." ...\n" if ($verbose);
my %sampleId2assayIds = ();
if ($assayIdToSampleIdFile eq '')
{
	print "Honoring assay.exclude, if applicable ...\n" if ($verbose == 1);
    my (%a2s, %s2m, %a2m) = ((), (), ());
    get_meta ($resultsRootDir, \%a2s, \%s2m, \%a2m);
    make_assay2meta(\%a2s, \%s2m, \%a2m);
    foreach my $assayId (keys %a2s)
    {
        #need sample and assay and no sample.exclude='T'
        if (not exists $a2m{$assayId}) { next; }
        if (not exists $a2s{$assayId}) { next; }
        #if (not exists $s2m{$a2s{$assayId}}) { next; }
        if (exists $a2m{$assayId}{'assay.exclude'} and $a2m{$assayId}{'assay.exclude'} eq 'T') { next; }
        #if (exists $s2m{$a2s{$assayId}}{'sample.exclude'} and $s2m{$a2s{$assayId}}{'sample.exclude'} eq 'T') { next; }

        if (not exists $sampleId2assayIds{$a2s{$assayId}}) { $sampleId2assayIds{$a2s{$assayId}} = {}; }
        $sampleId2assayIds{$a2s{$assayId}}->{$assayId} = 1;
    }
    foreach my $sampleId (keys %sampleId2assayIds)
    {
        my @assayIds = keys %{$sampleId2assayIds{$sampleId}};
        $sampleId2assayIds{$sampleId} = \@assayIds;
    }
}
else
{
    my %assayToSample = ();
    open(IFH, $assayIdToSampleIdFile) or die("Could not read $assayIdToSampleIdFile \n");
    my $lineNbr = 0;
    while(<IFH>)
    {
        $lineNbr++;
        s/\s+$//;
        my @arr = split(/\t/);
        if (@arr >= 2 and $arr[0] ne '' and $arr[1] ne '')
        {
            if ($lineNbr == 1 and $arr[0] eq 'AssayID') { next; }
            if (exists $assayToSample{$arr[0]} and $assayToSample{$arr[0]} ne $arr[1])
            {
                die("Found assay \"$arr[0]\" mapped to more than one sample: \"$arr[1]\" and \"$assayToSample{$arr[0]}\" \n");
            }
            $assayToSample{$arr[0]} = $arr[1];

            if (not exists $sampleId2assayIds{$arr[1]}) { $sampleId2assayIds{$arr[1]} = {}; }
            $sampleId2assayIds{$arr[1]}->{$arr[0]} = 1;
        }
    }
    close(IFH);
    foreach my $sampleId (keys %sampleId2assayIds)
    {
        my @assayIds = keys %{$sampleId2assayIds{$sampleId}};
        $sampleId2assayIds{$sampleId} = \@assayIds;
    }
}
print "Found ".(0+(keys %sampleId2assayIds))." unique sample(s) \n" if ($verbose);


#create the output directory?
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
        # system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $dirToCreate";
        system "chmod ".(($verbose == 1)?'-v':'')." g+rxw $dirToCreate";
    }
}

#open the output file...
print "Opening $outputFile for writing ... \n" if ($verbose == 1);
open(OFH, '>'.$outputFile) or die("Could not open $outputFile for writing\n");


#mpileup for the region(s) of interest for each sample of interest...
my @bases = ('A','T','G','C');
my %base2idx = ('A',0, 'a',0, 'T',1, 't',1, 'G',2, 'g',2, 'C',3, 'c',3);
foreach my $sampleId (sort keys %sampleId2assayIds)
{
    print "Retrieving and merging assay-level data for sample $sampleId -- expecting ".(0+@{$sampleId2assayIds{$sampleId}})." assay(s)...\n" if ($verbose == 1);
    my @sample0123Fingerprint = ();

    foreach my $chrPos (@chrPosList)
    {
        if ($chrPos eq $NULL_VARIANT)
        {
            #call-to-0123-code = ('./.',0, 'a1/a1',1, 'a1/a2',2, 'a2/a2',3)
            push @sample0123Fingerprint, 0;
            next;
        }
        
        my ($chr, $posA) = split(/\:/, $chrPos);
        my $posB = $posA;
        print "Starting region $chr:$posA-$posB for $sampleId ...\n" if ($verbose == 1);
        my @baseTally = (0,0,0,0);
        foreach my $assayId (@{$sampleId2assayIds{$sampleId}})
        {
            if (not exists $assay2bam{$assayId}) { die("No BAM file associated with assay $assayId for sample $sampleId! \n"); }

            #mpileup
            my $mpileupOptions = '-A -q 20 -Q 20';
            my $bamFile = $assay2bam{$assayId};
            my $samCmd = "$samtoolsExecutable mpileup $mpileupOptions -r $chr:$posA-$posB $bamFile 2> /dev/null ";
            open(IFH, $samCmd.' |') or die("Call to samtools ($samCmd) failed");
            print "Invoked samtools ($samCmd)\n" if ($verbose == 1);
            #output looks like:
            # chr1	12082920	N	27	GG$G$GGGGGGGGGGGGgGGGGGGGgggg	JJJJJJJJJFJJ7<FJ<JJJJJJJJJJ
            # chr1	12082921	N	23	TTTTTTTTTTTtTTTTTTTtttt	JJJJ7JFAJA<J<JJJFJJJJJJ
            # chr1	12082922	N	25	TTTTTTTTTTTTTtTTTTTTTtttt	JJJJAJFAAFJAAJJJJJFJJJJJJ
            # chr1	12082923	N	24	CCCCCCCCCCCCcCCCCCCCcccc	JJJJFJJFFJJFJJJJJJJJJJJJ
            # chr1	12082924	N	25	CCCCCCCCCCCCCcCCCCCCCcccc	JJJJFJFJJFJJFJJJJJJJJJJJJ
            # chr1	12082925	N	24	TTTTTTTTTTTTtTTTTTTTtttt	JJJJFFFJJJAJJJJJJJJJJJJJ
            # chr1	12082926	N	24	GAAAGGGGGGGAaGAAAAAAggag	JJJJJFJFFJ7JJJJJJJJJJJJJ
            # chr1	12082927	N	25	AAAAAAAAAAAAAaAAAAAAAaaaa	JJJJFJJFJ77FJJFJJJJJJJJJJ
            # chr1	12082928	N	23	GGGGGGGGGGGgGGGGGGGgggg	JJJJ<JJFFFFJ<JJJAJJJJJJ
            # chr1	12082929	N	25	AAAAAAAAAAAAAaAAAAAAAaaaa	JFFJAJJJJFF7JJ<JJJ7JJJJJJ
            # chr1	12082930	N	25	GGGGGGGGGGGGGgGGGGGGGgggg	JJJJJJJJJFFF7J<JJJFJJJJJJ
            while(<IFH>)
            {
                s/\s+$//;
                my @arr = split(/\t/);
                if (@arr >= 5)
                {
                    my $position = $arr[1]; #only one chromosome at a time, so no need to tramp the chr along in the position
                    if ($position < $posA or $position > $posB) { next; }
                    my @bases = split(//,uc($arr[4]));
                    foreach my $base (@bases)
                    {
                        if (exists $base2idx{$base})
                        {
                            $baseTally[$base2idx{$base}]++;
                        }
                    }
                }
            }
            close(IFH);
        } #end of assay loop

        #call the genotype if we can
        my $genotypeCall = './.';
        print "Attempting to call genotype for sample $sampleId at $chr:$posA ...\n" if ($verbose ==1);

        #require a minimum read depth and allow for noise and non-trivial levels of allelic imbalance...
        my @alleleCalls = (); #till proven otherwise
        my $totalDepth = $baseTally[0]+$baseTally[1]+$baseTally[2]+$baseTally[3];
        if ($totalDepth < $minReadDepth)
        {
            #insufficient coverage...
            push @sample0123Fingerprint, 0;
        }
        else
        {
            my @descendingCounts = sort { $b <=> $a } @baseTally;
            #check for apparent (noisy?) homozygousity
            if ($descendingCounts[0] >= (1.0-$maxImbalance)*$totalDepth)
            {
                for (my $i=0; $i<@bases; $i++)
                {
                    if ($baseTally[$i] == $descendingCounts[0])
                    {
                        @alleleCalls = ($bases[$i], $bases[$i]);
                        last;
                    }
                }
            }
            elsif #check for a callable het
                ($descendingCounts[0] >= (0.5-$maxImbalance)*$totalDepth and $descendingCounts[0] <= (0.5+$maxImbalance)*$totalDepth and 
                 $descendingCounts[1] >= (0.5-$maxImbalance)*$totalDepth and $descendingCounts[1] <= (0.5+$maxImbalance)*$totalDepth )
            {
                for (my $i=0; $i<@bases; $i++)
                {
                    if ($baseTally[$i] == $descendingCounts[0] or
                        $baseTally[$i] == $descendingCounts[1])
                    {
                        push @alleleCalls, $bases[$i];
                    }
                }
            }
            if (@alleleCalls == 0)
            {
                #no call...
                push @sample0123Fingerprint, 0;
            }
            else
            {
                $genotypeCall = join('/',@alleleCalls);
                print "Called genotype $genotypeCall \n" if ($verbose == 1);

                my ($chr, $pos, $a1, $a2) = @{$chrPos2variantInfo{$chrPos}};
                my $a1Count = 0;
                my $a2Count = 0;
                foreach my $allele (@alleleCalls)
                {
                    if ($allele eq $a1) { $a1Count++; }
                    if ($allele eq $a2) { $a2Count++; }
                }
                if ($a1Count+$a2Count != 2)
                {
                    print "Unexpected allele at $chrPos in sample $sampleId -- Expected $a1 or $a2 but found genotype $genotypeCall .  Discarding genotype call. \n" if ($verbose ==1);
                    push @sample0123Fingerprint, 0;
                }
                else
                {
                    #call-to-0123-code = ('./.',0, 'a1/a1',1, 'a1/a2',2, 'a2/a2',3)
                    if ($a1Count == 2)
                    {
                        push @sample0123Fingerprint, 1;
                    }
                    elsif ($a1Count == 1) #and $a2Count == 1
                    {
                        push @sample0123Fingerprint, 2;
                    }
                    else
                    {
                        push @sample0123Fingerprint, 3;
                    }
                }
            }
        }
    } #end of position loop

    #fingerprint generation and output
    my $fingerprint0123 = join('',@sample0123Fingerprint);
    #print $sampleId, "\t", $fingerprint0123, "\n" if ($verbose == 1);
    my $fingerprint = convertFrom0123Tobase64($fingerprint0123);
    print OFH $sampleId, "\t", $fingerprint, "\n";
    print $sampleId, "\t", $fingerprint, "\n" if ($verbose == 1);

} #end of sample loop


close(OFH);
print "Done  -- wrote $outputFile \n" if ($verbose == 1);
# system "chown ".(($verbose)?'-v':'')." :bioinfo-unxgds $outputFile";
system "chmod ".(($verbose)?'-v':'')." g+w $outputFile";


