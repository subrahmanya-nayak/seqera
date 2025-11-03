#!/bin/env perl
use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use File::Basename;

#Goal:  Generate fingerprints from hapmap quant files for the specified source

our %opts; #v:verbose; b:build_37/38; f:fingerprint-definition-file; r:results-root-dir; l:list-of-assay-to-qfn; d:min-read-depth-for-call; i:read-imbalance-limit; o:output-file
getopts('vsb:f:r:l:d:i:o:', \%opts);


my $verbose = 0;
my $genomeBuild = 'human_37';
my $fingerprintDir = '/lrlhps/apps/rnaseq/util/fingerprint/';
my $fingerprintDfn = $fingerprintDir.'fingerprint001-b37.txt';
my $resultsRootDir = './';
my $assayToQfnFile = './hapmap_quant/sample2qfn.txt';
my $outputFile = './expression_qc/fingerprint/assay2fingerprint.txt';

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

    # -l
    if (exists $opts{'l'})
    {
        if ($opts{'l'} =~ /^\.\//)
        {
            if (not -r $resultsRootDir.$opts{'l'})
            {
                warn "Cannot read specified assay-to-quantfile mapping file: $resultsRootDir$opts{'l'}\n";
                $validArgs = 0;
            }
        }
        else
        {
            if (not -r $opts{'l'})
            {
                warn "Cannot read specified assay-to-quantfile mapping file: $opts{'l'}\n";
                $validArgs = 0;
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
        "SYNTAX: perl $0 [-v] [-b <human_37|human_38>] [-f <fingerprint-definition-file>] [-r <results-root-directory>] [-l <assay-to-quant-files-list-file>] [-d <min-read-depth>] [-i <max-allele-imbalance->] [-o <output-file>]\n".
        "        \n".
        "        Options:\n".
        "            -s specifies \"silent\" (silent by default)\n".
        "            -v specifies \"verbose\" and supersedes -s\n".
        "            -b defaults to $genomeBuild and is equivalent to \"-f $fingerprintDfn\" (\"-b human_38\" is equivalent to \"-f ".$fingerprintDir."fingerprint001-b38.txt\")\n".
        "            -f defaults to $fingerprintDfn and supersedes -b\n".
        "            -r defaults to $resultsRootDir\n".
        "            -l defaults to $assayToQfnFile \n".
        "            -d defaults to $minReadDepth must be >=5\n".
        "            -i defaults to $maxImbalance must be [0.1, 0.25]\n".
        "            -o defaults to $outputFile\n".
        "        \n".
        "        Notes:\n".
        "            At least one option must be set. \n".
        "            -l and -o will be treated as relative to <results-root-directory> if they match /^\\.\\// \n".
        "        \n");
}

$verbose = (exists $opts{'v'})?1:0;
$genomeBuild = (exists $opts{'b'})?$opts{'b'}:$genomeBuild;
$fingerprintDfn = (exists $opts{'f'})?$opts{'f'}:(($genomeBuild eq 'human_37')?$fingerprintDir.'fingerprint001-b37.txt':$fingerprintDir.'fingerprint001-b38.txt');
$minReadDepth = (exists $opts{'d'})?$opts{'d'}:$minReadDepth;
$maxImbalance = (exists $opts{'i'})?$opts{'i'}:$maxImbalance;

$resultsRootDir = (exists $opts{'r'})?$opts{'r'}:'./';
$resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');

$assayToQfnFile = (exists $opts{'l'})?$opts{'l'}:$assayToQfnFile;
$assayToQfnFile = (($assayToQfnFile =~ /^\.\//)?($resultsRootDir):'').$assayToQfnFile;

$outputFile = (exists $opts{'o'})?$opts{'o'}:$outputFile;
$outputFile = (($outputFile =~ /^\.\//)?($resultsRootDir):'').$outputFile;


our $NULL_VARIANT = 'NULL_VARIANT';
our %call2recode = ('./.',0, '0/0',1, '0/1',2, '1/1',3, '.|.',0, '0|0',1, '0|1',2, '1|0',2, '1|1',3 );
our $b64Charset = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/';
our @b64arr = split(//, $b64Charset);
sub convertFrom0123Tobase64
{
    my ($fingerprint) = @_;
    my $b64calls = '';
    my @calls = split(//, $fingerprint);
    for (my $i=0; $i<@calls; $i+=3)
    {
        $b64calls .= $b64arr[$calls[$i]*16+$calls[$i+1]*4+$calls[$i+2]];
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

my %allele2idx = ('A',6, 'G',7, 'T',8, 'C',9);


print "Loading assay-to-quantfile mapping from $assayToQfnFile ...\n" if ($verbose);
my %assay2qfn = ();
open(IFH, $assayToQfnFile) or die("Could not read $assayToQfnFile \n");
while(<IFH>)
{
    s/\s+$//;
    my @arr = split(/\t/);
    if (@arr >= 2)
    {
        if ($arr[0] =~ /_quant\.txt/)
        {
            warn "Assay id $arr[0] matches /_quant\\.txt/ -- Is this an error?\n";
        }
        if (not -r $arr[1])
        {
            warn("Quantfile not readable.  Bad mapping from assay \"$arr[0]\" to quantfile \"$arr[1]\"?\n");
        }
        else
        {
            if (exists $assay2qfn{$arr[0]} and $assay2qfn{$arr[0]} ne $arr[1])
            {
                warn("Found assay \"$arr[0]\" mapped to more than one quantfile: \"$arr[1]\" and \"$assay2qfn{$arr[0]}\" -- using \"$arr[0]\" --> \"$arr[1]\" \n");
            }
            $assay2qfn{$arr[0]} = $arr[1];
        }
    }
}
close(IFH);
my @assays = sort keys %assay2qfn;
if (0+@assays == 0)
{
    die "No valid assay-to-quantfile mappings found\n";
}


print "Opening $outputFile to receive assay-level fingerprints ...\n" if ($verbose);
my $outputDir = dirname($outputFile);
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
        system "mkdir ".(($verbose == 1)?'-v':'')." $dirToCreate";
        system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $dirToCreate";
        system "chmod ".(($verbose == 1)?'-v':'')." g+rxw $dirToCreate";
    }
}
open(OFH, '>'.$outputFile) or die("Could not write $outputFile \n");


foreach my $assay (@assays)
{
    my $quantFile = $assay2qfn{$assay};
    my %chrPos2call = ();
##Chrom  Pos     Warnings        Depth   Alleles RefBase AReads  GReads  TReads  CReads  Comments
#chr1    566875          526     1       .       0       0       0       61      SPLICE(465)
#chr1    567753          734     2       .       195     0       1       0       SPLICE(538)
#chr1    792480          13      1       .       0       0       11      0       SPLICE(2)
#chr1    880238          99      1       .       0       6       0       0       SPLICE(93)

    open(IFH, $quantFile) or die("Failed to open \"$quantFile\" for reading \n");
    print "Reading base calls for $assay from $quantFile ...\n" if ($verbose);
    my $line = readline(IFH); #skip the header...
    my $goodHeader = ($line =~ /^#Chrom/);
    my ($lineCount, $fpCallCount) = (1,0);
    while(<IFH>)
    {
        $lineCount++;
        s/\s+$//;
        my @arr = split(/\t/);
        if (@arr > 2 and exists $chrPos2variantInfo{$arr[0].':'.$arr[1]})
        {
            my $chrPos = $arr[0].':'.$arr[1];
            my $depth = $arr[6]+$arr[7]+$arr[8]+$arr[9];
            if ($depth >= $minReadDepth)
            {
                my $call = '???';
                my $a1 = $chrPos2variantInfo{$chrPos}->[2];
                my $a2 = $chrPos2variantInfo{$chrPos}->[3];
                if ($arr[$allele2idx{$a1}] >= (1.0-$maxImbalance)*$depth)
                {
                    $call = '0/0';
                }
                elsif ($arr[$allele2idx{$a2}] >= (1.0-$maxImbalance)*$depth)
                {
                    $call = '1/1';
                }
                elsif ($arr[$allele2idx{$a1}] >= (0.5-$maxImbalance)*$depth and $arr[$allele2idx{$a1}] <= (0.5+$maxImbalance)*$depth and
                       $arr[$allele2idx{$a2}] >= (0.5-$maxImbalance)*$depth and $arr[$allele2idx{$a2}] <= (0.5+$maxImbalance)*$depth     )
                {
                    $call = '0/1';
                }
                else
                {
                    $call = './.';
                }
                $chrPos2call{$chrPos} = $call;
                $fpCallCount++;
            }
        }
    }
    close(IFH);

    #code the calls into a string of 0-3
    print "Generating fingerprint for $assay ...\n" if ($verbose);
    my $fingerprint = '';
    foreach my $chrPos (@chrPosList)
    {
        if (not exists $chrPos2call{$chrPos}) #always true for NULL_VARIANT, so always "no call"
        {
            $fingerprint .= $call2recode{'./.'};
        }
        else
        {
            $fingerprint .= $call2recode{$chrPos2call{$chrPos}};
        }
    }
    $fingerprint = convertFrom0123Tobase64($fingerprint);
    
    print OFH $assay,"\t",$fingerprint,"\n";
}
close(OFH);
print "Wrote $outputFile\n" if ($verbose);

system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $outputFile";
system "chmod ".(($verbose == 1)?'-v':'')." g+w $outputFile";

