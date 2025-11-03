#!/usr/bin/env perl
#Revision History:
# John Calley 10/14/22
#    --Switched the default location of 1K genomes data from /lrlhps/data to
#    /lrlhps/genomics/prod/genome_projects/resources/sources to facilitate AWS
#    migration

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use FindBin;
use File::Basename;


my %opts; #s: silent; v: verbose; t: temp directory; b: build_37/build_38; p: population allele freqs directory; r: results root dir; a: assay2info file; q: sample2qfn file; o: output dir
getopts('svt:b:p:r:a:q:o:', \%opts);


#immutable defaults (at least from this script)
my $mads = 4.5;
my $minAlleleFreq = 0.01;
my $snpCount = 5000;
my %genomeBuildToPopAllelFreqsDir = ('human_37', 'Scherschel_1KGenomes/',
                                     'human_38', 'b38p2/');

#mutable defaults
my $verbose = 0;
my $tempDir = './';
my $genomeBuild = 'human_37';
my $popAlleleFreqsDir = $genomeBuildToPopAllelFreqsDir{$genomeBuild};
my $resultsRootDir = './';
my $assayToInfoFile = './meta_data/assay2info.txt';
my $assayToQuantFileFile = './hapmap_quant/sample2qfn.txt';
my $outputDir = './expression_qc/ancestry/';


sub areArgsValid
{
    my $validArgs = (@ARGV == 0 and (0+(keys %opts)) > 0)?1:0;

    # -v (-s)
    my $verbose = (exists $opts{'v'})?1:0;

    # -r
    my $resultsRootDir = $resultsRootDir;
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

    # -t
    my $tempDir = $tempDir;
    if (exists $opts{'t'})
    {
        $tempDir = $opts{'t'};
    }
    if ($tempDir =~ /^\.\//)
    {
        $tempDir = $ENV{PWD}.'/'.$tempDir;
    }
    if (-d $tempDir and not -w $tempDir)
    {
        warn "Cannot write to temp directory: $tempDir\n";
        $validArgs = 0;
    }
    if (not -d $tempDir)
    {
        my @nonexistentDirs = ($tempDir);
        while (not -d $nonexistentDirs[0])
        {
            unshift @nonexistentDirs, dirname($nonexistentDirs[0]);
        }
        if ($nonexistentDirs[0] eq '/')
        {
            warn "Path to temp directory does not exist: $tempDir\n";
            $validArgs = 0;
        }
        elsif (not -w $nonexistentDirs[0])
        {
            warn "Cannot create temp directory ( $tempDir ); Cannot write to $nonexistentDirs[0]\n";
            $validArgs = 0;
        }
    }

    # -b
    if (exists $opts{'b'})
    {
        if ($opts{'b'} !~ /^human_3[78]$/)
        {
            warn "Invalid genome build specified: $opts{'b'}";
            $validArgs = 0;
        }
        if (not -r $genomeBuildToPopAllelFreqsDir{$opts{'b'}})
        {
            warn "Could not read allele frequencies directory for $opts{'b'}: $genomeBuildToPopAllelFreqsDir{$opts{'b'}}\n";
            $validArgs = 0;
        }
    }

    # -p
    my $popAlleleFreqsDir = $popAlleleFreqsDir;
    if (exists $opts{'p'})
    {
        $popAlleleFreqsDir = $opts{'p'};
    }
    if ($popAlleleFreqsDir =~ /^\.\//)
    {
        $popAlleleFreqsDir = $resultsRootDir.$popAlleleFreqsDir;
    }
    if (not -d $popAlleleFreqsDir)
    {
        warn "Invalid population allele frequency files directory: $popAlleleFreqsDir\n";
        $validArgs = 0;
    }

    # -a
    my $assayToInfoFile = $assayToInfoFile;
    if (exists $opts{'a'})
    {
        $assayToInfoFile = $opts{'a'};
    }
    if ($assayToInfoFile =~ /^\.\//)
    {
        $assayToInfoFile = $resultsRootDir.$assayToInfoFile;
    }
    if (not -r $assayToInfoFile)
    {
        warn "Invalid assay to info file: $assayToInfoFile\n";
        $validArgs = 0;
    }

    # -q
    my $assayToQuantFileFile = $assayToQuantFileFile;
    if (exists $opts{'q'})
    {
        $assayToQuantFileFile = $opts{'q'};
    }
    if ($assayToQuantFileFile =~ /^\.\//)
    {
        $assayToQuantFileFile = $resultsRootDir.$assayToQuantFileFile;
    }
    if (not -r $assayToQuantFileFile)
    {
        warn "Invalid assay to quant file: $assayToQuantFileFile\n";
        $validArgs = 0;
    }

    # -o
    my $outputDir = $outputDir;
    if (exists $opts{'o'})
    {
        $outputDir = $opts{'o'};
    }
    if ($outputDir =~ /^\.\//)
    {
        $outputDir = $resultsRootDir.$outputDir;
    }
    if (-d $outputDir and not -w $outputDir)
    {
        warn "Cannot write to output directory: $outputDir\n";
        $validArgs = 0;
    }
    if (not -d $outputDir)
    {
        my @nonexistentDirs = ($outputDir);
        while (not -d $nonexistentDirs[0])
        {
            unshift @nonexistentDirs, dirname($nonexistentDirs[0]);
        }
        if ($nonexistentDirs[0] eq '/')
        {
            warn "Path to output directory does not exist: $outputDir\n";
            $validArgs = 0;
        }
        elsif (not -w $nonexistentDirs[0])
        {
            warn "Cannot create output directory ( $outputDir ); Cannot write to $nonexistentDirs[0]\n";
            $validArgs = 0;
        }
    }

    return $validArgs;
}


if (@ARGV != 0 or areArgsValid() == 0)
{
    die "SYNTAX: perl $0 [-s] [-v] [-t <temp dir>] [-b <human_37|human_38>] [-p <pop allele freqs dir>] [-r <results root dir>] [-a <assay to info file>] [-q <assay to quant file>] [-o <output dir>]\n".
        "        \n".
        "        Options:\n".
        "            -s specifies \"silent\" (silent by default)\n".
        "            -v specifies \"verbose\" and supersedes -s\n".
        "            -t defaults to $tempDir\n".
        "            -b defaults to $genomeBuild\n".
        "            -p defaults to $popAlleleFreqsDir\n".
        "            -r defaults to $resultsRootDir\n".
        "            -a defaults to $assayToInfoFile\n".
        "            -q defaults to $assayToQuantFileFile\n".
        "            -o defaults to $outputDir\n".
        "\n".
        "        Notes:\n".
        "            At least one option must be set. \n".
        "            Each file/directory specified using -p, -a, -q, and -o will be treated as relative to <results-root-directory> if it matches /^\\.\\// \n".
        "            If -t matches /^\\.\\// then it will be interpreted as relative to \$PWD (currently: $ENV{PWD})\n".
        "            -b human_38 sets -p $genomeBuildToPopAllelFreqsDir{human_38}\n".
        "            -p takes precedence over -b\n".
        "            Attempts to generate and write to the output directory two files: ancestry_results_status.txt and structure.outfile.txt \n".
        "            On successful completion, attempts to clean up after itself by deleting temp directories/files that it created. \n".
        "\n";
}


#overlay args on defaults
# -v (-s)
$verbose = (exists $opts{'v'})?1:0;

# -r
if (exists $opts{'r'})
{
    $resultsRootDir = $opts{'r'};
    $resultsRootDir = $resultsRootDir.(($resultsRootDir =~ /\/$/)?'':'/');
}

# -t
if (exists $opts{'t'})
{
    $tempDir = $opts{'t'};
}
if ($tempDir =~ /^\.\//)
{
    $tempDir = $resultsRootDir.$tempDir;
}
if ($tempDir !~ /\/$/) { $tempDir .= '/'; }

# -b
if (exists $opts{'b'})
{
    $genomeBuild = $opts{'b'};
    $popAlleleFreqsDir = $genomeBuildToPopAllelFreqsDir{$genomeBuild};
}

# -p
if (exists $opts{'p'})
{
    $popAlleleFreqsDir = $opts{'p'};
}
if ($popAlleleFreqsDir =~ /^\.\//)
{
    $popAlleleFreqsDir = $resultsRootDir.$popAlleleFreqsDir;
}
if ($popAlleleFreqsDir !~ /\/$/) { $popAlleleFreqsDir .= '/'; }

# -a
if (exists $opts{'a'})
{
    $assayToInfoFile = $opts{'a'};
}
if ($assayToInfoFile =~ /^\.\//)
{
    $assayToInfoFile = $resultsRootDir.$assayToInfoFile;
}

# -q
if (exists $opts{'q'})
{
    $assayToQuantFileFile = $opts{'q'};
}
if ($assayToQuantFileFile =~ /^\.\//)
{
    $assayToQuantFileFile = $resultsRootDir.$assayToQuantFileFile;
}

# -o
if (exists $opts{'o'})
{
    $outputDir = $opts{'o'};
}
if ($outputDir =~ /^\.\//)
{
    $outputDir = $resultsRootDir.$outputDir;
}
if ($outputDir !~ /\/$/) { $outputDir .= '/'; }


#create any necessary directories...
my @tempsToDelete = ();
if (not -d $tempDir)
{
    my @nonexistentDirs = ($tempDir);
    while (not -d $nonexistentDirs[0])
    {
        unshift @nonexistentDirs, dirname($nonexistentDirs[0]);
    }
    shift @nonexistentDirs;
    if (@nonexistentDirs > 0)
    {
        push @tempsToDelete, $nonexistentDirs[0];
    }
    foreach my $dirToCreate (@nonexistentDirs)
    {
        system "mkdir ".(($verbose == 1)?'-v':'')." $dirToCreate";
        system "chown ".(($verbose == 1)?'-v':'')." :bioinfo-unxgds $dirToCreate";
        system "chmod ".(($verbose == 1)?'-v':'')." g+rxw $dirToCreate";
    }
}
die if (not -d $tempDir or not -w $tempDir);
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
die if (not -d $outputDir or not -w $outputDir);


#call analyze_ancestry.pl (which in turn calls STRUCTURE)
#my $analyzeAncestryScript = "$FindBin::Bin/analyze_ancestry.pl";
my $analyzeAncestryScript = "ancestry_predictions/analyze_ancestry.pl";
my $cmd = "perl $analyzeAncestryScript -m $mads -f $minAlleleFreq -c $snpCount -v $verbose -a $assayToInfoFile -q $assayToQuantFileFile -p $popAlleleFreqsDir -t $tempDir $resultsRootDir";
print "Invoking STRUCTURE via:\n$cmd\n\n" if ($verbose == 1);
system($cmd);


#find the STRUCTURE output files
opendir(DH, $tempDir) or die;
my @files = readdir(DH);
@files = sort @files;
closedir(DH);

my $resultsFileName = 'resultsFileName';
my $resultsUniqPart = 'YYY';
my $sampleIdFileName = 'sampleIdFileName';
my $sampleIdUniqPart = 'XXX';
foreach my $fileName (@files)
{
    if ($fileName =~ /^structure.outfile-([^_]+)_f$/)
    {
        $resultsFileName = $fileName;
        $resultsUniqPart = $1;
    }
    if ($fileName =~ /^structure.sampleIdMapping-(.+)$/)
    {
        $sampleIdFileName = $fileName;
        $sampleIdUniqPart = $1;
    }
}

if ( $resultsUniqPart ne $sampleIdUniqPart )
{
    die "Failed to find ancestry prediction files from STRUCTURE in $tempDir\n";
}
else
{
    #augment the filenames with fullpath names
    $resultsFileName = $tempDir.$resultsFileName;
    $sampleIdFileName = $tempDir.$sampleIdFileName;

    print "Invoking structureOutput2report.pl :\n" if ($verbose == 1);
    #my $cmd = 'perl '.$FindBin::Bin.'/structureOut2Report.pl '.$resultsFileName.' '.$sampleIdFileName;
    my $cmd = 'perl ancestry_predictions/structureOut2Report.pl '.$resultsFileName.' '.$sampleIdFileName;
    open(IFH, $cmd.' |') or die("Failed to reformat STRUCTURE output via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_  if ($verbose == 1);
    }
    close(IFH);

    print "\nAttempting to copy report files to target directory :\n" if ($verbose == 1);
    $cmd = 'cp -v '.$tempDir.'structure.outfile-'.$resultsUniqPart.'_f-ancestry_results_status.txt '.$outputDir.'ancestry_results_status.txt';
    open(IFH, $cmd.' |') or die("Failed to copy the ancestry run status file via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);
    $cmd = 'cp -v '.$tempDir.'structure.outfile-'.$resultsUniqPart.'_f.txt '.$outputDir.'structure.outfile.txt';
    open(IFH, $cmd.' |') or die("Failed to copy the ancestry run results file via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);
    
    print "\nAttempting set group ownership on target directory and files to bioinfo-unxgds :\n" if ($verbose == 1);
    $cmd = 'chown -vR :bioinfo-unxgds '.$outputDir.'ancestry_results_status.txt';
    open(IFH, $cmd.' |') or die("Failed to set ownership on ancestry_results_status.txt via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);
    $cmd = 'chown -vR :bioinfo-unxgds '.$outputDir.'structure.outfile.txt';
    open(IFH, $cmd.' |') or die("Failed to set ownership on structure.outfile.txt via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);

    print "\nAttempting set group permissions on target directory and files to g+rw :\n" if ($verbose == 1);
    $cmd = 'chmod -vR 664 '.$outputDir.'ancestry_results_status.txt';
    open(IFH, $cmd.' |') or die("Failed to set permissions on ancestry_results_status.txt via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);
    $cmd = 'chmod -vR 664 '.$outputDir.'structure.outfile.txt';
    open(IFH, $cmd.' |') or die("Failed to set permissions on structure.outfile.txt via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);

    print "\nResults status:\n" if ($verbose == 1);
    $cmd = 'cat '.$outputDir.'ancestry_results_status.txt';
    open(IFH, $cmd.' |') or die("Failed to echo results status via:\n$cmd\n\n");
    while(<IFH>)
    {
        print "\t",$_ if ($verbose == 1);
    }
    close(IFH);
}

if (@tempsToDelete > 0)
{
    print "Deleting temp directory...\n" if ($verbose == 1);
    system("rm -R $tempsToDelete[0]");
}

