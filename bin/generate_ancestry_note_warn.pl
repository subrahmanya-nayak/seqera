#!/bin/env perl
#
#===============================================================================
#
#         FILE:  generateAncestryNoteWarn.pl
#
#  DESCRIPTION:  
#               Goal:  Generate a QC file of warnings/notes based on genetic ancestry results
#                      Four methods are applied
#                      Three are focused on outlier detection and are informative only
#                      One is rules based and determines the few that will merit warnings
#        FILES:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  James E Scherschel (jes), <js@lilly.com>
#      COMPANY:  Eli Lilly & Co.
#      VERSION:  1.0
#      CREATED:  ---
#     REVISION:  ---
# Revision History:
#   0.06 John Calley 10/12/20
#     --Changed group bioinfo to bioinfo-unxgds
#     --Added TSO_500 to the not_projects list
#   0.05 John Calley 2/13/19
#     --Changed some 'chomp's to more forgiving s/\R$//.
#   0.04 John Calley 2/13/19
#     --One of the print statements was missing a final CR.
#   0.03 John Calley 11/29/18
#     --Updated to the new QC_Note_Warn standard
#     --Lack of ethnicity info is not a failure, it's a benign do nothing with
#     a warning.
#   0.02 James Scherschel 5/2/17
#     --Added chmod/chown

use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use FindBin;
use Cwd qw(abs_path);

use lib $FindBin::Bin;
use qc_warn_util qw(initial_processing $default_usage newer_inputs);

#Goal:  Generate a QC file of warnings/notes based on genetic ancestry results
#       Four methods are applied
#           Three are focused on outlier detection and are informative only
#           One is rules based and determines the few that will merit warnings
#
#We actually can only do this for Human projects at the moment, but we can't
#report this kind of limitation via -p
my @not_project_types = qw(RepSeq RiboProfiling miRSeq TSO_500);

our ($opt_v, $opt_t, $opt_f, $opt_p);
my $debug = 0;

if (!getopts('vtfp')) {
    die $default_usage, "\n";
}
if ($opt_p) {
    print join(' ', @not_project_types), "\n";
    exit;
}
elsif ($#ARGV != 0) {
    die "$default_usage\n";
}

my $rdn = abs_path(shift);

my $odn         = "$rdn/meta_data";
my $metadata_fn = "$odn/meta_data.txt";
my $ofn         = "$odn/QC_ancestry_results.txt";
my $binDir = $FindBin::Bin;
my $modelParamsFile = 'modelTransformsAndParams.txt';
my $ethnicityToModelMappingFile = 'sample.ethnicity_to_qcModelPopulationCode.txt';
my $zToPFile = 'z_to_tailArea.txt';
my $ancestryPredictionsFile = "$rdn/expression_qc/ancestry/structure.outfile.txt";

my @input_fns   = ($metadata_fn, $ancestryPredictionsFile);

my %a2s;
my %s2m;
my ($status, $benign) =
  initial_processing($rdn, \@not_project_types, \@input_fns, $ofn,
    $opt_v, \%a2s, \%s2m, undef, ['Human', 'PDX']);


if ($opt_t) {
    print "$status\n";
    exit;
}
if (!$opt_f and $status =~m/^UpToDate/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
}
elsif (!$benign) {
    die "$status";
}
elsif (!$opt_f and $status !~ m/^Runnable/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
}

#We're good to go.
if ($opt_v) {
    warn "Status\t$status\tExecuting\n";
}

our %modelName2modelPop2params; #a hash to a hash of arrays of arrays
our %z_to_twoTailArea;


sub ruleBasedDetermination
{
    my ($modelPopCode, $admixArr_ref) = @_;
    my @admixArr = @{$admixArr_ref};
    my $retval = 'ok';
    #popcode order in admix:  0-uAFR, 1-EUR, 2-AMR, 3-SAS, 4-EAS
    if ($modelPopCode eq 'AMR')
    {
        if ($admixArr[2] > 0.3) { $retval = 'good'; }
        elsif ($admixArr[2]+$admixArr[1] > 0.5) { $retval = 'good'; }
        elsif ($admixArr[0]+$admixArr[2] > 0.5) { $retval = 'good'; }
        elsif ($admixArr[3]+$admixArr[4] > 0.6) { $retval = 'bad'; }
    }
    elsif ($modelPopCode eq 'ASN')
    {
        if ($admixArr[3]+$admixArr[4] > 0.6) { $retval = 'good'; }
        elsif ($admixArr[1] > 0.9) { $retval = 'bad'; }
        elsif ($admixArr[0]+$admixArr[2] > 0.25) { $retval = 'bad'; }
    }
    elsif ($modelPopCode eq 'ASW')
    {
        if ($admixArr[0] > 0.1) { $retval = 'good'; }
        elsif ($admixArr[0]+$admixArr[2] > 0.1) { $retval = 'good'; }
        elsif ($admixArr[1] > 0.95) { $retval = 'bad'; }
        elsif ($admixArr[3]+$admixArr[4] > 0.5) { $retval = 'bad'; }
    }
    elsif ($modelPopCode eq 'EUR')
    {
        if ($admixArr[1]+$admixArr[2]-($admixArr[3]+$admixArr[4])/2.0 < 0.0) { $retval = 'bad'; }
        elsif ($admixArr[1] > 0.6) { $retval = 'good'; }
        elsif ($admixArr[1]+$admixArr[3] > 0.6) { $retval = 'good'; }
        elsif ($admixArr[1]+$admixArr[3]+$admixArr[4] > 0.6) { $retval = 'good'; }
        elsif ($admixArr[1]+$admixArr[2] > 0.6 and $admixArr[3]<0.1) { $retval = 'good'; }
        elsif ($admixArr[1]+$admixArr[2]-2.0+$admixArr[0] > $admixArr[3]+$admixArr[4]) { $retval = 'good'; }
        elsif ($admixArr[0]+$admixArr[2] > 0.6) { $retval = 'bad'; }
    }
    return $retval;
}

sub calculateGeometricMean
{
    my @values = @_;
    my $cummProd = 1;
    foreach my $value (@values)
    {
        $cummProd = $cummProd * $value;
    }
    return ($cummProd**(1.0/@values));
}

sub calculateModelPvals
{
    my ($modelPopCode, $admixArr_ref) = @_;
    my %retval = ();

    foreach my $modelName (sort keys %modelName2modelPop2params)
    {
        my @dimPvals = ();
        for (my $i=0; $i<5; $i++)
        {
            #transform to projection in new? basis
            my $dimProj = 0.0;
            for (my $j=0; $j<5; $j++)
            {
                $dimProj = $dimProj + $modelName2modelPop2params{$modelName}{$modelPopCode}[$i][$j]*@{$admixArr_ref}[$j];
            }

            #convert to z-score
            my $zscore = abs($dimProj-$modelName2modelPop2params{$modelName}{$modelPopCode}[$i][5])/$modelName2modelPop2params{$modelName}{$modelPopCode}[$i][6];

            #convert to p-value
            my $truncatedZ = int($zscore*100+0.5)/100; #round to two decimal places
            $truncatedZ = 8 if $truncatedZ > 8;
            push @dimPvals, $z_to_twoTailArea{$truncatedZ};
        }
        $retval{$modelName} = calculateGeometricMean(@dimPvals);
    }
    return (\%retval);
}

my $headerLine;

print "Loading model parameters...\n" if $debug;
open(IFH, $modelParamsFile) or die;

#expect: model	modelPop	uAFR	EUR	AMR	SAS	EAS	mean	sd
$headerLine = readline(IFH);

while(<IFH>)
{
    #expect: model	modelPop	uAFR	EUR	AMR	SAS	EAS	mean	sd
    $_ =~ s/\R$//;
    my @fields = split(/\t/);
    if (not exists $modelName2modelPop2params{$fields[0]})
    {
        $modelName2modelPop2params{$fields[0]} = {};
    }
    if (not exists $modelName2modelPop2params{$fields[0]}{$fields[1]})
    {
        $modelName2modelPop2params{$fields[0]}{$fields[1]} = [];
    }
    push @{$modelName2modelPop2params{$fields[0]}{$fields[1]}}, [splice(@fields,2,7)];
}
close(IFH);

#print join(',',sort keys %modelName2modelPop2params)."\n";
#print join(',',sort keys $modelName2modelPop2params{'PCA'})."\n";
#print join(',',$modelName2modelPop2params{'PCA'}{'EUR'})."\n";
#print join(',',@{$modelName2modelPop2params{'PCA'}{'EUR'}[0]})."\n";

print "Loading mapping from sample.ethnicity to QC model population code...\n" if $debug;
my %sampleEthnicity2modelPopCode;
open(IFH, $ethnicityToModelMappingFile) or die;
$headerLine = readline(IFH);
while(<IFH>)
{
    $_ =~ s/\R$//;
    my @fields = split(/\t/);
    $sampleEthnicity2modelPopCode{$fields[0]} = $fields[1];
}
close(IFH);

print "Loading z-to-p table...\n" if $debug;
open(IFH, $zToPFile) or die;
$headerLine = readline(IFH);
while(<IFH>)
{
    $_ =~ s/\R$//;
    my @fields = split(/\t/);
    $z_to_twoTailArea{$fields[0]} = $fields[1];
}
close(IFH);

#print $z_to_twoTailArea{int(1.05346*100)/100}."\n";
#print $z_to_twoTailArea{int(1.10346*100)/100}."\n";

print "Loading sample.ethnicity data from $metadata_fn file...\n" if $debug;
my %sampleId2sampleEthnicity;
open(IFH, $metadata_fn) or die;
$headerLine = readline(IFH);
{
    my $sampleEthnicityIdx = -1;
    my $sampleIdIdx = -1;
    $headerLine =~ s/\R$//;
    my @fields = split(/\t/, $headerLine);
    for (my $i=0; $i<@fields; $i++)
    {
        if ($fields[$i] eq 'sample.ethnicity')
        {
            $sampleEthnicityIdx = $i;
        }
        if ($fields[$i] eq 'sample.id')
        {
            $sampleIdIdx = $i;
        }
    }
    if ($sampleEthnicityIdx == -1)
    {
        warn("sample.ethnicity column not found in ".$metadata_fn."\n");
        #We can't do anything with this project but we also don't consider
        #this a failure.
        exit;
    }
    elsif ($sampleIdIdx == -1)
    {
        die("sample.id column not found in ".$metadata_fn."\n");
    }
    else
    {
        while(<IFH>)
        {
            $_ =~ s/\R$//;
            @fields = split(/\t/);
            if (@fields > $sampleIdIdx and @fields > $sampleEthnicityIdx)
            {
                if (exists $sampleId2sampleEthnicity{$fields[$sampleIdIdx]} and $sampleId2sampleEthnicity{$fields[$sampleIdIdx]} ne $fields[$sampleEthnicityIdx])
                {
                    warn("Sample $fields[$sampleIdIdx] has at least two sample.ethnicity values: '$sampleId2sampleEthnicity{$fields[$sampleIdIdx]}' and '$fields[$sampleEthnicityIdx]'\n");
                }
                else
                {
                    $sampleId2sampleEthnicity{$fields[$sampleIdIdx]} = $fields[$sampleEthnicityIdx];
                }
            }
        }
    }
}
close(IFH);


print "Opening genetic ancestry results file ( $ancestryPredictionsFile ) ...\n" if $debug;
open(IFH, $ancestryPredictionsFile) or die;
$headerLine = readline(IFH);
$headerLine =~ s/\R$//;
#expect: SampleLabel	MissingPercent	uAFR	EUR	AMR	SAS	EAS	BestMatch
if ($headerLine ne "SampleLabel\tMissingPercent\tuAFR\tEUR\tAMR\tSAS\tEAS\tBestMatch") { die("Unexpected column header on ancestry results file: $headerLine"); }

open(OFH, '>'.$ofn) or die("Could not write QC note/warn output file $ofn");
print OFH "sample\tassay\taction\treason\tdetails\n";

while(<IFH>)
{
    #chomp; #no need since we don't need the last field
    my @fields = split(/\t/);
    if (@fields == 8)
    {
        my $sampleId = $fields[0];
        if (not exists $sampleId2sampleEthnicity{$sampleId} or $sampleId2sampleEthnicity{$sampleId} eq '.')
        {
            print OFH "$sampleId\t*\tnote\tNO_TEST: no sample.ethnicity\n";
        }
        else
        {
            if (not exists $sampleEthnicity2modelPopCode{$sampleId2sampleEthnicity{$sampleId}})
            {
                #print "NOTE: unhandled sample.ethnicity value '$sampleId2sampleEthnicity{$sampleId}' for sample.id '$sampleId'\n";
                print OFH "$sampleId\t*\twarn\tunhandled sample.ethnicity value\t"
                        . "unknown_ethnicity=$sampleId2sampleEthnicity{$sampleId}\n";
                warn "Unhandled sample.ethnicity value: $sampleId2sampleEthnicity{$sampleId}\n" if ($opt_v);
            }
            else
            {
                my $modelPopCode = $sampleEthnicity2modelPopCode{$sampleId2sampleEthnicity{$sampleId}};
                my @admixArr = splice(@fields, 2,5);
                my %modelName2Pval = %{calculateModelPvals($modelPopCode, \@admixArr)};
                my $maxPval = 0;
                my $outlierPredictionCount = 0;
                my @formattedModelPvals= ();
                foreach my $modelName (sort keys %modelName2Pval)
                {
                    push @formattedModelPvals, sprintf('%.3e', $modelName2Pval{$modelName});
                    if ($modelName2Pval{$modelName} < 0.02)
                    {
                        $outlierPredictionCount++;
                    }
                    $maxPval = (($maxPval < $modelName2Pval{$modelName})?$modelName2Pval{$modelName}:$maxPval);
                }

                my $ruleBasedDeterminationResult;
                my $details = 
                              "max_p-val=".sprintf('%.3e',$maxPval).';'
                             ."outlier_predictions=$outlierPredictionCount of 3 (".join(',',@formattedModelPvals).');'
                             ."predicted_(uAFR,EUR,AMR,SAS,EAS)_admixture=(".join(',',@admixArr).')';

                if (($ruleBasedDeterminationResult = ruleBasedDetermination($modelPopCode, \@admixArr)) eq 'bad')
                {
                    #warn
                    print OFH "$sampleId\t*\twarn\t"
                            . "WORRISOME: Sample failed genetic-ancestry-vs-sample.ethnicity rules for '$modelPopCode'"
                            . "\t$details\n";
                }
                else
                {
                    #note
                    print OFH "$sampleId\t*\tnote\t"
                            . "GOOD: Sample passed genetic-ancestry-vs-sample.ethnicity rules for '$modelPopCode'"
                            . "\t$details\n";
                }
            }
        }
    }
}
close(IFH);

close(OFH);

print "Wrote $ofn \n" if $debug;
system "chown ".(($opt_v)?'-v':'')." :bioinfo-unxgds $ofn";
system "chmod ".(($opt_v)?'-v':'')." g+w $ofn";

