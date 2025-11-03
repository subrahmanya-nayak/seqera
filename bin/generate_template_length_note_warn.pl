#!/usr/bin/env perl
#REVISION HISTORY:
# 0.04 John Calley Oct-14-2020
#  --Added TSO_500 to the not_projects list. The stitching of DNA reads and
#  the mix of DNA/RNA really makes this problematic.
# 0.03 John Calley Nov-27-2018
#  --Modified extensively to conform to our new qc_note_warn standards
# 0.02 John Calley Aug-29-2017
#  --Modified to accept header line with Assay as well as Sample
use strict;
use warnings FATAL => 'all';
use Getopt::Std;
use File::Basename;
use Cwd qw(abs_path);

use FindBin;
use lib $FindBin::Bin;
use qc_warn_util qw(initial_processing $default_usage);

# Goal:  Want to flag assays and/or samples with template length distributions "that look weird"
#        "Weird" is a relative term...  And requires checks at project-, sample-, and assay-level
#
#        Several previous attempts failed in interesting and creative ways, so cluster bottom up
#        (ie, assay-level)  Check intra-sample distances, number of distinct project-level
#        distributions/clusters, and assay/sample/project vs "ideal"
#
#        Based on looking at template length data across all RNASeq projects (FEB-2017),
#        template lengths generally look a bit like a logistic-truncated Poisson...
#        But there are some really funky ones and the ideal is really a step function at the
#        desired fragment length
#

my %referenceRangeInfo =    # circa FEB-2017
  (
    'intraSampleAssayDist', { 'mean', 0.0030322596, 'stddev', 0.0601641140 },
    'interSampleAssayDist', { 'mean', 0.0281840283, 'stddev', 0.0194540298 },
    'projectDistanceFromIdeal',
    { 'mean', 0.1069738778, 'stddev', 0.0227440668 },
    'sampleDistanceFromIdeal',
    { 'mean', 0.1163964535, 'stddev', 0.0338262357 },
    'assayDistanceFromIdeal',
    { 'mean', 0.1150741906, 'stddev', 0.0258523994 },
    'projectMinBinFrac',     { 'mean', 0.1054905095, 'stddev', 0.1057934745 },
    'projectMaxBinFrac',     { 'mean', 0.0598558384, 'stddev', 0.0410968572 },
    'projectBookendBinFrac', { 'mean', 0.1653463478, 'stddev', 0.1181108601 },
    'templateToReadRatio',
    { 'mean', 2.0255622485, 'stddev', 0.8076515966 },    #not actually used
    'unreadCentralRegionLength',
    { 'mean', -11.55427917, 'stddev', 57.514023842 },    #not actually used
  );

#
#        Project-level:
#          A. Top-down
#            Since projects are generally assumed to have used same/similar sample prep,
#            pretend that all of the template lengths came from a single distribution...
#            1. Cumm counts for all assays (for each bin) at the project-level,
#            2. Generate a project-level cdf,
#            3. Compare to the ideal distr,
#            4. Compare samples and assays to the project-level cumm cdf
#          B. Bottom-up
#            How many different distributions of template length do there seem to be in the project?
#            Check pairwise distances between sample-level cdfs (or assay-level if assay2sample is unavailable)
#
#        Sample-level:
#          A. Sample vs project: cdf looks like the project-level cdf?
#          B. Assay vs assay (for sample): consistently similar cdfs
#          C. Comparison with read length and length expected (based on fq2attribute)
#
#        Assay-level:
#          A. Assay vs project: cdf looks like the project-level cdf?
#          B. Comparison with read length and length expected (based on fq2attribute)
#
#
#
#       Future thoughts:
#           Issues frequently crop up at the flow cell level.  Might want to check for this to warn about assay.flow_cell and not sporadically about the associated assays/samples
#
#

#warning thresholds
my $outlierZThreshold =
  2.575;    #3.000 => ~0.1% warning rate; 2.575 => approx 0.5%;

# for assay-assay (inter-/intra-sample) consistency checking
my $projectIntraSampleDistanceZThreshold = 1.000;    # 1.000 => ~16%
my $projectIntraSampleDistanceThreshold =
  $referenceRangeInfo{'intraSampleAssayDist'}->{'mean'} +
  $projectIntraSampleDistanceZThreshold *
  $referenceRangeInfo{'intraSampleAssayDist'}->{'stddev'}
  ;    # 0.025 is a ballpark number?
my $projectInterSampleDistanceZThreshold = 1.282;    # 1.282 => ~10%
my $projectInterSampleDistanceThreshold =
  $referenceRangeInfo{'interSampleAssayDist'}->{'mean'} +
  $projectInterSampleDistanceZThreshold *
  $referenceRangeInfo{'interSampleAssayDist'}->{'stddev'}
  ;    # 0.150 is a ballpark number?
my $noisyProjectSampleFrac = 0.20;
my $noisyProjectSampleN    = 2;

my $projectMultipleDistributionSampleCliqueFrac = 0.10
  ; # 10% --> good enough to make a clique vs an outlier...                         #not implemented...
my $projectMultipleDistributionSampleCliqueN = 2
  ; # as long as there are at least n=2 in 10% (so we only get this if N>=20)       #implemented (but not explicitly)

my $innerBinReadCountThreshold =
  2000;    #count lower than this makes CDF comparisons dicey
my $medianSampleTemplateLengthStddevThreshold = 25.0
  ; #some projects only have one assay per sample, so this gives a check for project-level variability in that case

my $minExpectedReadLengthRangeToWarn = 10;

my @not_project_types = qw(DNA_chip RiboProfiling miRSeq TSO_500);


our ($opt_v, $opt_t, $opt_f, $opt_p);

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

my $odn       = "$rdn/meta_data";
my $tlenFile  = "$rdn/alignment_QC/template_lengths.txt";
my $ofn       = "$odn/QC_tlen_results.txt";
my @input_fns = ($tlenFile);
my $debug          = 0;
my (%a2s, %s2m, %a2m);
my ($status, $benign) = initial_processing($rdn, \@not_project_types, \@input_fns, $ofn,
                                           $opt_v, \%a2s, \%s2m, \%a2m);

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


my $noNoteWarn = 1;

my %s2a = ();
foreach my $asy (keys %a2s) {

    if (not exists $s2a{ $a2s{$asy} }) {
        $s2a{ $a2s{$asy} } = [];
    }
    push @{ $s2a{ $a2s{$asy} } }, $asy;
}
my $sampleCount = 0 + (keys %s2a);

#open the outfile...  Some failure modes can simply be project-level warnings?
# annoying that the terminology evolves...  "batch" here means "assay"
open(OFH, '>' . $ofn) or die("Could not open $ofn for writing \n");
print OFH "sample\tassay\taction\treason\tdetails\n";

#Since we need results at three levels (assay, sample, and project), load the tlen whole file...
# to avoid keeping too many copies of the data in memory, populate one struct per level and operate on it in place
# common scheme for all when we're "done":
#   minBin will hold minBinCumm/totalCumm -- fill missing values with zero
#   maxBin will hold maxBinCumm/totalCumm -- fill missing values with zero
#   all other bins will hold innerBin cdf -- fill any missing inner values for assay/sample with previous value (ie, treat the cumm addition as zero)
my (%binToProjectData, %sampleToBinToData, %assayToBinToData) =
  ((), (), ());

my $expectedTlenHeaderLine1 =
  "Sample\tMaxBin\tCount\tProperlyPaired\tIsLargest";
my $expectedTlenHeaderLine2 =
  "Assay\tMaxBin\tCount\tProperlyPaired\tIsLargest";
my %unmappedAssays = ();
open(IFH, $tlenFile) or die("Could not open $tlenFile for reading \n");
warn "Loading tlen info from $tlenFile ...\n" if ($opt_v);
my $line = readline(IFH);
chomp $line;

if (    $line ne $expectedTlenHeaderLine1
    and $line ne $expectedTlenHeaderLine2)
{
    warn
      "Did not find expected header in $tlenFile -- trying to recover...\n"
      if ($opt_v);

    #maybe we just have no header?
    my @arr = split(/\t/, $line);
    if (@arr == 5 and exists $a2s{ $arr[0] }) {
        warn
"Looks like a valid data line -- ignoring lack of header in $tlenFile and continuing ...\n"
          if ($opt_v);
        $binToProjectData{ $arr[1] } = $arr[2];
        if (not exists $a2s{ $arr[0] }) {
            $unmappedAssays{ $arr[0] } = 1;
        }
        else {
            if (not exists $sampleToBinToData{ $a2s{ $arr[0] } }) {
                $sampleToBinToData{ $a2s{ $arr[0] } } = {};
            }
            $sampleToBinToData{ $a2s{ $arr[0] } }{ $arr[1] } = $arr[2];
            if (not exists $assayToBinToData{ $arr[0] }) {
                $assayToBinToData{ $arr[0] } = {};
            }
            $assayToBinToData{ $arr[0] }{ $arr[1] } = $arr[2];
        }
    }
    else {
        close(IFH);
        die("Unexpected template length data format in $tlenFile \n");
    }
}
while (<IFH>) {
    chomp;
    my @arr = split(/\t/);
    if (@arr >= 3) {
        if (not exists $binToProjectData{ $arr[1] }) {
            $binToProjectData{ $arr[1] } = $arr[2];
        }
        else {
            $binToProjectData{ $arr[1] } += $arr[2];
        }
        if (not exists $a2s{ $arr[0] }) {
            $unmappedAssays{ $arr[0] } = 1;
        }
        else {
            if (not exists $sampleToBinToData{ $a2s{ $arr[0] } }) {
                $sampleToBinToData{ $a2s{ $arr[0] } } = {};
            }
            if (not exists $sampleToBinToData{ $a2s{ $arr[0] } }{ $arr[1] }) {
                $sampleToBinToData{ $a2s{ $arr[0] } }{ $arr[1] } =
                  $arr[2];
            }
            else {
                $sampleToBinToData{ $a2s{ $arr[0] } }{ $arr[1] } +=
                  $arr[2];
            }
            if (not exists $assayToBinToData{ $arr[0] }) {
                $assayToBinToData{ $arr[0] } = {};
            }
            if (not exists $assayToBinToData{ $arr[0] }{ $arr[1] }) {
                $assayToBinToData{ $arr[0] }{ $arr[1] } = $arr[2];
            }
            else {
                $assayToBinToData{ $arr[0] }{ $arr[1] } += $arr[2];
            }
        }
    }
}
close(IFH);
warn "Loaded tlen info from $tlenFile \n" if ($opt_v);

if ((0 + (keys %unmappedAssays)) > 0) {
    print OFH
"*\t*\twarn\tNot all assays were not mapped to samples\tunmapped-assay-list=",
      join(',', sort { lc($a) cmp lc($b) } keys %unmappedAssays), "\n";
    $noNoteWarn = 0;
}

sub convertCountsToStats {
    my ($orderedBinsRef, $binCountHashRef) = @_;
    my $retVal =
      {}; #return one hash of the transformed data...  Either populate with errors/warnings or the data of interest

    # minBin and maxBin are replaced with frac of total counts
    # all "inner" bins are replaced with CDF for inner bins
    # add an interpolated inner median template length
    my $binCount    = @{$orderedBinsRef};
    my $minBinCount = (
        (exists $binCountHashRef->{ $orderedBinsRef->[0] })
        ? $binCountHashRef->{ $orderedBinsRef->[0] }
        : 0
    );
    my $maxBinCount = (
        (exists $binCountHashRef->{ $orderedBinsRef->[ $binCount - 1 ] })
        ? $binCountHashRef->{ $orderedBinsRef->[ $binCount - 1 ] }
        : 0
    );
    my $totalCumm = $minBinCount + $maxBinCount;
    my $innerCumm = 0;
    for (my $i = 1 ; $i < $binCount - 1 ; $i++) {
        if (exists $binCountHashRef->{ $orderedBinsRef->[$i] }) {
            $totalCumm += $binCountHashRef->{ $orderedBinsRef->[$i] };
            $innerCumm += $binCountHashRef->{ $orderedBinsRef->[$i] };
        }
        $binCountHashRef->{ $orderedBinsRef->[$i] } = $innerCumm;
    }
    if ($totalCumm == 0) {
        $retVal->{"warning"} = "Total read count across all bins was zero";
    }
    elsif ($innerCumm == 0) {
        $retVal->{"warning"} = "Total read count across inner bins was zero";
    }
    else {
        $binCountHashRef->{"total_read_count"}      = $totalCumm;
        $binCountHashRef->{"inner_bins_read_count"} = $innerCumm;
        my $medianTemplateLength = 0;
        for (my $i = 1 ; $i < $binCount - 1 ; $i++) {
            $binCountHashRef->{ $orderedBinsRef->[$i] } /= $innerCumm;
            if ($binCountHashRef->{ $orderedBinsRef->[$i] } >= 0.5) {
                if ($i == 1) {
                    $medianTemplateLength = $orderedBinsRef->[$i];
                }
                elsif (
                    $binCountHashRef->{ $orderedBinsRef->[ $i - 1 ] } < 0.5)
                {
                    my $xa = $orderedBinsRef->[ $i - 1 ];
                    my $xb = $orderedBinsRef->[$i];
                    my $ya = $binCountHashRef->{$xa};
                    my $yb = $binCountHashRef->{$xb};
                    $medianTemplateLength =
                      $xa + ($xb - $xa) * (0.5 - $ya) / ($yb - $ya);
                }
            }
        }
        $binCountHashRef->{"median_inner_template_length"} =
          $medianTemplateLength;
        if (exists $binCountHashRef->{ $orderedBinsRef->[0] }) {
            $binCountHashRef->{ $orderedBinsRef->[0] } /= $totalCumm;
        }
        else {
            $binCountHashRef->{ $orderedBinsRef->[0] } = 0;
        }
        if (exists $binCountHashRef->{ $orderedBinsRef->[ $binCount - 1 ] }) {
            $binCountHashRef->{ $orderedBinsRef->[ $binCount - 1 ] } /=
              $totalCumm;
        }
        else {
            $binCountHashRef->{ $orderedBinsRef->[ $binCount - 1 ] } = 0;
        }
        $retVal = $binCountHashRef;
    }

    return $retVal;
}

sub calcCDFDist {
    my ($orderedBinsRef, $binCountHashRefA, $binCountHashRefB) = @_;
    my $retVal = 0;

    my $binCount = @{$orderedBinsRef};
    my ($previousCDFBinA, $previousCDFBinB) =
      (0, 0);    #carry values forward across gaps...  Should not be needed.
    for (my $i = 1 ; $i < $binCount - 1 ; $i++) {
        my $binValueA =
          (exists $binCountHashRefA->{ $orderedBinsRef->[$i] })
          ? $binCountHashRefA->{ $orderedBinsRef->[$i] }
          : $previousCDFBinA;
        my $binValueB =
          (exists $binCountHashRefB->{ $orderedBinsRef->[$i] })
          ? $binCountHashRefB->{ $orderedBinsRef->[$i] }
          : $previousCDFBinB;
        $retVal += ($binValueB - $binValueA)**2;
        $previousCDFBinA = $binValueA;
        $previousCDFBinB = $binValueB;
    }
    $retVal /= ($binCount - 2);
    $retVal = $retVal**0.5;

    return $retVal;
}

sub calcCDFPlusBookendsDist {
    my ($orderedBinsRef, $binCountHashRefA, $binCountHashRefB) = @_;
    my $retVal = 0;

    my $binCount = @{$orderedBinsRef};
    my ($previousCDFBinA, $previousCDFBinB) =
      (0, 0);    #carry values forward across gaps...  Should not be needed.
    for (my $i = 0 ;
        $i < $binCount ; $i++)    #add terms for min/max bin disrepancies...
    {
        my $binValueA =
          (exists $binCountHashRefA->{ $orderedBinsRef->[$i] })
          ? $binCountHashRefA->{ $orderedBinsRef->[$i] }
          : $previousCDFBinA;
        my $binValueB =
          (exists $binCountHashRefB->{ $orderedBinsRef->[$i] })
          ? $binCountHashRefB->{ $orderedBinsRef->[$i] }
          : $previousCDFBinB;
        $retVal += ($binValueB - $binValueA)**2;
        $previousCDFBinA = $binValueA;
        $previousCDFBinB = $binValueB;
    }

    $retVal /= $binCount;
    $retVal = $retVal**0.5;

    return $retVal;
}

sub calcHashZScores {
    my ($hashRef) = @_;
    my %hashCopy = %{$hashRef};

    my $n = (0 + (keys %hashCopy));
    if ($n < 3) {
        foreach my $key (keys %hashCopy) {
            $hashCopy{$key} = 0;
        }
    }
    else {
        my $mean = 0;
        foreach my $val (values %hashCopy) {
            $mean += $val;
        }
        $mean /= $n;

        my $stddev = 0;
        foreach my $val (values %hashCopy) {
            $stddev += ($val - $mean)**2;
        }
        $stddev /= $n;
        $stddev = $stddev**0.5;

        if ($stddev == 0) {
            foreach my $key (keys %hashCopy) {
                $hashCopy{$key} = 0;
            }
        }
        else {
            foreach my $key (keys %hashCopy) {
                $hashCopy{$key} = ($hashCopy{$key} - $mean) / $stddev;
            }
        }
    }

    return \%hashCopy;
}

sub calcRefRangeZ {
    my ($refRangeType, $rawScore) = @_;
    my $retval = 0;

    if (not exists $referenceRangeInfo{$refRangeType}) {
        die(
"Unknown calculation: Cannot calculate z-score against reference ranges of type $refRangeType\n"
        );
    }
    elsif ($referenceRangeInfo{$refRangeType}{'stddev'} == 0) {
        $retval = 999;
    }
    else {
        $retval =
          ($rawScore - $referenceRangeInfo{$refRangeType}{'mean'}) /
          $referenceRangeInfo{$refRangeType}{'stddev'};
    }

    return $retval;
}

sub medianOfSortedArray {
    my ($arrayRef) = @_;
    my $retVal;

    my $elementCount = 0 + @{$arrayRef};
    if ($elementCount > 0) {
        if ($elementCount % 2 == 1) {
            $retVal = $arrayRef->[ ($elementCount - 1) / 2 ];
        }
        else {
            $retVal = ($arrayRef->[ $elementCount / 2 ] +
                  $arrayRef->[ $elementCount / 2 - 1 ]) / 2.0;
        }
    }

    return $retVal;
}

sub calcBasicStats {
    my ($arrayRef) = @_;

    my ($n, $min, $median, $max, $mean, $stddev) = (0, 0, 0, 0, 0, 0);
    my @values = sort { $a <=> $b } @{$arrayRef};
    if (@values > 0) {
        $n   = @values;
        $min = $values[0];
        $max = $values[$#values];

        if ($n % 2 == 1) {
            $median = $values[ ($n - 1) / 2 ];
        }
        else {
            $median = ($values[ $n / 2 ] + $values[ $n / 2 - 1 ]) / 2.0;
        }

        $mean = 0;
        foreach my $value (@values) {
            $mean += $value / $n;
        }

        $stddev = 0;
        foreach my $value (@values) {
            $stddev += (($value - $mean)**2);
        }
        $stddev /= ($n >= 2) ? ($n - 1) : 1;
        $stddev = $stddev**0.5;
    }

    return {
        'n',   $n,   'min',  $min,  'median', $median,
        'max', $max, 'mean', $mean, 'stddev', $stddev
    };
}

if ($debug == 1) {
    my %metaElems = ();
    foreach my $a (%a2m) {
        foreach my $m (keys %{ $a2m{$a} }) {
            $metaElems{$m} = 1;
        }
    }
    foreach my $a (%s2m) {
        foreach my $m (keys %{ $s2m{$a} }) {
            $metaElems{$m} = 1;
        }
    }
    print join("\n", sort { lc($a) cmp lc($b) } keys %metaElems), "\n";
}

my @orderedBins = sort { $a <=> $b } keys %binToProjectData;
if (@orderedBins < 3) {
    warn "Failed to find at least three template length bins in $tlenFile \n";
    print OFH
"*\t*\twarn\tFailed to find at least three template length bins\ttemplate-length-file=$tlenFile\n";
    $noNoteWarn = 0;
}
else {
#convert cumms to CDFs...  Assay and sample are supposed to be SAME SAMPLE, so they REALLY ought to have the same tlen distr
#  assay
    my @orderedAssayIds =
      sort { lc($a) cmp lc($b) } keys %assayToBinToData;
    foreach my $assay (@orderedAssayIds) {
        if (not exists $a2s{$assay}) {
            warn
"WARNING: Assay id $assay present in template length data but not in metadata.\n";
        }
        convertCountsToStats(\@orderedBins, \%{ $assayToBinToData{$assay} });
    }
    my %lowDepthAssays = ();
    foreach my $assayId (keys %assayToBinToData) {
        if (exists $assayToBinToData{$assayId}->{'inner_bins_read_count'}
            and $assayToBinToData{$assayId}->{'inner_bins_read_count'} <
            $innerBinReadCountThreshold)
        {
            $lowDepthAssays{$assayId} = 1;
            if (exists $a2s{$assayId}) {
                print OFH
"$a2s{$assayId}\t$assayId\twarn\tExtremely low useful read depth\tinner-bins-read-count=$assayToBinToData{$assayId}->{'inner_bins_read_count'}\n";
                $noNoteWarn = 0;
            }
        }
    }

    #  sample
    my @orderedSampleIds =
      sort { lc($a) cmp lc($b) } keys %sampleToBinToData;
    foreach my $sample (@orderedSampleIds) {
        if (not exists $s2a{$sample}) {
            warn
"WARNING: Sample id $sample present in template length data but not in metadata.\n";
        }
        convertCountsToStats(\@orderedBins,
            \%{ $sampleToBinToData{$sample} });
    }

    #  project
    convertCountsToStats(\@orderedBins, \%binToProjectData);

    ##############################################################################################################

    #inter-/intra-sample pairwise assay-assay checks
    my @sameSampleAssayDists                       = ();
    my %noisySamples                               = ();
    my $checkForSampleCliquesBasedOnDiffAssayDists = 0;
    my $maxAssayAssayDist                          = 0;
    for (my $i = 0 ; $i < @orderedAssayIds - 1 ; $i++) {
        if (exists $lowDepthAssays{ $orderedAssayIds[$i] }) { next; }
        for (my $j = $i ; $j < @orderedAssayIds ; $j++) {
            if (exists $lowDepthAssays{ $orderedAssayIds[$j] }) { next; }
            my $dist = calcCDFPlusBookendsDist(
                \@orderedBins,
                \%{ $assayToBinToData{ $orderedAssayIds[$i] } },
                \%{ $assayToBinToData{ $orderedAssayIds[$j] } }
            );
            if ($dist > $maxAssayAssayDist) {
                $maxAssayAssayDist = $dist;
            }
            if (    exists $a2s{ $orderedAssayIds[$i] }
                and exists $a2s{ $orderedAssayIds[$j] })
            {
                if ($a2s{ $orderedAssayIds[$i] } eq
                    $a2s{ $orderedAssayIds[$j] })
                {
                    push @sameSampleAssayDists, $dist;
                    if ($dist >= $projectIntraSampleDistanceThreshold) {
                        if (
                            not exists
                            $noisySamples{ $a2s{ $orderedAssayIds[$i] } })
                        {
                            $noisySamples{ $a2s{ $orderedAssayIds[$i] } } =
                              $dist;
                        }
                        elsif (
                            $noisySamples{ $a2s{ $orderedAssayIds[$i] } } <
                            $dist)
                        {
                            $noisySamples{ $a2s{ $orderedAssayIds[$i] } } =
                              $dist;
                        }
                    }
                }
                else {
                    if ($dist >= $projectInterSampleDistanceThreshold) {
                        $checkForSampleCliquesBasedOnDiffAssayDists = 1;
                    }
                }
            }
        }
    }

    #Is the project noisy overall?
    #  Same-sample assays as an indicator
    my %sameSampleAssayDistStats =
      %{ calcBasicStats(\@sameSampleAssayDists) };
    my $noisySampleCount = 0 + (keys %noisySamples);
    my $noisyProject = 0;
    if (    $noisySampleCount >= $noisyProjectSampleN
        and $noisySampleCount > $sampleCount * $noisyProjectSampleFrac)
    {
        $noisyProject = 1;
        print OFH
"*\t*\twarn\tAssay-level template length distributions show high levels of intra-sample variability\tassay-pairwise-distance-mean="
          . sprintf('%.6f', $sameSampleAssayDistStats{'mean'})
          . ";assay-pairwise-distance-stddev="
          . sprintf('%.6f', $sameSampleAssayDistStats{'stddev'}) . "\n";
        $noNoteWarn = 0;

        $referenceRangeInfo{'intraSampleAssayDist'}->{'mean'} =
          $sameSampleAssayDistStats{'mean'};
        $referenceRangeInfo{'intraSampleAssayDist'}->{'stddev'} =
          $sameSampleAssayDistStats{'stddev'};
        $projectIntraSampleDistanceThreshold =
          $referenceRangeInfo{'intraSampleAssayDist'}->{'mean'} +
          $projectIntraSampleDistanceZThreshold *
          $referenceRangeInfo{'intraSampleAssayDist'}->{'stddev'};
        foreach my $sampleId (keys %noisySamples) {
            if ($noisySamples{$sampleId} <
                $projectIntraSampleDistanceThreshold)
            {
                delete $noisySamples{$sampleId};
            }
        }
        $noisySampleCount = 0 + (keys %noisySamples);

#adjust sample-sample expectations for this project since it's obviously noisy
        if ($referenceRangeInfo{'interSampleAssayDist'}->{'mean'} <
            $referenceRangeInfo{'intraSampleAssayDist'}->{'mean'})
        {
            $referenceRangeInfo{'interSampleAssayDist'}->{'mean'} =
              $referenceRangeInfo{'intraSampleAssayDist'}->{'mean'};
        }
        if ($referenceRangeInfo{'interSampleAssayDist'}->{'stddev'} <
            $referenceRangeInfo{'intraSampleAssayDist'}->{'stddev'})
        {
            $referenceRangeInfo{'interSampleAssayDist'}->{'stddev'} =
              $referenceRangeInfo{'intraSampleAssayDist'}->{'stddev'};
        }
        if ($projectInterSampleDistanceThreshold <
            $projectIntraSampleDistanceThreshold)
        {
            $projectInterSampleDistanceThreshold =
              $referenceRangeInfo{'interSampleAssayDist'}->{'mean'} +
              $projectInterSampleDistanceZThreshold *
              $referenceRangeInfo{'interSampleAssayDist'}->{'stddev'}
              ;    # 0.150 is a ballpark number?
        }
    }
    else {
#        print OFH "*\t*\tnote\tAssay-level template length distributions show normal levels of intra-sample variability\tassay-pairwise-distance-mean=$sameSampleAssayDistStats{'mean'};assay-pairwise-distance-stddev=$sameSampleAssayDistStats{'stddev'}\n"; $noNoteWarn=0;
    }
    if ($noisySampleCount > 0) {
        foreach my $sampleId (sort { lc($a) cmp lc($b) } keys %noisySamples) {
            my $sampleAssayCount = 0 + @{ $s2a{$sampleId} };

            my %discordantAssays = ();
            foreach my $assayIdA (@{ $s2a{$sampleId} }) {
                if (exists $lowDepthAssays{$assayIdA}) { next; }
                my ($pairCount, $cummPairDist) = (0, 0);
                foreach my $assayIdB (@{ $s2a{$sampleId} }) {
                    if (exists $lowDepthAssays{$assayIdB}) { next; }
                    $pairCount++;
                    my $dist = calcCDFPlusBookendsDist(
                        \@orderedBins,
                        \%{ $assayToBinToData{$assayIdA} },
                        \%{ $assayToBinToData{$assayIdB} }
                    );
                    $cummPairDist += $dist;
                }
                if ($cummPairDist / $pairCount >
                    $projectIntraSampleDistanceThreshold)
                {
                    $discordantAssays{$assayIdA} = $cummPairDist / $pairCount;
                }
            }
            my $discordantAssayCount = 0 + (keys %discordantAssays);
            if (   $discordantAssayCount == 0
                or $discordantAssayCount == $sampleAssayCount)
            {
                print OFH
"$sampleId\t*\twarn\tInconsistent template length distributions for this sample\tmax-assay-pairwise-distance=$noisySamples{$sampleId}\n";
                $noNoteWarn = 0;
            }
            else {
                foreach my $assayId (
                    sort { lc($a) cmp lc($b) }
                    keys %discordantAssays
                  )
                {
                    print OFH
"$sampleId\t$assayId\twarn\tTemplate length distributions inconsistent with other assays for this sample\taverage-assay-pairwise-distance="
                      . sprintf('%.6f', $discordantAssays{$assayId}) . "\n";
                    $noNoteWarn = 0;
                }
            }
        }
    }

    #Is the project noisy overall?
    #  Variability in sample-level median template lengths as an indicator
    if ($noisyProject == 0) {
        my @sampleMedianTemplateLengths = ();
        foreach my $sampleId (keys %sampleToBinToData) {
            if (
                exists $sampleToBinToData{$sampleId}
                ->{'median_inner_template_length'})
            {
                push @sampleMedianTemplateLengths,
                  $sampleToBinToData{$sampleId}
                  ->{'median_inner_template_length'};
            }
        }
        if (@sampleMedianTemplateLengths > 3) {
            my %sampleMTLStats =
              %{ calcBasicStats(\@sampleMedianTemplateLengths) };
            if ($sampleMTLStats{'stddev'} >
                $medianSampleTemplateLengthStddevThreshold)
            {
                print OFH
"*\t*\twarn\tMedian template lengths are highly variable at the sample level\tmedian-sample-template-lengths-stddev="
                  . sprintf('%.6f', $sampleMTLStats{'stddev'}) . "\n";
                $noNoteWarn = 0;
            }
        }
    }

    ##############################################################################################################

    # PROJECT-LEVEL ends checks

    #min/max/bookend bins
    # min frac
    my $highProjectLevelMinFrac = 0;
    {
        my $val = $binToProjectData{ $orderedBins[0] };
        my $zScore = calcRefRangeZ('projectMinBinFrac', $val);
        if ($zScore < $outlierZThreshold) {

#            print OFH "*\t*\tnote\tThe min-length bin fraction of total reads was $val\t\n"; $noNoteWarn=0;
        }
        else {
            $highProjectLevelMinFrac = 1;
            print OFH
"*\t*\twarn\tThe min-length bin fraction of total reads deviated extremely from the reference range\tfraction="
              . sprintf('%.6f', $val) . ";z="
              . sprintf('%.6f', $zScore) . "\n";
            $noNoteWarn = 0;
        }
    }

    # max frac
    my $highProjectLevelMaxFrac = 0;
    {
        my $val = $binToProjectData{ $orderedBins[$#orderedBins] };
        my $zScore = calcRefRangeZ('projectMaxBinFrac', $val);
        if ($zScore < $outlierZThreshold) {

#            print OFH "*\t*\tnote\tThe max-length bin fraction of total reads was $val\t\n"; $noNoteWarn=0;
        }
        else {
            $highProjectLevelMaxFrac = 1;
            print OFH
"*\t*\twarn\tThe max-length bin fraction of total reads deviated extremely from the reference range\tfraction="
              . sprintf('%.6f', $val) . ";z="
              . sprintf('%.6f', $zScore) . "\n";
            $noNoteWarn = 0;
        }
    }

    # bookend frac
    my $highProjectLevelMinMaxFrac = 0;
    {
        my $val =
          $binToProjectData{ $orderedBins[0] } +
          $binToProjectData{ $orderedBins[$#orderedBins] };
        my $zScore = calcRefRangeZ('projectBookendBinFrac', $val);
        if ($zScore < $outlierZThreshold) {

#            print OFH "*\t*\tnote\tThe bookend bins fraction of total reads was $val\t\n"; $noNoteWarn=0;
        }
        else {
            $highProjectLevelMinMaxFrac = 1;
            print OFH
"*\t*\twarn\tThe bookend bins fraction of total reads deviated extremely from the reference range\tfraction="
              . sprintf('%.6f', $val) . ";z="
              . sprintf('%.6f', $zScore) . "\n";
            $noNoteWarn = 0;
        }
    }

    ##############################################################################################################

    #sample cliques?
    my $sampleCliqueCount    = 1;
    my $sampleSingletonCount = 0;
    my %sampleToCliqueNbr    = ();
    if ($checkForSampleCliquesBasedOnDiffAssayDists == 1) {

        #sample-sample distances
        my $maxSampleSampleDist = 0;
        my %distSampleSample    = ();
        my %sampleSampleDist    = ();
        for (my $i = 0 ; $i < @orderedSampleIds - 1 ; $i++) {
            my $sampleIdA = $orderedSampleIds[$i];
            for (my $j = $i + 1 ; $j < @orderedSampleIds ; $j++) {
                my $sampleIdB = $orderedSampleIds[$j];
                my $dist      = calcCDFDist(
                    \@orderedBins,
                    \%{ $sampleToBinToData{$sampleIdA} },
                    \%{ $sampleToBinToData{$sampleIdB} }
                );
                $maxSampleSampleDist =
                  ($maxSampleSampleDist < $dist)
                  ? $dist
                  : $maxSampleSampleDist;
                if (not exists $distSampleSample{$dist}) {
                    $distSampleSample{$dist} = [];
                }
                push @{ $distSampleSample{$dist} },
                  [ $sampleIdA, $sampleIdB ];
                push @{ $distSampleSample{$dist} },
                  [ $sampleIdB, $sampleIdA ];

                if (not exists $sampleSampleDist{$sampleIdA}) {
                    $sampleSampleDist{$sampleIdA} = {};
                }
                if (not exists $sampleSampleDist{$sampleIdB}) {
                    $sampleSampleDist{$sampleIdB} = {};
                }
                $sampleSampleDist{$sampleIdA}->{$sampleIdB} = $dist;
                $sampleSampleDist{$sampleIdB}->{$sampleIdA} = $dist;
            }
        }
        print "Max sample-sample dist: $maxSampleSampleDist\n"
          if ($debug == 1);

        if ($maxSampleSampleDist > $projectInterSampleDistanceThreshold) {
            my $nextCliqueNbr = 1;
            my @orderedDists = sort { $a <=> $b } keys %distSampleSample;
            foreach my $dist (@orderedDists) {
                print "Sample-sample distance: $dist\n" if ($debug == 1);
                if ($dist > $projectInterSampleDistanceThreshold) {

                    #Should be outliers and inter-clique distances now...
                    last;
                }
                else {
                    foreach my $samplePairsRef ($distSampleSample{$dist}) {
                        foreach my $samplePairRef (@{$samplePairsRef}) {
                            if (
                                not exists
                                $sampleToCliqueNbr{ $samplePairRef->[0] })
                            {
                                if (
                                    not exists
                                    $sampleToCliqueNbr{ $samplePairRef->[1] })
                                {
                                    #new clique
                                    print
"Made new clique: $nextCliqueNbr -- samples $samplePairRef->[0] and $samplePairRef->[1]\n"
                                      if ($debug == 1);
                                    $sampleToCliqueNbr{ $samplePairRef->[0] }
                                      = $nextCliqueNbr;
                                    $sampleToCliqueNbr{ $samplePairRef->[1] }
                                      = $nextCliqueNbr++;
                                }
                                else {
                                    $sampleToCliqueNbr{ $samplePairRef->[0] }
                                      = $sampleToCliqueNbr{ $samplePairRef
                                          ->[1] };
                                    print
"Grew clique: $sampleToCliqueNbr{$samplePairRef->[0]}\n"
                                      if ($debug == 1);
                                }
                            }
                            else {
                                if (
                                    not exists
                                    $sampleToCliqueNbr{ $samplePairRef->[1] })
                                {
                                    $sampleToCliqueNbr{ $samplePairRef->[1] }
                                      = $sampleToCliqueNbr{ $samplePairRef
                                          ->[0] };
                                    print
"Grew clique: $sampleToCliqueNbr{$samplePairRef->[0]}\n"
                                      if ($debug == 1);
                                }
                                else {
                                    if (
                                        $sampleToCliqueNbr{ $samplePairRef
                                              ->[0] } !=
                                        $sampleToCliqueNbr{ $samplePairRef
                                              ->[1] })
                                    {
                                        my @cliqueNbrs = (
                                            $sampleToCliqueNbr{
                                                $samplePairRef->[0]
                                            },
                                            $sampleToCliqueNbr{
                                                $samplePairRef->[1]
                                            }
                                        );
                                        @cliqueNbrs =
                                          sort { $a <=> $b } @cliqueNbrs;
                                        foreach my $sampleId (
                                            keys %sampleToCliqueNbr)
                                        {
                                            if (
                                                $sampleToCliqueNbr{$sampleId}
                                                == $cliqueNbrs[1])
                                            {
                                                $sampleToCliqueNbr{$sampleId}
                                                  = $cliqueNbrs[0];
                                            }
                                        }
                                        print
"Merged clique $cliqueNbrs[1] into $cliqueNbrs[0]\n"
                                          if ($debug == 1);
                                    }
                                }
                            }
                        }
                    }
                }
            }

            if ($debug == 1) {
                print "Cliques at the end: ";
                foreach
                  my $cliqueNbr (sort { $a <=> $b } values %sampleToCliqueNbr)
                {
                    print ' ' . $cliqueNbr;
                }
                print "\n";
            }

            my %cliqueNbrRemap = ();
            foreach my $sampleId (@orderedSampleIds) {
                if (not exists $sampleToCliqueNbr{$sampleId}) {
                    $sampleToCliqueNbr{$sampleId} = $nextCliqueNbr++;
                    $sampleSingletonCount++;
                }
                $cliqueNbrRemap{ $sampleToCliqueNbr{$sampleId} } = 'dummy';
            }

            if ($debug == 1) {
                foreach my $sampleId (@orderedSampleIds) {
                    print
"Clique #$sampleToCliqueNbr{$sampleId} <-- Sample $sampleId \n";
                }
            }

            my @orderedCliqueNbrs =
              sort { $a <=> $b } keys %cliqueNbrRemap;
            for (my $i = 0 ; $i < @orderedCliqueNbrs ; $i++) {
                $cliqueNbrRemap{ $orderedCliqueNbrs[$i] } = $i + 1;
            }
            foreach my $sampleId (@orderedSampleIds) {
                $sampleToCliqueNbr{$sampleId} =
                  $cliqueNbrRemap{ $sampleToCliqueNbr{$sampleId} };
            }
            $sampleCliqueCount = 0 + (keys %cliqueNbrRemap);
            if ($debug == 1) {
                print "Sample clique count: ",
                  ($sampleCliqueCount - $sampleSingletonCount),
                  "; Singleton sample count: $sampleSingletonCount\n";
                foreach my $sampleId (@orderedSampleIds) {
                    print $sampleToCliqueNbr{$sampleId}, "\t", $sampleId,
                      "\n";
                }
            }
        }
        if ($sampleCliqueCount - $sampleSingletonCount > 1) {
            print OFH
"*\t*\twarn\tProject does not appear to have a single distribution of template lengths\tclique-count=",
              ($sampleCliqueCount - $sampleSingletonCount),
              ";outlying-sample-count=$sampleSingletonCount\n";
            $noNoteWarn = 0;
            foreach my $sampleId (@orderedSampleIds) {
                if (exists $sampleToCliqueNbr{$sampleId}) {
                    print OFH
"$sampleId\t*\tnote\tSample was in clique #$sampleToCliqueNbr{$sampleId}\tclique-number=$sampleToCliqueNbr{$sampleId}\n";
                }
                else {
                    print OFH
"$sampleId\t*\tnote\tSample was not in a numbered clique\t\n";
                }
            }
        }
        else {
#            print OFH "*\t*\tnote\tProject appears to have a single distribution of template lengths\t\n"; $noNoteWarn=0;
#may not have been any clique assignments attempted...
            foreach my $sampleId (@orderedSampleIds) {
                $sampleToCliqueNbr{$sampleId} = 1;
            }
        }
    }
    else {
#        print OFH "*\t*\tnote\tProject appears to have a single distribution of template lengths\t\n"; $noNoteWarn=0;
        foreach my $sampleId (@orderedSampleIds) {
            $sampleToCliqueNbr{$sampleId} = 1;
        }
    }

    ##############################################################################################################

    if (exists $binToProjectData{'median_inner_template_length'}) {

        #project-level ideal (for use as default)
        my %binToProjectIdealData = ();
        $binToProjectIdealData{ $orderedBins[0] } = 0;
        $binToProjectIdealData{ $orderedBins[$#orderedBins] } = 0;
        for (my $i = 1 ; $i < $#orderedBins ; $i++) {
            $binToProjectIdealData{ $orderedBins[$i] } = (
                (
                    $orderedBins[$i] >=
                      $binToProjectData{'median_inner_template_length'}
                ) ? 1 : 0
            );
        }

        my %cliqueNbrToIdealData            = ();
        my %cliqueNbrToMedianTemplateLength = ();
        my $maxNonSingletonCliqueNbr =
          $sampleCliqueCount - $sampleSingletonCount;
        if ($maxNonSingletonCliqueNbr == 1) {

            #hold all samples to a single ideal
            for (my $i = 1 ; $i <= $sampleCliqueCount ; $i++) {
                $cliqueNbrToIdealData{$i} = \%binToProjectIdealData;
                $cliqueNbrToMedianTemplateLength{$i} =
                  $binToProjectData{'median_inner_template_length'};
            }

            #project vs ideal
            {
                my $distanceFromIdeal =
                  calcCDFDist(\@orderedBins, \%binToProjectIdealData,
                    \%binToProjectData);
                my $zScore = calcRefRangeZ('projectDistanceFromIdeal',
                    $distanceFromIdeal);
                if ($zScore >= $outlierZThreshold) {
                    print OFH
"*\t*\twarn\tExtreme deviation from an ideal template distribution\tlevel=project;distance="
                      . sprintf('%.6f', $distanceFromIdeal) . ";z="
                      . sprintf('%.6f', $zScore) . "\n";
                    $noNoteWarn = 0;
                }
                else {
#                    print OFH "*\t*\tnote\tProject-level distance from an ideal template length distribution was $distanceFromIdeal (z=$zScore)\t\n"; $noNoteWarn=0;
                }
            }
        }
        else {
        #more than one sample-level clique, so we need multiple ideals...  :-/
        # default for outliers
            for (
                my $i = $maxNonSingletonCliqueNbr + 1 ;
                $i <= $sampleCliqueCount ;
                $i++
              )
            {
                $cliqueNbrToIdealData{$i} = \%binToProjectIdealData;
                $cliqueNbrToMedianTemplateLength{$i} =
                  $binToProjectData{'median_inner_template_length'};
            }
            for (my $i = 1 ; $i <= $maxNonSingletonCliqueNbr ; $i++) {
                my @cliqueMedianTemplateLengths = ();
                foreach my $sampleId (keys %sampleToCliqueNbr) {
                    if (
                        exists $sampleToBinToData{$sampleId}
                        ->{'median_inner_template_length'})
                    {
                        push @cliqueMedianTemplateLengths,
                          $sampleToBinToData{$sampleId}
                          ->{'median_inner_template_length'};
                    }
                }
                @cliqueMedianTemplateLengths =
                  sort { $a <=> $b } @cliqueMedianTemplateLengths;
                my $cliqueMedianTemplateLength =
                  medianOfSortedArray(\@cliqueMedianTemplateLengths);

                my %binToIdealData = ();
                $binToIdealData{ $orderedBins[0] } = 0;
                $binToIdealData{ $orderedBins[$#orderedBins] } = 0;
                for (my $i = 1 ; $i < $#orderedBins ; $i++) {
                    $binToIdealData{ $orderedBins[$i] } = (
                        ($orderedBins[$i] >= $cliqueMedianTemplateLength)
                        ? 1
                        : 0
                    );
                }
                $cliqueNbrToIdealData{$i} = \%binToIdealData;
                $cliqueNbrToMedianTemplateLength{$i} =
                  $cliqueMedianTemplateLength;
            }
        }

        #sample vs ideal
        my %sampleIdsExtremelyDeviatingFromIdeal = ();
        foreach my $sampleId (@orderedSampleIds) {
            my $distanceFromIdeal = calcCDFDist(
                \@orderedBins,
                $cliqueNbrToIdealData{ $sampleToCliqueNbr{$sampleId} },
                \%{ $sampleToBinToData{$sampleId} }
            );
            my $zScore =
              calcRefRangeZ('sampleDistanceFromIdeal', $distanceFromIdeal);
            if ($zScore >= $outlierZThreshold) {
                print OFH
"$sampleId\t*\twarn\tExtreme deviation from an ideal template distribution\tlevel=sample;distance="
                  . sprintf('%.6f', $distanceFromIdeal) . ";z="
                  . sprintf('%.6f', $zScore) . "\n";
                $noNoteWarn = 0;
                $sampleIdsExtremelyDeviatingFromIdeal{$sampleId} = 1;
            }
            else {
#                print OFH "$sampleId\t*\tnote\tDistance from an ideal template length distribution was $distanceFromIdeal (z=$zScore)\t\n"; $noNoteWarn=0;
            }
        }

        #assay vs ideal
        foreach my $assayId (@orderedAssayIds) {
            if (exists $lowDepthAssays{$assayId}) { next; }
            if (not exists $a2s{$assayId})        { next; }
            if (
                exists $sampleIdsExtremelyDeviatingFromIdeal{ $a2s{$assayId} }
              )
            {
                next;
            }
            my $sampleId          = $a2s{$assayId};
            my $distanceFromIdeal = calcCDFDist(
                \@orderedBins,
                $cliqueNbrToIdealData{ $sampleToCliqueNbr{$sampleId} },
                \%{ $assayToBinToData{$assayId} }
            );
            my $zScore =
              calcRefRangeZ('assayDistanceFromIdeal', $distanceFromIdeal);
            if ($zScore >= $outlierZThreshold) {
                print OFH
"$sampleId\t$assayId\twarn\tExtreme deviation from an ideal template distribution\tlevel=assay;distance="
                  . sprintf('%.6f', $distanceFromIdeal) . ";z="
                  . sprintf('%.6f', $zScore) . "\n";
                $noNoteWarn = 0;
            }
            else {
#                print OFH "$sampleId\t$assayId\tnote\tDistance from an ideal template length distribution was $distanceFromIdeal (z=$zScore)\t\n"; $noNoteWarn=0;
            }
        }

        #####----------------------------------------------------------------------------------------------------------------------------------------

        my $longestExpectedReadLength = 0;
        {
            my %readLengthToAssay = ();
            foreach my $assay (keys %a2m) {
                if (exists $a2m{$assay}{'assay.read_length'}) {
                    if (
                        not exists
                        $readLengthToAssay{ $a2m{$assay}{'assay.read_length'}
                        })
                    {
                        $readLengthToAssay{ $a2m{$assay}{'assay.read_length'}
                        } = [];
                    }
                    push
                      @{ $readLengthToAssay{ $a2m{$assay}{'assay.read_length'}
                      } }, $assay;
                }
            }
            my @readLengths = keys %readLengthToAssay;
            for (my $i = $#readLengths ; $i >= 0 ; $i--) {
                if ($readLengths[$i] !~ /^(\d+)$/) {
                    if ($readLengths[$i] !~ /^\d+-(\d+)$/) {
                        splice(@readLengths, $i, 1, $1);
                    }
                    else {
                        splice(@readLengths, $i, 1);
                    }
                }
            }
            @readLengths = sort { $b <=> $a } @readLengths;
            my $distinctReadLengthCount = @readLengths;
            if ($opt_v) {
                warn
"Distinct assay.read_length values (n=$distinctReadLengthCount) for $rdn : ",
                  join(
                    ',',
                    sort {
                        if   ($a =~ /^\d+$/ and $b =~ /^\d+$/) { $a <=> $b }
                        else                                   { $a cmp $b }
                    } keys %readLengthToAssay
                  ),
                  "\n";
            }
            if ($distinctReadLengthCount == 0) {
                print OFH
"*\t*\twarn\tNo expected read length metadata available\t\n";
                $noNoteWarn = 0;
            }
            elsif ($distinctReadLengthCount > 1) {
                if ($readLengths[0] - $readLengths[$#readLengths] >
                    $minExpectedReadLengthRangeToWarn)
                {
                    print OFH
"*\t*\twarn\tFound multiple expected read lengths\tn=$distinctReadLengthCount;max=$readLengths[0];all="
                      . join(',', @readLengths) . "\n";
                    $noNoteWarn = 0;
                }
                $longestExpectedReadLength = $readLengths[0];
            }
            else {
                $longestExpectedReadLength = $readLengths[0];
            }
        }
        if ($longestExpectedReadLength > 0) {

            #project vs read length
            my $medianTemplateLengthToReadLengthRatio =
              $binToProjectData{'median_inner_template_length'} /
              $longestExpectedReadLength;
            my $medianUnreadCentralRegionLength =
              int($binToProjectData{'median_inner_template_length'} -
                  2 * $longestExpectedReadLength);
            if ($medianTemplateLengthToReadLengthRatio < 1.0) {
                print OFH
"*\t*\twarn\tThe median template length is shorter than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio="
                  . sprintf('%.6f', $medianTemplateLengthToReadLengthRatio)
                  . ";unread-central-region-length=$medianUnreadCentralRegionLength\n";
                $noNoteWarn = 0;
            }
            else {
#                print OFH "*\t*\tnote\tThe median template length is longer than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio=$medianTemplateLengthToReadLengthRatio;unread-central-region-length=$medianUnreadCentralRegionLength\n"; $noNoteWarn=0;
            }

            #sample vs read length
            my %sampleIdsWithReadLengthIssues = ();
            foreach my $sampleId (@orderedSampleIds) {
                if (
                    exists $sampleToBinToData{$sampleId}
                    ->{'median_inner_template_length'})
                {
                    my $medianTemplateLength =
                      $sampleToBinToData{$sampleId}
                      ->{'median_inner_template_length'};
                    $medianTemplateLengthToReadLengthRatio =
                      $medianTemplateLength / $longestExpectedReadLength;
                    $medianUnreadCentralRegionLength =
                      int($medianTemplateLength -
                          2 * $longestExpectedReadLength);
                    if ($medianTemplateLengthToReadLengthRatio < 1.0) {
                        print OFH
"$sampleId\t*\twarn\tThe median template length is shorter than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio="
                          . sprintf('%.6f',
                            $medianTemplateLengthToReadLengthRatio)
                          . ";unread-central-region-length=$medianUnreadCentralRegionLength\n";
                        $noNoteWarn = 0;
                        $sampleIdsWithReadLengthIssues{$sampleId} = 1;
                    }
                    else {
#                        print OFH "$sampleId\t*\tnote\tThe median template length is longer than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio=$medianTemplateLengthToReadLengthRatio;unread-central-region-length=$medianUnreadCentralRegionLength\n"; $noNoteWarn=0;
                    }
                }
            }

            #assay vs read length
            foreach my $assayId (@orderedAssayIds) {
                if (exists $lowDepthAssays{$assayId}) { next; }
                if (not exists $a2s{$assayId})        { next; }
                if (exists $sampleIdsWithReadLengthIssues{ $a2s{$assayId} }) {
                    next;
                }
                my $sampleId = $a2s{$assayId};
                if (
                    exists $assayToBinToData{$assayId}
                    ->{'median_inner_template_length'})
                {
                    my $medianTemplateLength = $assayToBinToData{$assayId}
                      ->{'median_inner_template_length'};
                    $medianTemplateLengthToReadLengthRatio =
                      $medianTemplateLength / $longestExpectedReadLength;
                    $medianUnreadCentralRegionLength =
                      int($medianTemplateLength -
                          2 * $longestExpectedReadLength);
                    if ($medianTemplateLengthToReadLengthRatio < 1.0) {
                        print OFH
"$sampleId\t$assayId\twarn\tThe median template length is shorter than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio="
                          . sprintf('%.6f',
                            $medianTemplateLengthToReadLengthRatio)
                          . ";unread-central-region-length=$medianUnreadCentralRegionLength\n";
                        $noNoteWarn = 0;
                        $sampleIdsWithReadLengthIssues{$sampleId} = 1;
                    }
                    else {
#                        print OFH "$sampleId\t$assayId\tnote\tThe median template length is longer than the longest expected read length\texpected-read-length=$longestExpectedReadLength;template-to-read-ratio=$medianTemplateLengthToReadLengthRatio;unread-central-region-length=$medianUnreadCentralRegionLength\n"; $noNoteWarn=0;
                    }
                }
            }
        }
    }

}

if ($noNoteWarn == 1) {
    print OFH "*\t*\tnote\tNo warnings\t\n";
}
close(OFH);

exit;

## Please see file perltidy.ERR
