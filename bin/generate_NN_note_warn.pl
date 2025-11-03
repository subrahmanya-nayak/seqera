#!/bin/env perl
#===============================================================================
#
#         FILE:  generate_NN_warn.pl
#
#        USAGE:  ./generate_NN_warn.pl
#
#  DESCRIPTION:
#       Generate QC_Note_Warn warnings and exclusions for 
#           assay 2 sample mappings
#
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  James Scherschel
#      VERSION:  0.01
#      CREATED:  09/23/16 
#     REVISION:  ---
#     REVISION HISTORY:
#     0.03 John Calley 10/12/2020
#       --Added TSO_500 to the not_projects list
#     0.02 John Calley 11/27/2018
#       --Added this header section and 'john-ized' the script significantly
#       --Adapted to the new qc_note_warn standards.
#===============================================================================
use strict;
use warnings FATAL => 'all';

use FindBin;
use Getopt::Std;
use Cwd qw(abs_path);
use FindBin;
use lib $FindBin::Bin;
use qc_warn_util qw(initial_processing $default_usage);



#GOAL:  Generate "Nearest Neighbor" QC note/warn file (based on
#./nearest_neighbor/pairwise_distance.txt and ./metadata/ assay2info data
#
#       Per Calley, use HE distance...  The Chi2 metric looked like it MIGHT
#       better separate "same" from "not same", but this has not been verified
#
#       Check the experiment for one or two distributions
#       If there's only one distribution, we note this fact -- it's
#       (obviously) important for interpretation of the pairwise distances
#       because it implies that all assays look to have come from very similar
#       (same cell line / subject) samples
#
#       Based on examination of ~200 experiments to date (15-Dec-2015)
#        expect that the HE distances [0,1] fall into two distinct
#        distributions on each side of 0.125 when assays involve multiple
#        subjects
#        (ASSUME each is mostly NORMAL)
#         For ~78M "not same" assays, mean=0.2316170 stddev=0.0572013
#         For ~600k "same" assays,    mean=0.0437558 stddev=0.0152731
my ($defaultSameStddev, $defaultDiffStddev) = (0.0152731, 0.0572013);
#my ($defaultSameMean, $defaultDiffMean) = (0.0437558, 0.2316170); #not used
#           Same number of stddev from each mean --> ~2.59 ==> p(two-tail) = 0.009597593194253
#           ==> 0.5% of calling "same" "not same" or vice versa at HE distance = 0.083345767
#
my $heSameDiffThreshold = 0.083345767;
#
#        But... The highest per-experiment mean "same" distance is    0.119871265403197
#           And the lowest per-experiment mean "not same" distance is 0.142292743639015 (and it turns out to be for the same experiment...)
my $maxSameDistance = 0.119871265403197;
my $minDiffDistance = 0.142292743639015;
#         HE distance <=0.13 --> "same" sample dist; HE distance >0.13 --> "not same" samples dist
#
$heSameDiffThreshold = 0.13;
my $requiredStddevSeparation = 2; #require that the "same" and "not same" pairwise distance means be this many stddev apart to believe we have two distinct distributions
#
#       Currently:
#          WARN iff two or more assays look too distant to correctly be assigned to the same sample
#            Note/subwarn the majority cluster (if there is one...); warn the rest
#
#          In the special case of a good cluster of "same" and a single "not
#          same" pairwise distance, warn if annotated as "same"
#      !!! If we want to handle the "not same" with a single "same" distance, we probably have some re-work to do...  See the NOTEs below.


my $debug = 0;

#We currently don't do anything for DNA_chip but we certainly could, so I'm
#leaving this out of the Not list
my @not_project_types = qw(RepSeq RiboProfiling miRSeq TSO_500);




my %exclude_ptypes;
foreach my $pt (@not_project_types) {
    $exclude_ptypes{$pt} = 1;
}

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

my $odn = "$rdn/meta_data";
my $pairwiseDistFile = "$rdn/nearest_neighbor/pairwise_distance.txt";
my $ofn = "$odn/QC_nearestneighbor_results.txt";
my @input_fns = ($pairwiseDistFile);


my %assay2sample;
my ($status, $benign) = initial_processing($rdn, \@not_project_types, \@input_fns, $ofn,
                                           $opt_v, \%assay2sample, undef, undef, ['Human', 'PDX']);

if ($opt_t) {
    print "$status\n";
    exit;
}

if (!$opt_f and $status =~ m/^UpToDate/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
} elsif (!$benign) {
    die "$status";
} elsif (!$opt_f and $status !~ m/^Runnable/) {
    if ($opt_v) {
        warn "Status\t$status\tNothing to be done\n";
    }
    exit;
}

#We're good to go.
if ($opt_v) {
    warn "Status\t$status\tExecuting\n";
}


#this is VERY forgiving...  clusters merge based on nearness of nearest inter-cluster pairs
sub formClusters
{
    my ($assayAArrayRef, $assayBArrayRef, $heArrayRef, $putativeDistCount, $sameMean, $sameStddev, $diffMean, $diffStddev) = @_;

#print join('|+|',@$assayAArrayRef)."\n";
#print join('|-|',@$assayBArrayRef)."\n";
#print join('|*|',@$heArrayRef)."\n";

    #the count of assays (closed form) should be 1+(1+8*@{$pairwiseDistancesArrayRef})**0.5)/2, but we need an assay map anyway...
    my %assay2Idx = ();
    my $assayCount = 0;
    foreach my $assayId (@$assayAArrayRef)
    {
        if (not exists $assay2Idx{$assayId})
        {
            $assay2Idx{$assayId} = $assayCount++;
        }
    }
    foreach my $assayId (@$assayBArrayRef)
    {
        if (not exists $assay2Idx{$assayId})
        {
            $assay2Idx{$assayId} = $assayCount++;
        }
    }

    #initially each assay gets its own cluster
    my @clusterAssignments = ();
    my $clusterCount = $assayCount;
    for (my $i=0; $i<$clusterCount; $i++)
    {
        push @clusterAssignments, $i;
    }

    my @distanceArray = @$heArrayRef; #work with a copy so that we can "consume" values as we go
    my $maxDistanceToMerge = $diffMean; #pretty bogus value...  But it's a reasonable starting point for the "one distribution" case
    if ($putativeDistCount == 1)
    {
        $maxDistanceToMerge = $diffMean; #pretty bogus value...  But it's a reasonable starting point for the "one distribution" case
    } elsif ($putativeDistCount == 2)
    {
        #$maxDistanceToMerge = $sameMean + $requiredStddevSeparation*$sameStddev;  #we could be more conservative by using the larger of the "same" and "not same" stddevs

        #use the "Z-score" point between "same" and "not same" -- x+z*s = X-z*S
        my $zscore = ($diffMean-$sameMean)/($diffStddev+$sameStddev);
        $maxDistanceToMerge = $sameMean + $zscore*$sameStddev;
    } else { die; }
    my ($minDistance, $minDistIdx) = (999, -1);
    do
    {
        ($minDistance, $minDistIdx) = (999, -1);
        for (my $i=0; $i<@distanceArray; $i++)
        {
            if ($distanceArray[$i] < $minDistance)
            {
                $minDistance = $distanceArray[$i];
                $minDistIdx = $i;
            }
        }
        if ($minDistance<=$maxDistanceToMerge and $minDistIdx != -1)
        {
            my $aIdx = $assay2Idx{$assayAArrayRef->[$minDistIdx]};
            my $bIdx = $assay2Idx{$assayBArrayRef->[$minDistIdx]};
            my $minClusterId = (($clusterAssignments[$aIdx] < $clusterAssignments[$bIdx])? $clusterAssignments[$aIdx] : $clusterAssignments[$bIdx]);
            my $maxClusterId = (($clusterAssignments[$aIdx] > $clusterAssignments[$bIdx])? $clusterAssignments[$aIdx] : $clusterAssignments[$bIdx]);
            for (my $i=0; $i<@clusterAssignments; $i++)
            {
                if ($clusterAssignments[$i] == $maxClusterId)
                {
                    $clusterAssignments[$i] = $minClusterId;
                }
            }
            $distanceArray[$minDistIdx] = 9999; #done with this pairwise distance...
        }
    } while ($minDistance<=$maxDistanceToMerge);

    my %assayClusterAssignments = ();
    foreach my $assayId (sort keys %assay2Idx)
    {
    $assayClusterAssignments{$assayId} = $clusterAssignments[$assay2Idx{$assayId}];
    }

    #print join('|', sort keys %assay2Idx)."\n";
    #print join('|', sort values %assayClusterAssignments)."\n";

    return \%assayClusterAssignments;
}

{
    my $nextUniqueSampleId = 0;
    my %sample2uniqueId;
    foreach my $asy (keys %assay2sample) {
        {
            my $smpl = $assay2sample{$asy};
            if (not exists $sample2uniqueId{$smpl})
            {
                $sample2uniqueId{$smpl} = $nextUniqueSampleId++;
            }
        }
    }

    #Read NN pairwise, note HE to check for 1-vs-2 distributions
    my ($putativeSameHEn, $putativeSameHEcumm, @putativeSameHE) = (0,0,());
    my ($putativeDiffHEn, $putativeDiffHEcumm, @putativeDiffHE) = (0,0,());
    my @allHE;

    #build a per-sample set of triples (assayA,assayB,HE)
    my %sample2assayAs = ();
    my %sample2assayBs = ();
    my %sample2HEs = ();

    open(IFH, $pairwiseDistFile) or die;
    my ($assayAColIdx, $assayBColIdx, $sizeColIdx, $manhColIdx, $klColIdx, $heColIdx, $chi2ColIdx) = (-1,-1,-1,-1,-1,-1,-1);
    my $headerLine = readline(IFH);
    if ($headerLine)
    {
        chomp $headerLine;
        my @arr = split(/\t/, $headerLine);
        for (my $i=0; $i<@arr; $i++)
        {
            if    ($arr[$i] eq 'NAME_1') { $assayAColIdx = $i; }
            elsif ($arr[$i] eq 'NAME_2') { $assayBColIdx = $i; }
            elsif ($arr[$i] eq 'SIZE')   { $sizeColIdx = $i;   }
            elsif ($arr[$i] eq 'Manh')   { $manhColIdx = $i;   }
            elsif ($arr[$i] eq 'KL')     { $klColIdx = $i;     }
            elsif ($arr[$i] eq 'HE')     { $heColIdx = $i;     }
            elsif ($arr[$i] eq 'Chi2')   { $chi2ColIdx = $i;   }
        }
#print join(', ',($assayAColIdx, $assayBColIdx, $sizeColIdx, $manhColIdx, $klColIdx, $heColIdx, $chi2ColIdx))."\n";
    }
    else
    {
        close(IFH);
        warn("Failed to read header from $pairwiseDistFile\n");
        next;
    }
    my %unmappedAssays = ();
    while(<IFH>)
    {
#print $_;
        chomp;
        my @arr = split(/\t/);
        if (@arr > 0)
        {
            my $sampleA;
            if (exists $assay2sample{$arr[$assayAColIdx]})
            {
                $sampleA = $assay2sample{$arr[$assayAColIdx]};
            }
            elsif ($arr[$assayAColIdx] =~ /^Experimental\.(.+)/)
            {
                $sampleA = $assay2sample{$1};
            }

            if (!$sampleA)
            {
#                    if ($arr[$assayAColIdx] =~ /^[A-Z]{3}-\d+$/)
#                    {
#                        next; #should be a synthetic assay for ethnicity QC
#                    }
#                    else
                {
                    $unmappedAssays{$arr[$assayAColIdx]} = 1;
                }
            }

            my $sampleB;
            if (exists $assay2sample{$arr[$assayBColIdx]})
            {
                $sampleB = $assay2sample{$arr[$assayBColIdx]};
            }
            elsif ($arr[$assayBColIdx] =~ /^(Experimental\.)+(.+)/)
            {
                if (exists $assay2sample{$2})
                {
                    $sampleB = $assay2sample{$2};
                }
            }
            if (!$sampleB)
            {
#                    if ($arr[$assayBColIdx] =~ /^[A-Z]{3}-\d+$/)
#                    {
#                        next; #should be a synthetic assay for ethnicity QC
#                    }
#                    else
                {
                    $unmappedAssays{$arr[$assayBColIdx]} = 1;
                }
            }

            if (!$sampleA or !$sampleB)
            {
                next; #not safe to proceed for this pairwise distance ...  Warn for all unmapped later
            }


            #Looks like an assay pair with which we should be able to do something later...
            # Note HE for the pair
            if ($arr[$heColIdx] <= $heSameDiffThreshold)
            {
                push @putativeSameHE, $arr[$heColIdx];
                $putativeSameHEn++;
                $putativeSameHEcumm = $putativeSameHEcumm + $arr[$heColIdx];
            } else {
                push @putativeDiffHE, $arr[$heColIdx];
                $putativeDiffHEn++;
                $putativeDiffHEcumm = $putativeDiffHEcumm + $arr[$heColIdx];
            }
            push @allHE, $arr[$heColIdx];

            #NOTE: We only note details for same-sample assays in $sample2* variables!!!
            #the assay pairs labeled as "same sample"...
            if ($sampleA eq $sampleB)
            {
                #hash by sample(A) to arrays
                if (not exists $sample2assayAs{$sampleA})
                {
                    $sample2assayAs{$sampleA} = [];
                    $sample2assayBs{$sampleA} = [];
                    $sample2HEs{$sampleA} = [];
                }
                push @{$sample2assayAs{$sampleA}}, $arr[$assayAColIdx];
                push @{$sample2assayBs{$sampleA}}, $arr[$assayBColIdx];
                push @{$sample2HEs{$sampleA}}, $arr[$heColIdx];
                print "For sample $sampleA, added assay pair ($arr[$assayAColIdx] , $arr[$assayBColIdx])\n" if ($debug == 1);
            }

        }
    }
    close(IFH);

    open(OFH, '>'.$ofn) or die("Could not write $ofn\n");
    print OFH "sample\tassay\taction\treason\tdetails\n";
    if (keys %unmappedAssays > 0)
    {
        warn("Could not map the following assays to samples:\n'".join("\n",sort keys %unmappedAssays)."'\n");
        print OFH "*\t*\twarn\tThe following assays were not mapped to samples\tmissing_assays=".join(',',sort { lc($a) cmp lc($b) } keys %unmappedAssays),"\n";
    }

    my $putativeDistCount = 2;
    my $oneDistExplanation = '';
    my ($sameMean, $diffMean, $sameStddev, $diffStddev) = (0,0,0,0);
    if ($putativeSameHEn < 1)
    {
        $putativeDistCount = 1;
        $oneDistExplanation = 'All assay pairs seem too distant for there to be any "same sample" assays';
    }
    elsif ($putativeDiffHEn < 1)
    {
        $putativeDistCount = 1;
        $oneDistExplanation = 'All assay pairs seem too close for there to be any "not same sample" assays';
    }
    else
    {
        if ($putativeSameHEn == 1)
        {
            $sameMean = $putativeSameHEcumm;
            $sameStddev = $defaultSameStddev;
        }
        else
        {
            $sameMean = $putativeSameHEcumm / $putativeSameHEn;

            $sameStddev = 0;
            foreach my $val (@putativeSameHE)
            {
                $sameStddev = $sameStddev + ($val-$sameMean)**2;
            }
            $sameStddev = ($sameStddev/($putativeSameHEn-1))**0.5;
        }
        if ($putativeDiffHEn == 1)
        {
            $diffMean = $putativeDiffHEcumm;
            $diffStddev = $defaultDiffStddev;
        }
        else
        {
            $diffMean = $putativeDiffHEcumm / $putativeDiffHEn;

            $diffStddev = 0;
            foreach my $val (@putativeDiffHE)
            {
                $diffStddev = $diffStddev + ($val-$diffMean)**2;
            }
            $diffStddev = ($diffStddev/($putativeDiffHEn-1))**0.5;
        }

        my $biggerStddev = (($sameStddev > $diffStddev) ? $sameStddev : $diffStddev );
        if ($requiredStddevSeparation*$biggerStddev > abs($sameMean-$diffMean))
        {
            $putativeDistCount = 1; #if there are two distributions, they're apparently so smeared into one another as to be inseparable
            $oneDistExplanation = 'Did not find two distinct distributions';
        }
        elsif ($diffMean < $minDiffDistance)
        {
            $putativeDistCount = 1; #if there are two distributions, they're in stange places...
            $oneDistExplanation = 'The HE distance distribution for "different sample" assays had a lower than expected mean';
        }
        elsif ($sameMean > $maxSameDistance)
        {
            $putativeDistCount = 1; #if there are two distributions, they're in stange places...
            $oneDistExplanation = 'The HE distance distribution for "same sample" assays had a higher than expected mean';
        }
    }

    #We should have enough info to write the QC warnings file  :-)
    #print "Apparent distribution count: $putativeDistCount ($oneDistExplanation$putativeSameHEn, $sameMean, $sameStddev, $putativeDiffHEn, $diffMean, $diffStddev)\n";

#       Currently:
#          WARN iff two or more assays look too distant to correctly be assigned to the same sample
#            Note/subwarn the majority cluster (if there is one...); warn the rest

    if ($oneDistExplanation ne '')
    {
        print OFH "*\t*\twarn\t$oneDistExplanation\n";
    }

    #Reminder to self: Due to the implemented QC check, %sample2assayAs only has keys for samples with MORE THAN ONE assay
    #my $countOfSamplesWithMoreThanOneAssay = 0+(keys %sample2assayAs);
    foreach my $sampleId (keys %sample2uniqueId)
    {
        if (not exists $sample2assayAs{$sampleId})
        {
            print OFH "$sampleId\t*\tnote\tNo test.  Only the sameness of assays for a sample is tested but only one assay was found.\n";
        }
        else
        {
            my $clusterAssignmentsRef = formClusters($sample2assayAs{$sampleId}, $sample2assayBs{$sampleId}, $sample2HEs{$sampleId}, $putativeDistCount, $sameMean, $sameStddev, $diffMean, $diffStddev);

            my $assayCount = 0+(keys %$clusterAssignmentsRef);
#print "Assay Count for $sampleId: $assayCount\n";

            my $clusterCount = 0;
            my %cluster2assayArray = ();
            foreach my $assayId (sort keys %$clusterAssignmentsRef)
            {
                if (not exists $cluster2assayArray{$$clusterAssignmentsRef{$assayId}})
                {
                    $cluster2assayArray{$$clusterAssignmentsRef{$assayId}} = [];
                    $clusterCount++;
                }
                push @{$cluster2assayArray{$$clusterAssignmentsRef{$assayId}}}, $assayId;
            }

            if ($clusterCount > 1)
            {
                print OFH "$sampleId\t*\twarn\tFound $clusterCount cliques of assays\n";
            }
            my $requiredCountForMajority = int($assayCount/$clusterCount)+1;

            foreach my $clusterId (sort keys %cluster2assayArray)
            {
                my $clusterSize = 0+@{$cluster2assayArray{$clusterId}};
#print "    $clusterId (count: $clusterSize) - ".join('|',@{$cluster2assayArray{$clusterId}})."\n";
                if ($clusterCount == 1)
                {
                    print OFH $sampleId,"\t*\t",'note',"\t",'GOOD: All assays for the sample are similar',"\n";
#                        foreach my $assayId (@{$cluster2assayArray{$clusterId}})
#                        {
#                            print OFH $sampleId,"\t",$assayId,"\t",'note',"\t",'GOOD: All assays for the sample are similar',"\n";
#                        }
                }
                else
                {
                    if ($clusterSize>=$requiredCountForMajority)
                    {
                        foreach my $assayId (@{$cluster2assayArray{$clusterId}})
                        {
                            print OFH $sampleId,"\t",$assayId,"\t",'note',"\t","OK: Found $clusterCount cliques for the sample, but this assay is in the majority clique\n";
                        }
                    }
                    else
                    {
                        foreach my $assayId (@{$cluster2assayArray{$clusterId}})
                        {
                            print OFH $sampleId,"\t",$assayId,"\t",(($oneDistExplanation eq '')?'warn':'note'),"\t","WORRISOME: Found $clusterCount cliques for the sample, and this assay is in a minority clique\n";
                        }
                    }
                }
            }
        }
    }

    close(OFH);
}

