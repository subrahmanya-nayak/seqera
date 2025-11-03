#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  combine_aln_stats.pl
#
#        USAGE:  ./combine_aln_stats.pl 
#
#  DESCRIPTION:  
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  06/26/12 17:20:54 EDT
#     REVISION:  ---
#     REVISION HISTORY:
# 0.10 John Calley 11/4/2022
#   --Added looking for stats in processed_fq as well as trimmed_fq and
#   aligned_bam
# 0.09 John Calley 10/13/2020
#   --Fixed minor typos in comments that were annoying me.
# 0.08 John Calley 9/4/2020
#   --The DNANexus based pipeline changed the bam.stats file format. Adapted
#   this script to be able to read either format.
# 0.07 John Calley 8/29/2018
#   --Significantly changed to allow for stats optionally being in trimmed_fq
#   that trump some of the stats in aligned_bam (if we're doing the trimming
#   before alignment). This has been tested for SE projects, minimally tested
#   for simple PE projects and not at all for xenograft. Should work...
# 0.06 John Calley 6/17/2016
#    --Removed some outdated comments.
# 0.05 John Calley 9/11/2015
#    --Added a plain 'combined_aln_stats.txt' result file for xenograft
#    projects that is primary organism focussed and gives reads mapped to each
#    organism and overall percentages. NOTE: Currently reading '.real_stats'
#    directory which is NOT automatically produced. Need to fix this.
# 0.04 John Calley 5/21/2014
#    --Modified to account for a proliferation of *aligned_bam directories in
#    xenograft analyses, not all of which have stats files.
# 0.03 John Calley 5/2/2014
#    --If it finds multiple aligned_bam directories it will now produce
#    multiple results files.
# 0.02 John Calley 2/25/2014
#    --added creation of output dn if missing.
#===============================================================================

use strict;
use warnings FATAL => 'all';
use Tie::IxHash;
use File::Path qw(make_path);

my $res_dn = shift;

my $odn = "$res_dn/alignment_QC";
if (!-e $odn) {
    make_path($odn);
}
my %all_stats_keys;
my %stats;
foreach my $aln_dn (glob("$res_dn/*aligned_bam")) {
    my $prefix = '';
    if ($aln_dn =~ m/([^\/]+_)aligned_bam/) {
        $prefix = $1;
    }
    foreach my $fn (glob("$aln_dn/*.stats")) {
       open my $fh, '<', $fn
           or die "Unable to open file $fn for reading ($!). Stopped";
       my $line = <$fh>;
       $line =~ s/\R$//;
       (my $id = $fn) =~ s/^.*\/|.stats$//g;
       my @sp = ($line =~ m/\s*([^:]+):\s+([0-9.]+)/g);
       my $found_stats = 0;
       while (@sp) {
           my $key = shift @sp;
           my $value = shift @sp;
           $all_stats_keys{$key} = 1;
           $found_stats = 1;
           $stats{$prefix}{$id}{$key} = $value;
       }
       #At DNANexus the pipeline is producing a different format for the stats
       #file. First line is titles, second line is values. If we don't have
       #any data, perhaps that's what's going on.
       if (!$found_stats) {
           my @titles = split(/\t/, $line);
           my $data_line = <$fh>;
           $data_line =~ s/\R$//;
           my @sp = split(/\t/, $data_line);
           #Ignore the Sample column in this format
           foreach my $i (1..$#titles) {
               $stats{$prefix}{$id}{$titles[$i]} = $sp[$i];
               $all_stats_keys{$titles[$i]} = 1;
           }
       }
       close $fh;

    }
}

#If we have one or more trimmed_fq directories the entries in the stats files
#here should supercede those in the bam files. That is, if we did the trimming
#before alignment, the trimming stats have the correct values for
#Singles/PairsIn and Discarded, but we want the Singles/Pairs Aligned numbers
#from the bam file stats. We also need to re-calculate the NotDiscarded and
#Mapped percentages.
my $have_trim_stats = 0;
foreach my $trim_dn (glob("$res_dn/*trimmed_fq"), glob("$res_dn/*processed_fq")) {
    my $prefix = '';
    if ($trim_dn =~ m/([^\/]+_)trimmed_fq/) {
        $prefix = $1;
    }
    foreach my $fn (glob("$trim_dn/*.stats")) {
       $have_trim_stats = 1;
       open my $fh, '<', $fn
           or die "Unable to open file $fn for reading ($!). Stopped";
       my $line = <$fh>;
       chomp $line;
       close $fh;
       (my $id = $fn) =~ s/^.*\/|.stats$//g;
       my @sp = ($line =~ m/\s*([^:]+):\s+([0-9.]+)/g);
       while (@sp) {
           my $key = shift @sp;
           my $value = shift @sp;
           $all_stats_keys{$key} = 1;
           $stats{$prefix}{$id}{$key} = $value;
       }
    }
}

#If we have both trimmed_fq stats and aligned_bam stats we need to recalculate
#the Pct items.
if ($have_trim_stats) {
    foreach my $pref (keys %stats) {
        foreach my $asy (keys %{$stats{$pref}}) {
            my $r = $stats{$pref}{$asy};
            my $total_singles = $r->{SinglesIn} || 0;
            if (defined $r->{SinglesNotDiscardedPct}) {
                my $discarded = $r->{SinglesDiscarded};
                $r->{SinglesNotDiscardedPct} 
                        = sprintf('%.2f', 100 * ($total_singles - $discarded)/$total_singles);
            }
            if (defined $r->{SinglesMappedPct}) {
                my $aligned = $r->{SinglesAligned};
                $r->{SinglesMappedPct} 
                        = sprintf('%.2f', 100 * $aligned/$total_singles);
            }
            my $total_pairs = $r->{PairsIn} || 0;
            if (defined $r->{PairsMappedPct}) {
                my $aligned = $r->{PairsAligned};
                $r->{PairsMappedPct} 
                        = sprintf('%.2f', 100 * $aligned/$total_pairs);
            }
            if (defined $r->{FragmentsNotDiscardedPct}) {
                my $discarded = $r->{SinglesDiscarded} + $r->{PairsDiscarded};
                $r->{FragmentsNotDiscardedPct} 
                        = sprintf('%.2f', 100 * ($total_pairs - $discarded)/$total_pairs);
            }
            if (defined $r->{FragmentsMappedPct}) {
                my $aligned = $r->{PairsAligned} + $r->{SinglesAligned};
                $r->{FragmentsMappedPct} 
                        = sprintf('%.2f', 100 * $aligned/$total_pairs);
            }
        }
    }
}

my %sort_orders = (
    PairsIn        => 0,
    PairsDiscarded => 5,
    PairsAligned   => 10,
    PairsMappedPct => 15,
    SinglesIn        => 17,
    SinglesDiscarded => 20,
    SinglesAligned   => 25,
    SinglesNotDiscardedPct => 27,
    FragmentsNotDiscardedPct => 30,
    SinglesMappedPct => 33,
    FragmentsMappedPct => 35,
);

my @ordered_keys = sort {$sort_orders{$a}<=>$sort_orders{$b}} keys %all_stats_keys;
foreach my $pref (keys %stats) {
    my $ofn = "$odn/${pref}combined_aln_stats.txt";
    open my $ofh, '>', $ofn
        or die "Unable to open file $ofn for writing ($!). Stopped";
    print {$ofh} join("\t", 'Sample', @ordered_keys), "\n";
    foreach my $asy (keys %{$stats{$pref}}) {
        my $r = $stats{$pref}{$asy};
        print {$ofh} join("\t", $asy, map {$r->{$_}||0} @ordered_keys), "\n";
    }
}

#Now, if we have an organism_separation directory, gather up the xenograft
#stats and the unmapped stats.
#Whichever organism corresponds to a '<org>_aligned_bam' directory is the
#secondary organism (usually mouse). The primary organism (usually human) has
#no prefix for its aligned_bam directory.
my %info;
my $xeno_dn = "$res_dn/organism_separation";
if (-d $xeno_dn) {
    my %all_orgs;
    my ($primary_org, $secondary_org);
    foreach my $org_dn (glob("$xeno_dn/*")) {
        if ($org_dn !~ m/unmapped$/) {
            #Deal with primary/secondary org removal stats
            (my $org = $org_dn) =~ s/.*\///;
            if (-d "$res_dn/${org}_aligned_bam") {
                $secondary_org = $org;
            } else {
                $primary_org = $org;
            }
            $all_orgs{$org} = 1;
            foreach my $stat_fn (glob("$org_dn/*/real_stats.txt")) {
                (my $smpl = $stat_fn) =~ s/\Q$org_dn\E\/|\/real_stats.txt$//g;
                open my $fh, '<', $stat_fn
                    or die "Unable to open file $stat_fn for reading ($!). Stopped";
                while (my $line = <$fh>) {
                    chomp $line;
                    my ($class, $cnt) = split(/\t/, $line);
                    #For now at least, I'm going to ignore the op (the name of
                    #the test which decided whether to keep or discard).
                    $info{$smpl}{xeno}{$org}{$class} += $cnt;
                }
                close $fh;
            }
        } else {
            #unmapped stats
            foreach my $stat_fn (glob("$org_dn/*.stats.txt")) {
                (my $smpl = $stat_fn) =~ s/\Q$org_dn\E\/|\.stats.txt$//g;
                open my $fh, '<', $stat_fn
                    or die "Unable to open file $stat_fn for reading ($!). Stopped";
                while (my $line = <$fh>) {
                    chomp $line;
                    my ($class, $cnt) = split(/\t/, $line);
                    $info{$smpl}{xeno_unmapped}{$class} = $cnt;
                }
                close $fh;
            }
        }
    }

    #Now we should have two raw combined_aln stats files that were created in
    #the non-xenograft section. Read these and combine the results with what
    #we have.
    my @out_titles;
    #keep track of total reads mapped for each organism
    # this is 2 * PairsAligned + SinglesAligned - ReadsUnclearOrigin - ReadsDeletedAs<other_org>
    my %total_native_mapped_reads;
    foreach my $raw_fn (glob("$odn/raw_*_combined_aln_stats.txt")) {
        (my $org = $raw_fn) =~ s/\Q$odn\E\/raw_|_combined_aln_stats.txt$//g;
        open my $fh, '<', $raw_fn
            or die "Unable to open file $raw_fn for reading ($!). Stopped";
        my $title_str = <$fh>;
        chomp $title_str;
        my @titles = split(/\t/, $title_str);
        if (!@out_titles) {
            @out_titles = @titles;
        }
        shift @titles;
        while (my $line = <$fh>) {
            chomp $line;
            my ($smpl, @data) = split(/\t/, $line);
            $info{$smpl}{raw}{$org} = \@data;
        }
        close $fh;
    }

    #Now generate two reports. One for each organism.

    foreach my $org (keys %all_orgs) {
        my $other_org;
        foreach my $an_org (keys %all_orgs) {
            if ($an_org ne $org) {
                $other_org = $an_org;
            }
        }
        my $ofn = "$odn/${org}_combined_aln_stats.txt";
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing ($!). Stopped";

        my @titles = @out_titles;
        foreach my $i (1..$#titles) {
            $titles[$i] = 'Original'.$titles[$i];
        }
        push @titles, "ReadsDeletedAs\u$other_org",
                      "ReadsUnclearOrigin",
                      "ReadsCompletelyUnmapped";
        print {$ofh} join("\t", @titles), "\n";
        foreach my $smpl (keys %info)  {
            my @out = ($smpl);
            push @out, @{$info{$smpl}{raw}{$org}};
            push @out, $info{$smpl}{xeno}{$org}{non_native};
            push @out, $info{$smpl}{xeno}{$org}{unclear};
            $total_native_mapped_reads{$org}{$smpl} = $info{$smpl}{xeno}{$org}{native};
            push @out, $info{$smpl}{xeno_unmapped}{unmapped};
            print {$ofh} join("\t", @out), "\n";
        }
        close $ofh;
    }

    #Finally, generate a primary organism focussed combined_aln_stats.txt file
    #that contains composite information (and looks as much like the
    #non-xenograft version as possible)
        my $ofn = "$odn/combined_aln_stats.txt";
        open my $ofh, '>', $ofn
            or die "Unable to open file $ofn for writing ($!). Stopped";

        my @titles = @out_titles;
        push @titles, "ReadsDeletedAs\u${secondary_org}",
                      "ReadsUnclearOrigin",
                      "ReadsCompletelyUnmapped",
                      "ReadsMapped\u${primary_org}",
                      "ReadsMapped\u${secondary_org}",
                      "ReadsMapped\u${primary_org}Pct",
                      "ReadsMapped\u${secondary_org}Pct";
        print {$ofh} join("\t", @titles), "\n";
        foreach my $smpl (keys %info)  {
            my @out = ($smpl);
            push @out, @{$info{$smpl}{raw}{$primary_org}};
            push @out, $info{$smpl}{xeno}{$primary_org}{non_native};
            push @out, $info{$smpl}{xeno}{$primary_org}{unclear};
            push @out, $info{$smpl}{xeno_unmapped}{unmapped};
            my $total =  $total_native_mapped_reads{$primary_org}{$smpl}
                      +  $total_native_mapped_reads{$secondary_org}{$smpl};
            push @out, $total_native_mapped_reads{$primary_org}{$smpl};
            push @out, $total_native_mapped_reads{$secondary_org}{$smpl};
            my $p_pct = sprintf('%.2f', 100 * $total_native_mapped_reads{$primary_org}{$smpl}/$total);
            push @out, $p_pct;
            my $s_pct = sprintf('%.2f', 100 * $total_native_mapped_reads{$secondary_org}{$smpl}/$total);
            push @out, $s_pct;
            print {$ofh} join("\t", @out), "\n";
        }
        close $ofh;
}


