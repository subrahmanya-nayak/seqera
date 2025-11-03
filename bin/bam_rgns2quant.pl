#!/bin/env perl
#===============================================================================
#
#         FILE:  bam_rgns2quant.pl
#
#        USAGE:  ./bam_rgns2quant.pl
#
#  DESCRIPTION:  Generate a 'Quant' file reporting support for each of the
#  four possible nucleotides at a position. Insertions and deletions are
#  ignored except that their presence is mentioned in the warning and comment
#  fields.
#
#
#      OPTIONS:  ---
# REQUIREMENTS:  ---
#         BUGS:  ---
#        NOTES:  ---
#       AUTHOR:  John Calley
#      VERSION:  0.01
#      CREATED:  05/24/2011 01:47:32 PM EDT
#     REVISION:  ---
#     REVISION HISTORY:
#     0.020 John Calley 6/7/19
#        --When the base quality is missing, ignore it by artifically setting
#        base quality to 30. Previously we generated massive error messages
#        and messed uop results.
#     0.019 John Calley 10/17/18
#        --Added bash pipefail for better robustness.
#     0.018 John Calley and Steve Bray 5/8/15
#        --Fixed some misleading stuff in the usage information.
#     0.017 John Calley 5/7/15
#        --We had a (very) long standing bug in processing 'S' soft-clipped
#        reads that resulted in not counting some reads. Fixed this and
#        cleaned up the CIGAR string processing to hopefully be a lot easier
#        to follow and hence more likely to be correct.
#     0.016 John Calley 8/19/14
#        --Added -S to pass in samtools path.
#     0.015 John Calley 4/1/13
#        --minor doc changes
#        --Added -s option to add sample id to output.
#     0.014 John Calley 3/13/13
#        --Forked this off of count_var_reads (the 'deep dive' script) to take
#        advantage of several intrinsic advantages that would have been harder
#        to do in the old bam2quant script.
#           1) Uses samtools view rather than mpileup. Faster, allows looking
#           at read names and other read level information. Allows using other
#           than the default map quality for read filtering (like gsnap XQ).
#           2) Set up for efficient random access to specific genomic postions
#           whereas the old bam2quant script expected to march across the
#           entire genome.
#           3) Allows for true base quality filtering (mpileup doesn't quite
#           do this as naively expected).
#        Removed a lot of complexity that is needed for the deep dive but not
#        for much simpler quant files.
#        Added requirement ability to add reference base information from an
#        fai indexed fasta file (if not available in input).
#        --Still left in a fair amount of complexity that we might want to use
#        at some later time. Still gather results for different filters (even
#        though we currently only allow one). Still gather counts for both
#        strands separately even though we always add them together. Still
#        supporting multiple samples, though omit this from the results and
#        require that there only be one.
#        --Replaced the old (and inadequate) -w mechanism with better CIGAR
#        string based max_read_length mechanism and deleted -w.
#     0.13 John Calley 10/3/12
#        --I had documented that ebert reads were declared any time we had a
#        homo-polymer to the end of the (base quality checked) read. Actually
#        we were only looking toward the 3' end. Fixed this to look at both
#        ends.
#        --At the same time made another attempt to get the read_pos correct
#        for deletions. The fix below wasn't quite right. Now piggy-backing
#        directly on the ebert read code which has been pretty well validated.
#     0.12 John Calley 9/25/12
#        --Changed median read pos to max read pos. This seems to be more
#        useful for filtering.
#        --Adjusted read_pos for deletions. What matters is the length from
#        the end of the deletion to the end of the sequence (to the right) and
#        the beginning of the sequence to the beginning of the deletion (to the
#        left)
#     0.11 John Calley 8/23/12
#        --Fixed a problem in the read_pos accounting. This also led to
#        noticing that there has been a problem with identifying ebert reads
#        since (I think) the 4/24 change (they were always 0).
#     0.10 John Calley 8/22/12
#        --Realized that I had embedded an assumption of sanger quality scores
#          (base =33). Parameterized this and add -Q parameter to control this.
#        --Added a new column for the median read position and the number of
#          reads within 8bp of the end of a read.
#     0.09 John Calley 8/20/12
#        --Added 'N' CIGAR operation to enable use with RNASeq reads
#        --Need to look carefully at effects of -w. For now I am setting to
#        100_000 to be reasonably safe. I think this may not be necessary?
#        --Added
#     0.08 John Calley 4/24/12
#        --Bug in processing of deletions. Found as a result of Adam sanity
#        checking. I was assuming that different mutations would always differ
#        in their alt sequence. But deletions may differ not in their alt
#        sequence but in their ref sequence. This means that I was testing
#        only one of any set of deletions at the same location.
#     0.07 John Calley 3/21/12
#         --Fixed a problem that was causing us not to report secondary
#         filters when there were multiple classes of mutations at a single
#         location. I think this may have resulted in serious missed variants
#         when there were multiple variants types at a single location.
#     0.06 John Calley 2/8/12
#         --Fixed a problem where we were mis-typing variants because we were
#         using the current length of reference sequence (rlen) with the saved
#         reference and alt sequences.
#     0.05 John Calley 2/2/12
#         --Hacked this new version of the count_var_reads, deep_dive script
#         out of id_variants.pl and the old count_var_reads.pl. Really
#         probably ought to combine these functions into a single script...
#     0.04 John Calley 2/1/12
#         --Need to keep depth and ref_match counts separate by mut_class
#         otherwise we can end up with double counting.
#     0.03 John Calley 1/31/12
#         --We were reporting DEL and INS locations one after the standard location.
#         Fixed this.
#         --Fixed a very rare problem when there is no 'after_seq' to look at
#         for ebert read identification.
#     0.02 John Calley 1/30/12
#         --We were failing to quality trim before applying the ebert
#         criterion to inserts. Fixed this. Note that we were doing it right
#         for deletions already.
#         --Fixed a problem in recognizing INS ref matches.
#         --Switched picking which direction to look for ebert reads from the
#         shorter of the two (before and after) sequences to the one toward
#         the end of the read. Presumably this will almost always be the same
#         thing. Doing it this way is more correct if we have shorter read
#         lengths at some point and also allows us to only work with one of
#         the two strings for a small optimization.
#         --Fixed a precedence problem in calculating the ebert proportion.
#         --Removed -q since we were no longer using it.
#         --Changed SNP to SUB if length is > 1
#         --Added -p option.
#         --Fixed a bug, we were only grabbing the first inserted character
#         from an insert.
#         --Fixed a bug that resulted in undercounting MNVs that were very
#         close to previous SNP location. Since we allowed the SNP location to
#         grab the first part of the MNV we were ending up counting it as a
#         SNP and missing the following variant bases. Fixed this by requiring
#         that we find a change AT the location of the variant we are looking
#         for in order to count as non-reference.
#     0.01 John Calley 1/25/12
#         --Hacked out of deep dive count_var_reads.pl version .12 (from
#         12/16/11).
#         --Differences include:
#               Not reading Adam's master file
#               We no longer count a read as matching a variant if it
#               supports the variant but also has other differences. That is
#                 if a read supports a CC->TT change we no longer count it as
#                 supporting a C->T at either location.
#               We now require the reference sequence as a parameter so that
#                we can evaluate if we match it or not.
#                We now have max_mnv, which is the longest MNV that we will
#                find and requires us to have this much sequence around a
#                candidate change in order to score it. This needs to be a
#                parameter but is now just set as a constant.
#              New filter parameters that select variants to report on (as
#              opposed to reads to pay attention to)
#                 EB  Max proportion of indel support that is allowed to come
#                     from Ebert reads
#                 DP  Total number of reads required to support a variant
#                 MS  Required number of reads on the 'minor' (less common)
#                     strand.
#===============================================================================

use strict;
use warnings FATAL => 'all';

use Getopt::Std;
use List::Util qw(sum min max);

my $def_filt = 'BQ=20;MQ=20;NR=5';

my $flank_bp = 2;    #having some flanking sequence helps with double calling
                     #overlapping variants
my $base_quality_offset = 33;    #Sanger quality scores

our ($opt_o, $opt_s, $opt_r, $opt_F, $opt_p, $opt_Q, $opt_v, $opt_S);

my $usage = <<"END_USAGE";
$0 -o fn [-v] [-F filt]  [-m] -r fn [-Q #] -R fn m_fn bam_fn[s]
-o fn      --file to contain the report
-r fn      --File of locations to report on
             MUST be ordered by position within chr.
             File format is one of the following:
              Chr\tPos         #N will be used for reference
              Chr\tPos\tRef    #
              Chr\tPos\tIGNORE\tRef  #Must use -v to specify 'vcf' like input
             Additional columns are ignored.
             Header line, if any, must start with '#'.
             Must be ordered by position within chromosome. Positions is 1
             based (like VCF, SAM, and GFF, but unlike BED).
[-v]       --Reference base is in column 4 instead of column 3.
[-s]       --Add the sample ID (derived from input file name by removing '.bam')
             as first column of the results.
[-Q #]     --Number to be subtracted from ASCII base quality to yield numeric
             base quality. For sanger quality scores this is 33. For illumina
             this is 64. The default is $base_quality_offset.
             Note that according the the BAM standard this should always be
             33.
-F filt    --Report only on positions that meet the following criteria.
             --Read selection
               BQ=#    --use only reads with base quality at this position
                         >= #. Default = 0.
               MQ=#     --use only reads with mapping quality 
                         >= # Note: this uses the original mapq in cases where
                         the mapq has been changed because the read is thought
                         to be from an exogenous organism (usually human).
                         This only becomes relevant for MM=1.
                         That is, if the hm tag exists, this is the mapq used.
                         Default = 0.
               NR=#     --report only on positions with >=# reads
                         (meeting the other criteria). This is reads with a
                         base at this position, does not include reads that
                         span the region with (i.e., via a splice or
                         deletion).
              ----Below left in for the moment but probably not useful for
              this context
               ML=<lst> --Use the maximum of the indicated mapping quality
                         sources as the MQ for the cutoff. Possibilities are:
                            MQ    --conventional map quality
                            XQ    --Used by GSNAP to store the map quality
                                   independent of the number of matches.
                        Default is ML=MQ
                        For GSNAP alignments you MAY want to use ML=MQ,XQ (but
                        probably not since we don't want multiple alignments
                        affecting variant evaluation).
                        For consistency we probably ought to enable 'hm' here.
                        For the moment this is implemented via the separate MM 
                        tag. 
               MM=1    --Include mouse reads (reads with mm,me, and hm tags)
                         in the other counts. Normally these are only reported
                         in the mouse reads column.
                         Default = 0.
               Default is '-F "$def_filt"'
             NOTE: Currently there is no way to look at duplicate reads. These
             are silently ignored. We could look at them if we wanted to but I
             can't think of a reason that we might want to.
             NOTE: We currently do not consider soft-clipped bases, even if
             their base quality exceeds the threshold. It would be nice to fix
             this at some point.
             NOTE: Unlike the deep dive, currently only a single set of filter
             criteria are allowed.
[-S path]  --Path to be used to samtools. Default is current path.
bam_fn     --BAM filename or names. May be one or
             more (quoted) globs.


For every variant mentioned in the -r file:
   Identify all reads (meeting the filter criteria) that cover the variant
   position well enough to be scored report how many support each base
   the reference sequence, or support some other variant.
   Also report the total read depth (of reads that meet the reporting
   criteria).

END_USAGE

if (!getopts('o:r:F:Q:vsS:' or $#ARGV < 1)) {
    die "$usage\n\n Illegal arguments.\n";
}

if (!$opt_o or !$opt_r) {
    die "$usage\n-o and -r are required.\n";
}

if (defined $opt_Q) {
    $base_quality_offset = $opt_Q;
}

my $sam_bin = $opt_S|| 'samtools';

$opt_F ||= $def_filt;
if ($opt_F =~ m/,/) {
    die "$usage\nOnly a single filter set is currently allowed.\n";
}
my @filter_sets;
foreach my $filt_str (split(/,\s*/, $opt_F)) {
    my %filters = split(/[;=]/, $filt_str);
    $filters{full} = $filt_str;
    push @filter_sets, \%filters;
}

my %sample_info;

foreach my $bam_glob (@ARGV) {
    foreach my $bam_fn (glob($bam_glob)) {
        if (-s $bam_fn) {
            (my $id = $bam_fn) =~ s/^.*\/|\.bam$//g;
            $sample_info{$id}{bam} = $bam_fn;
        }
        else {
            warn "$bam_fn is missing or zero length. Skipped.\n";
        }
    }
}

open my $ofh, '>', $opt_o
  or die "Unable to open file $opt_o for writing ($!). Stopped";

my @titles;
if ($opt_s) {
    push @titles, '#Sample', 'Chrom';
}
else {
    push @titles, '#Chrom';
}
push @titles, 'Pos', 'Warnings', 'Depth', 'Alleles', 'RefBase',
  'AReads', 'GReads', 'TReads', 'CReads', 'Comments';

print {$ofh} join("\t", @titles), "\n";

#It turns out that the samtools view calls are by far the most time consuming
#parts of this process. We are much better off batching up a set of variants
#that are near each other and getting the alignments for all of them at once.
#We do this by including a new variant if it is within $keep_distance of the
#current variant but if the total requested region is less than $max_length
my $keep_distance = 10_000;
my $max_length    = 50_000;

#I have done no experimentation as to optimal values for the above two
#parameters.

my $DEBUG = 0;

my $cur_chr;
my ($range_start, $range_end);
my %range_vars;
my $num_vars = 0;

#We need to save the position that caused us to stop building the current
#range. It will be the start of the next range.
my ($save_chr, $save_pos, $save_ref);
open my $fh, '<', $opt_r
  or die "Unable to open file $opt_r for reading ($!). Stopped";
RANGE:
while (my $line = <$fh>) {
    my $do_analysis = 0;
    chomp $line;
    next if ($line =~ m/^#/);
    my ($chr, $pos, $ref);
    if ($opt_v) {
        ($chr, $pos, undef, $ref) = split(/\t/, $line);
    }
    else {
        ($chr, $pos, $ref) = split(/\t/, $line);
    }
    $ref ||= 'N';

    my $rlen = length($ref);
    if (defined $save_chr) {
        $cur_chr = $save_chr;
        ($range_start, $range_end) = ($save_pos, $save_pos);
        $range_vars{$save_chr}{$save_pos}{ref_base} = $save_ref;
        $num_vars++;
        undef $save_chr;
        undef $save_pos;
        undef $save_ref;
    }
    if (!defined $cur_chr) {
        $cur_chr = $chr;
    }
    if (!defined $range_start) {
        ($range_start, $range_end) = ($pos, $pos);
    }
    if (   ($chr ne $cur_chr)
        or ($pos - $range_end > $keep_distance)
        or ($pos - $range_start > $max_length))
    {

        #We've finished gathering a cluster of variant positions,
        #save the new position for processing as part of the next batch
        #and do the analysis of this batch.
        $save_chr    = $chr;
        $save_pos    = $pos;
        $save_ref    = $ref;
        $do_analysis = 1;
    }
    else {

        #Just add to the existing range
        if ($pos < $range_end) {
            die "Initial positions must be in order:\n"
              . "$chr:$pos precedes $range_end. Stopped";
        }
        $range_end = $pos;
        $range_vars{$chr}{$pos}{ref_base} = $ref;
    }

    if ($do_analysis or eof($fh)) {
        if ($DEBUG) {
            warn "Starting batch $cur_chr:$range_start-$range_end $num_vars "
              . "variant positions\n";
        }
        analyze_batch($cur_chr, $range_start, $range_end, \%range_vars, $ofh);
        undef $range_start;
        undef $range_end;
        undef $cur_chr;
        %range_vars = ();
        $num_vars   = 0;
    }
}

sub analyze_batch {
    my ($chr, $start, $end, $var_href, $ofh) = @_;

    #make sure we have our flank_bp on both ends
    $start -= $flank_bp;
    $end += $flank_bp + 1;

    #    $DEBUG = 0;

    #For each BAM and filter set, fetch all reads from the indicated range and
    #generate the required counts
    foreach my $sample (keys %sample_info) {
        my $bam_fn   = $sample_info{$sample}{bam};
        my $filt_num = 0;
        foreach my $filters (@filter_sets) {
            my ($min_base_q, $min_map_q, $use_mouse, $use_xq) = (0, 0, 0, 0);
            if (defined $filters->{BQ}) {
                $min_base_q = $filters->{BQ};
            }
            if (defined $filters->{MQ}) {
                $min_map_q = $filters->{MQ};
            }
            if (defined $filters->{MM}) {
                $use_mouse = $filters->{MM};
            }
            if (defined $filters->{ML}) {
                if ($filters =~ m/XQ/) {
                    $use_xq = 1;
                }
            }

            #grab the reads in the region according to the indicated
            #set of filtering parameters. Store the appropriate counts in
            #$var_href indexed by $sample and $filt_num.
            warn "Calling ID for $sample $filters->{full} $chr:$start-$end\n"
              if ($DEBUG);

            count_variant_reads(
                $chr,       $start,     $end,    $min_base_q,
                $min_map_q, $use_mouse, $use_xq, $var_href,
                $filt_num,  $sample,    $bam_fn
            );
            $filt_num++;
        }
    }

    #print out the read counts
    foreach my $pos (sort { $a <=> $b } keys %{ $var_href->{$chr} }) {
        my $r = $var_href->{$chr}{$pos}{counts};
        my $ref_base = $var_href->{$chr}{$pos}{ref_base} || 'N';
        foreach my $sample (keys %sample_info) {
            my @basic_out;
            if ($opt_s) {
                push @basic_out, $sample, $chr, $pos;
            }
            else {
                push @basic_out, $chr, $pos;
            }
            my $filt_num = 0;
            foreach my $filters (@filter_sets) {
                my $min_read_depth = 0;
                if (defined $filters->{NR}) {
                    $min_read_depth = $filters->{NR};
                }
                my $t    = $r->{$sample}{$filt_num};
                my $acnt = ($t->{f_match}{A} || 0) + ($t->{r_match}{A} || 0);
                my $tcnt = ($t->{f_match}{T} || 0) + ($t->{r_match}{T} || 0);
                my $gcnt = ($t->{f_match}{G} || 0) + ($t->{r_match}{G} || 0);
                my $ccnt = ($t->{f_match}{C} || 0) + ($t->{r_match}{C} || 0);
                my $al_cnt =
                  ($acnt != 0) + ($tcnt != 0) + ($gcnt != 0) + ($ccnt != 0);
                my $depth    = ($t->{f_depth} || 0) + ($t->{r_depth} || 0);
                my $warn     = '';
                my @comments = ();

                if ($t->{f_match}{INS} || $t->{r_match}{INS}) {
                    $warn = 'indel';
                    push @comments,
                      'INS('
                      . (
                        ($t->{f_match}{INS} || 0) + ($t->{r_match}{INS} || 0))
                      . ')';
                }

                if ($t->{f_match}{DEL} || $t->{r_match}{DEL}) {
                    $warn = 'indel';
                    push @comments,
                      'DEL('
                      . (
                        ($t->{f_match}{DEL} || 0) + ($t->{r_match}{DEL} || 0))
                      . ')';
                }
                if ($t->{f_match}{SPLICE} || $t->{r_match}{SPLICE}) {
                    push @comments,
                      'SPLICE('
                      . (($t->{f_match}{SPLICE} || 0) +
                          ($t->{r_match}{SPLICE} || 0))
                      . ')';
                }
                if ($acnt + $gcnt + $tcnt + $ccnt >= $min_read_depth) {
                    print {$ofh} join("\t",
                        @basic_out, $warn, $depth, $al_cnt, $ref_base, $acnt,
                        $gcnt, $tcnt, $ccnt, join(';', @comments)),
                      "\n";
                }
                $filt_num++;
            }
        }
    }
}

sub count_variant_reads {
    my (
        $chr,       $start,     $end,    $min_base_q,
        $min_map_q, $use_mouse, $use_xq, $var_href,
        $filt,      $sample,    $bam_fn
    ) = @_;

    #
    #We have two issues we need to deal with in looking at these reads.
    #  1) We will get a lot of reads that are not relevant to any of our
    #  variant positions, so we need to discard these quickly and move on.

    my @all_pos = sort { $a <=> $b } keys %{ $var_href->{$chr} };

    #I used to think that I needed to set my range to a read length before
    #the position of interest in order to be sure that I would get all
    #relevant reads. I believe that samtools view does the right thing with
    #this and automatically returns all reads that overlap with the position
    #of interest. We still need to account for indel_slop, however.
    my $indel_slop = 1;    ####Probably don't need indelslop for quant??
    $start = max(1, $start - $indel_slop);
    $end = $end + $indel_slop;

    #0x4 filters out unmapped
    #0x400 filters out duplicate reads
    #0x404 filters out both
    #NOTE: Once we have the possibility of filtering based on the 'original'
    #mapq rather than the one in the bam file (which happens for mouse reads
    #and gsnap XQ) we can no longer filter as part of the samtools view call.
    #when we substitute in the hm (original mapq tag
    my $cmd = "$sam_bin view -F 0x404 -q 0 $bam_fn $chr:$start-$end";
    $cmd = "/bin/bash -c \"set -o pipefail;$cmd\"";

    #    warn "File is $bam_fn $chr:$start-$end\n";
    open my $fh, "$cmd|"
      or die "Unable to open pipe from $cmd ($!). Stopped";

    my $skipped_reads     = 0;
    my $checked_reads     = 0;
    my $overlap_var_reads = 0;
  READ:
    while (my $line = <$fh>) {
        my (
            $qname, $flag, $chr_in, $seq_start, $mapq, $cigar,
            $rnxt,  $pnxt, $tlen,   $seq,       $qual
        ) = split(/\t/, $line);
        my $is_mouse = 0;
        if ($line =~ m/\thm:i:(\d+)/) {
            my $human_mapq = $1;
            $is_mouse = 1;
            if ($use_mouse) {
                $mapq = $human_mapq;
            }
        }
        if ($use_xq and $line =~ m/\tXQ:i:(\d+)/) {
            $mapq = max($mapq, $1);
        }

        #Define an 'effective max read length' which is simpy the sum of all
        #the numbers in the CIGAR string.
        my $max_read_length = sum($cigar =~ m/(\d+)/g);

        #warn "For cigar $cigar len is $max_read_length\n";
        next READ if ($mapq < $min_map_q);
        while (@all_pos and $seq_start > $all_pos[0]) {

            #We're past reads that could impact this variant, move on to
            #the next variant position
            shift @all_pos;

            #We may be finished with the variants of interest
            last READ if (!@all_pos);
        }
        if (@all_pos and $seq_start + $max_read_length < $all_pos[0]) {

       #This read is too early to be relevant for one of the positions we care
       #about. Skip it.
            $skipped_reads++;
            next READ;
        }

        #Evaluate the read's potential impact on any overlapped variant
        #positions
        $checked_reads++;
        my $reverse_read = ($flag & 0x10 ? 1 : 0);

        my $i = 0;
      POSITION:
        while ( defined $all_pos[$i]
            and $all_pos[$i] >= $seq_start
            and $all_pos[$i] <= $seq_start + $max_read_length)
        {

            my $match =
              eval_one_read($qname, $all_pos[$i], $seq_start, $cigar, $seq,
                $qual, $reverse_read, $min_base_q);

            if ($DEBUG) {
                warn "is_mouse=$is_mouse reverse_read=$reverse_read\n";
            }
            if ($match and ($use_mouse or !$is_mouse)) {
                warn "Recording match $match\n" if ($DEBUG);
                if ($reverse_read) {
                    $var_href->{$chr}{ $all_pos[$i] }{counts}{$sample}{$filt}
                      {r_depth}++;
                    $var_href->{$chr}{ $all_pos[$i] }{counts}{$sample}{$filt}
                      {r_match}{$match}++;
                }
                else {
                    $var_href->{$chr}{ $all_pos[$i] }{counts}{$sample}{$filt}
                      {f_depth}++;
                    $var_href->{$chr}{ $all_pos[$i] }{counts}{$sample}{$filt}
                      {f_match}{$match}++;
                }
            }

            $i++;
        }
    }
    if ($DEBUG) {
        warn "Evaluated matches for $sample $chr:$start-$end Filter:$filt\n"
          . "  Skipped Reads: $skipped_reads\n"
          . "  Checked Reads: $checked_reads\n";
    }
}

sub eval_one_read {
    my ($q, $var_pos, $genomic_pos, $cigar, $seq, $qual, $reverse, $min_base_q,)
      = @_;

    my @cig_ops;
    my $seq_start = 0;
    my $match;

    warn "eval_one_read q=$q var_pos=$var_pos\n" if ($DEBUG);

    #We set $match to the identity of base at the indicated position (if any)
    #If the indicated position an insertion, deletion, or splice over in the
    #read we also report this. If the read does not cover the indicated
    #position (due to clipping) we return undef.
    while ($cigar =~ m/(\d+)([MIDNSHP=X])/g) {
        my ($len, $op) = ($1, $2);
        warn "$op  $len $genomic_pos\n" if ($DEBUG);
        if ($op eq 'S') {
            #sequence contains these bases but the alignment starts after
            #them.
            $seq_start += $len;
        }
        elsif ($op eq 'H') {

            #sequence does not contain these, so alignment starts at
            #sequence start. Do nothing
        }
        elsif ($op eq 'N') {
            if ($genomic_pos + $len > $var_pos)
            {
                $match = 'SPLICE';
                warn "Position of interest is spliced over\n" if ($DEBUG);
                last;    #position of interest is spliced over in this read
            }

            #This is a (probably large) intron. We just need to skip it.
            $genomic_pos += $len;
        }
        elsif ($op eq 'M' or $op eq '=' or $op eq 'X') {

            #Old cigar is always M, new cigar allows match or mismatch
            if ($genomic_pos + $len >= $var_pos)
            {
                my $read_var_pos = ($var_pos - $genomic_pos) + $seq_start;
                $match = substr($seq, $read_var_pos, 1);
                warn "In match: $match cp=$genomic_pos vp=$var_pos "
                  . "seq_pos=$seq_start\n" if ($DEBUG);
                my $match_qual;
                if ($qual eq '*') {
                    #No quality scores provided, artificially set to quality
                    #of 30
                    $match_qual = '?';
                } else {
                    $match_qual = substr($qual, $read_var_pos, 1);
                }

                #We enforce the base quality requirements for all matches
                if (ord($match_qual) - $base_quality_offset < $min_base_q) {
                    warn "Low quality skip.\n" if ($DEBUG);
                    undef $match;
                }
                last;
            }
            else {
                $genomic_pos += $len;
                $seq_start   += $len;
            }
        }
        elsif ($op eq 'I') {
            if ($genomic_pos == $var_pos + 1) {
                $match = 'INS';
                last;    #position of interest is an insertion in this read
            }

            #we'll need to skip past this insert to grab comparison base
            $seq_start += $len;
        }
        elsif ($op eq 'D') {
            if ($genomic_pos + $len >= $var_pos)
            {
                $match = 'DEL';
                last;    #position of interest is deleted in this read
            }
            $genomic_pos += $len;
        }
    }
    return $match;
}

close $ofh;

exit;

