#!/usr/bin/env perl
#===============================================================================
#
#         FILE:  generate_sex_warn.pl
#
#        USAGE:  ./generate_sex_warn.pl
#
#  DESCRIPTION:
#       Generate QC_Note_Warn warnings and exclusions for
#           meta_data derived sex vs inferred sex.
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
#     0.08 John Calley 1/21/2022
#       --Fixed some warnings in the absence of metadata.
#     0.07 John Calley 10/12/2020
#      --Added TSO_500 to the not_projects list
#     0.06 John Calley 1/23/2019
#       --Removed dependence on sample2qfn as this is Exome/RNASeq specific
#       and we also need to support DNA_chip which does not have this.
#       We were using this as a way to identify targetted RNA/DNA projects
#       since, at least with newer RNASeq projects we do not attempt to create
#       hapmap_quant files for targetted projects. We still need to do this.
#       The sample.detected_genes meta_data parameter is another way to get at
#       this. At the moment, it's only defined for RNASeq. Long term we'd like
#       to define it for DNASeq as well. For the moment, I will use
#       sample.detected genes and we'll just fail on targetted DNA. We don't
#       have too many of these at the moment...
#       --Added a Hail Mary attempt to create fingerprints from BAMs if vcf
#       and quant are not available.
#     0.05 John Calley 12/12/2018
#       --I was looking for sample2qfn in the wrong place. Fixed.
#     0.04 John Calley 12/7/2018
#       --Absence of hapmap_quant likely means that this is a small
#       amplicon/capture project so this doesn't make sense. Need a better way
#       to capture this but for now we report this as a benign reason not to
#       run.
#       --Absence of meta data is also a benign reason not to run
#     0.03 John Calley 12/6/2018
#       --Fixed some typos
#     0.02 John Calley 11/27/2018
#       --Added this header section and 'john-ized' the script significantly
#       --Adapted to the new qc_note_warn standards.
#===============================================================================
use strict;
use warnings FATAL => 'all';

use Getopt::Std;
use Cwd qw(abs_path);
use FindBin;

use lib "$FindBin::Bin/../../lib";
use projects qw(get_project_type);

use lib $FindBin::Bin;
use qc_warn_util qw(initial_processing newer_inputs output_writable);

#Not really sure how big this needs to be and of course it really depends on
#what the genes are. 1000 seems reasonable. We only require at least one
#sample to exceed this. I tried a 1000 example and got all 'A's (no data).
#Upping to 2000.
my $min_detected_genes = 2000;

my %genome2FP = (
    human_37 => {
        X => "chrX-het-fingerprint-b37.txt",
        Y => "chrY-fingerprint_b37.txt",
    },
    human_38 => {
        X => "chrX-het-fingerprint-b38.txt",
        Y => "chrY-fingerprint_b38.txt",
    },
);

#We actually can only do this for Human projects at the moment, but we can't
#report this kind of limitation via -p
my @not_project_types = qw(RepSeq RiboProfiling miRSeq TSO_500);

our ($opt_v, $opt_t, $opt_f, $opt_p, $opt_g);
my $usage = <<"END_USAGE";
$0 [-t] [-f] [-v] [-p] [-g gn] <results_dir>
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
[-g gn]  --Override the automatically detemined genome with this one. Appropriate particularly 
           for older projects where the automatic determination doesn't work.
               Legal values are: human_37 or human_38

<results_dir> A valid genomic results directory.

Default behavior is to 'do the right thing'. Update if possible and
appropriate. Do nothing if there is nothing to be done. Fail if it appears
that an update is needed and appropriate but it cannot be accomplished for
some reason.
END_USAGE

if (!getopts('vtfpg:')) {
    die $usage, "\n";
}
if ($opt_p) {
    print join(' ', @not_project_types), "\n";
    exit;
}
elsif ($#ARGV != 0) {
    die "$usage\n";
}

my $rdn = abs_path(shift);

my $odn         = "$rdn/meta_data";
my $metadata_fn = "$odn/meta_data.txt";
my $ofn         = "$odn/QC_sex_results.txt";
#required input files. Others are more complicated so we don't use the
#standard initial_processing file to deal with them.
my @input_fns   = ($metadata_fn);

my $sex_inf_fn = "$rdn/expression_qc/sex/sample_level_sex_inference.txt";
my $chrX_fp_fn =
  "$rdn/expression_qc/fingerprint/sample2chrXHetFingerprint.txt";
my $chrY_fp_fn = "$rdn/expression_qc/fingerprint/sample2chrYFingerprint.txt";
my $quant_fn    = "$rdn/hapmap_quant/sample2qfn.txt";
my $s2bam_fn    = "$rdn/sample2bam.txt";

my %a2s;
my %s2m;
my ($status, $benign) =
  initial_processing($rdn, \@not_project_types, \@input_fns, $ofn,
    $opt_v, \%a2s, \%s2m, undef, [ 'Human', 'PDX' ]);

my ($run_x_fp, $run_y_fp, $run_inference, $run_qc) = (0, 0, 0, 0);
##NOTE: There are some cases I am not checking for.
#   --We've changed the exclude status of an assay and therefore we need to rerun everything.
#   --We re-did the variant calling (VCF/DNA_Chip) or regenerated BAM or
#     hapmap files
#These cases should be rare but need to be recognized by hand and a force (-f) run generated.

#Initial processing only evaluated things with respect to the final meta data
#and the final sex qc_note_warn file.
#
#It may say UpToDate but the chrX or chrY fingerprints do not exist or are
#newer than the sex_inference or qc_note_warn or the meta_data files, If so,
#we will need to regenerate the inferred sex and then regenerate the
#QC_note_warn file.
#If the chrX or chrX fingerpring files are missing
#generateSampleLevelSexInferenceFile.pl will make heroic efforts to generate
#them based on: hapmap_quant, BAMs, VCF, or RPM, so we'll just let it try.
if (   $status =~ /^Runnable/
    or $status =~ m/^UpToDate/
    or $status =~ m/NotRunnable\tMissingInputFiles/)
{
    #If we're missing meta data there is no point in running.
    #Other lacks we may be able to deal with.
    my $no_override = 0;
    if ($status =~ m/MissingInput.*meta_data.txt/) {
        $benign = 1;
        $no_override = 1;
    }
    elsif ($opt_f or !-s $chrX_fp_fn) {
        $run_x_fp = 1;
        $status   = 'Runnable';    #over-ride missing input files.
        $benign   = 1;
    }
    if (!$no_override and ($opt_f or !-s $chrY_fp_fn)) {
        $run_y_fp = 1;
        $status   = 'Runnable';    #over-ride missing input files.
        $benign   = 1;
    }
    if (
        !$no_override
        and (  $opt_f
            or $run_x_fp
            or $run_y_fp
            or newer_inputs([ $chrX_fp_fn, $chrY_fp_fn ], [$sex_inf_fn]))
      )
    {
        $run_inference = 1;
    }
    if (   $opt_f
        or $run_inference
        or newer_inputs([ $metadata_fn, $sex_inf_fn ], [$ofn]))
    {
        $run_qc = 1;
    }
}

if ($status =~ m/^UpToDate/
    and ($run_x_fp or $run_y_fp or $run_inference or $run_qc))
{
    $status = 'Runnable';
}

#If we aren't going to re-run the inference and we don't have any inferred
#sex, or the meta_data file doesn't have any gender information, there's no
#point in running
my $max_min_detected_genes;
if ($status =~ m/^Runnable/) {
    my ($foundSampleSexInferred, $foundSampleGender) = (0, 0);
    foreach my $smpl (keys %s2m) {
        if (exists $s2m{$smpl}{'sample.sex_inferred'}) {
            $foundSampleSexInferred = 1;
        }
        if (exists $s2m{$smpl}{'sample.gender'}) {
            $foundSampleGender = 1;
        }
        if (exists $s2m{$smpl}{'sample.detected_genes'}) {
            my $det = $s2m{$smpl}{'sample.detected_genes'};
            if ($det ne '.' and (!$max_min_detected_genes or $det > $max_min_detected_genes)) {
                $max_min_detected_genes = $det;
            }
        }
    }
    if (!$foundSampleSexInferred and !$run_inference) {
        $status = "NotRunnable\tMissingInferredSex";
    }
    if (!$foundSampleGender) {
        $status = "NotRunnable\tMissingMetadataSex";
    }
    if ($max_min_detected_genes and $max_min_detected_genes < $min_detected_genes) {
        $status = "NotRunnable\tInsufficientGenomeCoverage";
    }
}

my $genome_build;
if ($opt_g) {
    $genome_build = $opt_g;
} else {
    my $smpl1 = (keys %s2m)[0]||'';
    my $raw_genome_build = $s2m{$smpl1}{'study.aligned_genomes'}||'';
    if ($raw_genome_build and $raw_genome_build =~ m/(human_3\d)/) {
        $genome_build = $1;
    }
}
#warn "Genome_build=$genome_build\n";
if (
    ($status =~ m/^Runnable/ or $opt_f)
    and (
        (!$genome_build or !$genome2FP{$genome_build})
        and (  $run_x_fp
            or $run_y_fp
            or $opt_f)
    )
  )
{
    $status = "NotRunnable\tMissingGenomeBuildInformation";
    $benign = 0;
}

#Check that we can write intermediate files
if ($run_x_fp) {
    my $ofn = $chrX_fp_fn;
    if (!output_writable($ofn)) {
        $status = "NotRunnable\tCannotWriteResults($ofn)\n";
    }
}
if ($run_y_fp) {
    my $ofn = $chrY_fp_fn;
    if (!output_writable($ofn)) {
        $status = "NotRunnable\tCannotWriteResults($ofn)\n";
    }
}
if ($run_inference) {
    my $ofn = $sex_inf_fn;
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

my $p_type = get_project_type($rdn);

#Create X FP if required
if ($run_x_fp or $opt_f) {

    warn "Creating chrX FingerPrint\n" if ($opt_v);
    my $cmd;
    if ($p_type =~ m/DNA_chip/) {
        $cmd =
"$FindBin::Bin/../fingerprint/generateSample2FingerprintFileFromSingleVcfFile.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{X} -r $rdn "
          . "-o $chrX_fp_fn";
    }
    elsif (-s $quant_fn) {
        $cmd =
"$FindBin::Bin/../fingerprint/generateSample2FingerprintFileForHapmapQuantDir.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{X} -r $rdn "
          . "-o $chrX_fp_fn";
    } elsif (-s $s2bam_fn) {
         $cmd =
        "$FindBin::Bin/../fingerprint/generateSample2FingerprintFileFromBAMs.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{X} -r $rdn "
          . "-o $chrX_fp_fn";
   } 

    if ($cmd) {
        (system("perl $cmd") == 0)
          or die "CMD=$cmd\nFailed $!\nStopped";
    } else {
        warn "Cannot generate chrX fingerprint due to lack of VCF, hapmap_quant, or BAM.\n";
    }
}

#Create Y FP if required
if ($run_y_fp or $opt_f) {

    warn "Creating chrY FingerPrint\n" if ($opt_v);
    my $cmd;
    if ($p_type =~ m/DNA_chip/) {
        $cmd =
"$FindBin::Bin/../fingerprint/generateSample2FingerprintFileFromSingleVcfFile.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{Y} -r $rdn "
          . "-o $chrY_fp_fn";
    }
    elsif (-s $quant_fn) {
        $cmd =
"$FindBin::Bin/../fingerprint/generateSample2FingerprintFileForHapmapQuantDir.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{Y} -r $rdn "
          . "-o $chrY_fp_fn";
    }
    elsif (-s $s2bam_fn) {
        $cmd =
"$FindBin::Bin/../fingerprint/generateSample2FingerprintFileFromBAMs.pl "
          . ($opt_v ? '-v' : '')
          . " -f $genome2FP{$genome_build}{Y} -r $rdn "
          . "-o $chrY_fp_fn";
    }

    if ($cmd) {
        (system("perl $cmd") == 0)
          or die "CMD=$cmd\nFailed $!\nStopped";
    } else {
        warn "Cannot generate chrY fingerprint due to lack of VCF, hapmap_quant, or BAM.\n";
    }
}

#Run Sex Inference if required
if ($run_inference or $opt_f) {
    warn "Running Sex Inference\n" if ($opt_v);
    my $cmd =
        "$FindBin::Bin/../meta_data/generateSampleLevelSexInferenceFile.pl "
      . ($opt_v ? '-v' : '')
      . " -r $rdn";
    (system("perl $cmd") == 0)
      or die "CMD=$cmd\nFailed $!\nStopped";
}

#And now we're ready to actually run the QC_note_warn

open(OFH, '>' . $ofn)
  or die("Could not write QC note/warn output file $ofn");
print OFH "sample\tassay\taction\treason\tdetails\n";

foreach my $smpl (sort { lc($a) cmp lc($b) } keys %s2m) {
    my $sampleSexInferred = '.';
    if (exists $s2m{$smpl}{'sample.sex_inferred'}) {
        $sampleSexInferred = $s2m{$smpl}{'sample.sex_inferred'};
    }
    my $sampleGender = '.';
    if (exists $s2m{$smpl}{'sample.gender'}) {
        if ($s2m{$smpl}{'sample.gender'} =~
            /^(M|F)/)    #normalize the sample.gender values
        {
            $sampleGender = $1;
        }
    }

    if ($sampleGender eq '.') {
        if ($sampleSexInferred ne '.') {
            print OFH
"$smpl\t*\tnote\tsample.gender metadata is unavailable, but sample.sex_inferred is $sampleSexInferred\n";
        }
        else {
            print OFH
"$smpl\t*\tnote\tneither sample.gender nor sample.sex_inferred is available\n";
        }
    }
    elsif ($sampleSexInferred eq '.')    #missing or remapped from '..'
    {
        print OFH
"$smpl\t*\tnote\tsample.sex_inferred is unavailable, but sample.gender is $sampleGender\n";
    }
    elsif ($sampleSexInferred eq '.O') {
        print OFH
"$smpl\t*\tnote\tsample.sex_inferred was indeterminate, but sample.gender is $sampleGender\n";
    }
    else {
        #We have both types of info...
        # possible sex genotypes: {. X Xx XX} x {. O y Y}
        #  -- Per John, three were remapped: .. XxO XXO
        if ($sampleGender eq 'M') {

            #XY Xy  --> GOOD!
            if ($sampleSexInferred eq 'XY' or $sampleSexInferred eq 'Xy') {
                print OFH
"$smpl\t*\tnote\tGOOD:  sample.gender of $sampleGender matches sample.sex_inferred of $sampleSexInferred\n";
            }

            #.Y, .y, XxY --> ok
            elsif ($sampleSexInferred eq '.Y'
                or $sampleSexInferred eq '.y'
                or $sampleSexInferred eq 'XxY')
            {
                print OFH
"$smpl\t*\tnote\tOK: sample.gender is $sampleGender and sample.sex_inferred is $sampleSexInferred\n";
            }

            #X. XO Xxy --> ok/bad
            elsif ($sampleSexInferred eq 'X.'
                or $sampleSexInferred eq 'XO'
                or $sampleSexInferred eq 'Xxy')
            {
                print OFH
"$smpl\t*\tnote\tWORRISOME: sample.gender is $sampleGender but sample.sex_inferred is $sampleSexInferred\n";
            }

            # warn -- remaining options: Xx. XxO XX. XXO XXy XXY
            else {
                print OFH
"$smpl\t*\twarn\tsample.gender is $sampleGender but sample.sex_inferred is $sampleSexInferred\n";
            }
        }
        elsif ($sampleGender eq 'F') {

            #XO XXO XxO --> GOOD!
            if (   $sampleSexInferred eq 'XX'
                or $sampleSexInferred eq 'Xx'
                or $sampleSexInferred eq 'XO')
            {
                print OFH
"$smpl\t*\tnote\tGOOD:  sample.gender of $sampleGender matches sample.sex_inferred of $sampleSexInferred\n";
            }

            #XX. XXy Xx. --> ok
            elsif ($sampleSexInferred eq 'XX.'
                or $sampleSexInferred eq 'XXy'
                or $sampleSexInferred eq 'Xx.')
            {
                print OFH
"$smpl\t*\tnote\tOK: sample.gender is $sampleGender and sample.sex_inferred is $sampleSexInferred\n";
            }

            #.y Xxy X. Xy --> ok/worrisome
            elsif ($sampleSexInferred eq '.y'
                or $sampleSexInferred eq 'X.'
                or $sampleSexInferred eq 'Xy'
                or $sampleSexInferred eq 'Xxy')
            {
                print OFH
"$smpl\t*\tnote\tWORRISOME: sample.gender is $sampleGender but sample.sex_inferred is $sampleSexInferred\n";
            }

            #.Y XY XxY XXY --> warn
            else {
                print OFH
"$smpl\t*\twarn\tsample.gender is $sampleGender but sample.sex_inferred is $sampleSexInferred\n";
            }
        }
    }
}
close(OFH);
exit;

## Please see file perltidy.ERR
