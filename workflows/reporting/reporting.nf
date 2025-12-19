include { REPORT_SIMPLE } from "./modules/report_simple.nf"
include { REPORT_COUNTS } from "./modules/report_counts.nf"
include { REPORT_COMBINED_ODDITY_COUNTS } from "./modules/report_combined_oddity_counts.nf"
include { GENE_CLASS_WARN } from "./modules/gene_class_warn.nf"
include { COMBINED_REPORT } from "./modules/combined_report.nf"
include { AGGREGATE_KALLISTO_GSNAP } from "./modules/combined_report.nf"
include { SEX_INFERENCE } from "./modules/sex_inference.nf"
include { SEX_NOTE_WARN } from "./modules/sex_note_warn.nf"


workflow REPORTING {
    take:
        raw_counts
        raw_oddity_counts
        gene2type
        gene2title
        gene2names
        name2gene
        gene2loc
        gene_gff
        std_gene_gff
        assay2sample
        assay2info
        meta_data
        combine_input_paths
        genome_aliases
        sex_fingerprintX_ch
        sex_fingerprintY_ch
        sample2qfn
        sample2bam
        chrX_het_fingerprint_b38
        chrY_fingerprint_b38
        kallisto_results
    main:
        // Load all cfg files
        report_counts_cfg_env = Channel.fromPath("${params.reporting.report_counts.cfg_arg}", checkIfExists: true).collect()
        report_simple_cfg_env = Channel.fromPath("${params.reporting.report_simple.cfg_arg}", checkIfExists: true).collect()
        generef = Channel.value(params.generef)
        report_combined_oddity_counts_cfg_env = Channel.fromPath("${params.reporting.report_combined_oddity_counts.cfg_arg}", checkIfExists: true).collect()


        report_simple_output = REPORT_SIMPLE(raw_counts,
                        gene2type,
                        gene2title,
                        gene2names,
                        name2gene,
                        gene2loc,
                        gene_gff,
                        std_gene_gff,
                        report_simple_cfg_env)
        
        simplistic_sample_level_rpm = report_simple_output.map { it[1] }


        report_counts_output = REPORT_COUNTS(raw_counts,
                        gene2type,
                        gene2title,
                        gene2names,
                        name2gene,
                        gene2loc,
                        gene_gff,
                        std_gene_gff,
                        report_counts_cfg_env)


        REPORT_COMBINED_ODDITY_COUNTS(raw_oddity_counts,
                        gene2type,
                        gene2title,
                        gene2names,
                        name2gene,
                        gene2loc,
                        gene_gff,
                        std_gene_gff,
                        report_combined_oddity_counts_cfg_env)
        
        //Sex Inference
        SEX_INFERENCE(sex_fingerprintX_ch,
                        sex_fingerprintY_ch,
                        simplistic_sample_level_rpm,
                        genome_aliases)


        SEX_NOTE_WARN(meta_data,
                        assay2sample,
                        SEX_INFERENCE.out.sex_inference,
                        sex_fingerprintX_ch,
                        sex_fingerprintY_ch,
                        sample2qfn,
                        sample2bam,
                        genome_aliases,
                        chrX_het_fingerprint_b38,
                        chrY_fingerprint_b38)



        if (!params.skip_kallisto) {


            // Debug: Check incoming data
            combine_input_paths.view { it -> "DEBUG: combine_input_paths -> $it" }
            report_script = file("${projectDir}/bin/kallisto_gsnap_sampleid_generated_combination.py")


            // Uncomment the following lines if needed for debugging:
            // generef.view { it -> "DEBUG: generef -> $it" }
            // report_simple_output.view { it -> "DEBUG: report_simple_output -> $it" }
            // report_counts_output.view { it -> "DEBUG: report_counts_output -> $it" }
            // ids.view()  // Debug: Ensure extracted sample IDs are correct


            // Extract only sample IDs from combine_input_paths
            ids = combine_input_paths.map { it -> it[0] }
            // channel of sample_id strings


            // 2) collect all kallisto tuples into a single list (value channel)
            all_kallisto_ch = kallisto_results.collect()
            // make (sample_id, abundance.tsv) from KALLISTO_QUANT output
            // KALLISTO_QUANT emits: tuple val(sample_name), path("abundance.tsv"), path("run_info.json"), path("abundance.h5")
            kallisto_pairs = kallisto_results.map { sid, tsv, runinfo, h5 -> tuple(sid, tsv) }   // (sid, path)


            // prepare ids as (sid, token) so we can use join
            ids_for_join = ids.map { sid -> tuple(sid, true) }   // (sid, true)


            // inner-join on sid, then keep (sid, abundance.tsv)
            ids_abund = ids_for_join.join(kallisto_pairs)        // (sid, true, tsv)
                                    .map { sid, _, tsv -> tuple(sid, tsv) }  // (sid, tsv)


            // launch one COMBINED_REPORT per (sid, tsv)
            COMBINED_REPORT(
                ids_abund,                // tuple channel (sample_id, kallisto_abundance)
                generef,
                report_simple_output,     // tuple of 4 paths
                REPORT_COUNTS.out.report_counts,
                report_script
            )

            
            // Collect all combined_gene_results.tsv files from all samples
            all_combined_results = COMBINED_REPORT.out.combined_results.collect()
            
            // Create channel for aggregation script
            aggregate_script = file("${projectDir}/bin/aggregate_kallisto_gsnap_plot.py")
            
            // Run aggregation process to create mean/median plot with error bars
            AGGREGATE_KALLISTO_GSNAP(
                all_combined_results,
                aggregate_script
            )
            
        }
/*             // Start one COMBINED_REPORT job per sample_id
            ids.each { sample_id ->
                COMBINED_REPORT(sample_id, generef, report_simple_output, REPORT_COUNTS.out.report_counts, kjson, report_script)
            }
        } */


        GENE_CLASS_WARN(REPORT_COUNTS.out.gene_plus_counts,
                        REPORT_COUNTS.out.gene_count_totals,
                        meta_data,
                        assay2sample,
                        assay2info,
                        genome_aliases
                        )


    emit:
        raw_counts
}