nextflow.enable.dsl=2

include { INPUTPROCESSING } from "./workflows/input_processing/inputprocessing.nf"
include { BAMINPUTPROCESSING } from "./workflows/bam_input_processing/baminputprocessing.nf"
include { PREPROCESSING } from "./workflows/pre_processing/preprocessing.nf"
include { POSTPROCESSING } from "./workflows/post_processing/postprocessing.nf"
include { REPORTING } from "./workflows/reporting/reporting.nf"

import static groovy.json.JsonOutput.*

workflow {
    print prettyPrint(toJson(params))

    // Validate input mode
    if (params.start_from_bam && params.sample_sheet) {
        log.warn "Both start_from_bam and sample_sheet provided. Using BAM input mode (start_from_bam=true)."
    }

    if (params.start_from_bam) {
        // ========================================
        // BAM Input Mode
        // ========================================
        log.info "Running in BAM input mode"
        
        if (!params.bam_sheet) {
            exit 1, "BAM sheet not specified! Use --bam_sheet parameter when --start_from_bam is true."
        }
        if (!params.meta_data) {
            exit 1, "meta_data.txt not found! Use --meta_data parameter."
        }

        bam_sheet = file(params.bam_sheet)
        meta_data = file(params.meta_data)

        // Validate files exist
        if (!bam_sheet.exists()) {
            exit 1, "BAM sheet file not found: ${params.bam_sheet}"
        }
        if (!meta_data.exists()) {
            exit 1, "Metadata file not found: ${params.meta_data}"
        }

        // Process BAM inputs
        BAMINPUTPROCESSING(bam_sheet, meta_data)

        // Set variables from BAM input processing
        bam = BAMINPUTPROCESSING.out.bam
        assay2sample = BAMINPUTPROCESSING.out.assay2sample
        assay2info = BAMINPUTPROCESSING.out.assay2info
        metadata = BAMINPUTPROCESSING.out.meta_data
        sample2bam = BAMINPUTPROCESSING.out.sample2bam

        // Load required reference databases for POSTPROCESSING
        blast_std_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.standard.d}", checkIfExists: true).collect()
        blast_adpt_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.adaptor.d}", checkIfExists: true).collect()
        blast_vec_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.vector.d}", checkIfExists: true).collect()
        blast_rna_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.rRNA.d}", checkIfExists: true).collect()
        path_data = Channel.fromPath("${params.preprocessing.contam_testing.org_sum.p}", checkIfExists: true).collect()
        term_data = Channel.fromPath("${params.preprocessing.contam_testing.final_org.p}", checkIfExists: true).collect()
        genome_aliases = Channel.fromPath("${params.preprocessing.base_quality.genome_aliases}", checkIfExists: true).collect()
        
        // Empty channel for kallisto (not applicable for BAM input)
        kallisto_results = Channel.empty()

    } else {
        // ========================================
        // FASTQ Input Mode (Original workflow)
        // ========================================
        log.info "Running in FASTQ input mode"
        
        if (!params.sample_sheet) {
            exit 1, "Input samplesheet not specified! Use --sample_sheet parameter."
        }
        if (!params.meta_data) {
            exit 1, "meta_data.txt not found! Use --meta_data parameter."
        }

        sample_sheet = file(params.sample_sheet)
        meta_data = file(params.meta_data)

        // Validate files exist
        if (!sample_sheet.exists()) {
            exit 1, "Sample sheet file not found: ${params.sample_sheet}"
        }
        if (!meta_data.exists()) {
            exit 1, "Metadata file not found: ${params.meta_data}"
        }

        // Call the INPUTPROCESSING workflow
        INPUTPROCESSING(sample_sheet, meta_data)

        reads = INPUTPROCESSING.out.reads
        assay2sample = INPUTPROCESSING.out.assay2sample
        assay2info = INPUTPROCESSING.out.assay2info
        metadata = INPUTPROCESSING.out.meta_data

        // Call the PREPROCESSING workflow
        PREPROCESSING(reads, assay2sample, assay2info, metadata)

        bam = PREPROCESSING.out.bam
        blast_std_db = PREPROCESSING.out.blast_std_db
        blast_adpt_db = PREPROCESSING.out.blast_adpt_db
        blast_vec_db = PREPROCESSING.out.blast_vec_db
        blast_rna_db = PREPROCESSING.out.blast_rna_db
        path_data = PREPROCESSING.out.path_data
        term_data = PREPROCESSING.out.term_data
        genome_aliases = PREPROCESSING.out.genome_aliases
        sample2bam = PREPROCESSING.out.sample2bam
        kallisto_results = PREPROCESSING.out.kallisto_results
    }

    // ========================================
    // Call POSTPROCESSING (common for both modes)
    // ========================================
    POSTPROCESSING(bam,
                   blast_std_db,
                   blast_adpt_db,
                   blast_vec_db,
                   blast_rna_db,
                   path_data,
                   term_data,
                   assay2sample,
                   assay2info,
                   metadata,
                   genome_aliases,
                   sample2bam)

    // Extract outputs from POSTPROCESSING
    gene2type = POSTPROCESSING.out.gene2type
    gene2title = POSTPROCESSING.out.gene2title
    gene2names = POSTPROCESSING.out.gene2names
    name2gene = POSTPROCESSING.out.name2gene
    gene2loc = POSTPROCESSING.out.gene2loc
    gene_gff = POSTPROCESSING.out.gene_gff
    std_gene_gff = POSTPROCESSING.out.std_gene_gff
    raw_counts = POSTPROCESSING.out.raw_counts
    raw_oddity_counts = POSTPROCESSING.out.raw_oddity_counts
    combine_input_paths = POSTPROCESSING.out.combine_input_paths
    sex_fingerprintX_ch = POSTPROCESSING.out.sex_fingerprintX_ch
    sex_fingerprintY_ch = POSTPROCESSING.out.sex_fingerprintY_ch
    sample2qfn = POSTPROCESSING.out.sample2qfn
    chrX_het_fingerprint_b38 = POSTPROCESSING.out.chrX_het_fingerprint_b38
    chrY_fingerprint_b38 = POSTPROCESSING.out.chrY_fingerprint_b38

    // ========================================
    // Call the REPORTING workflow
    // ========================================
    REPORTING(raw_counts,
            raw_oddity_counts,
            gene2type,
            gene2title,
            gene2names,
            name2gene,
            gene2loc,
            gene_gff,
            std_gene_gff,
            assay2sample,
            assay2info,
            metadata,
            combine_input_paths,
            genome_aliases,
            sex_fingerprintX_ch,
            sex_fingerprintY_ch,
            sample2qfn,
            sample2bam,
            chrX_het_fingerprint_b38,
            chrY_fingerprint_b38,
            kallisto_results)
}

workflow.onComplete {
    log.info "========================================="
    log.info "Pipeline completed at: $workflow.complete"
    log.info "Execution status: ${ workflow.success ? 'SUCCESS' : 'FAILED' }"
    log.info "Workflow Summary:"
    log.info "Number of successfully ran process(es): ${workflow.stats.succeedCountFmt}"
    log.info "Number of ignored errored process(es): ${workflow.stats.ignoredCountFmt}"
    log.info "Number of failed process(es): ${workflow.stats.failedCountFmt}"
    log.info "========================================="

    if (workflow.stats.failedCount > 0 && workflow.success) {
        log.warn "Warning: pipeline completed successfully, but with errored process(es): ${workflow.stats.failedCountFmt}"
    } else if (workflow.stats.failedCount > 0) {
        log.error "Pipeline failed with errored process(es): ${workflow.stats.failedCountFmt}"
    } else {
        log.info "Pipeline completed successfully without any errors."
    }
}

workflow.onError = {
    println "Oops .. something went wrong"
    println "Pipeline execution stopped with the following message: ${workflow.errorMessage}"
}
