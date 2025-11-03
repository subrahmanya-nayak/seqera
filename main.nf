nextflow.enable.dsl=2

include { INPUTPROCESSING } from "./workflows/input_processing/inputprocessing.nf"
include { PREPROCESSING   } from "./workflows/pre_processing/preprocessing.nf"
include { POSTPROCESSING  } from "./workflows/post_processing/postprocessing.nf"
include { REPORTING       } from "./workflows/reporting/reporting.nf"

import static groovy.json.JsonOutput.*
import java.io.File

workflow {
    print prettyPrint(toJson(params))

    // Parse required params
    if (params.sample_sheet)  {
        sample_sheet = file(params.sample_sheet)
    } else {
        exit 1, "Input samplesheet not specified!"
    }

    // meta data
    if (params.meta_data)  {
        meta_data = file(params.meta_data)
    } else {
        exit 1, "meta_data.txt not found!"
    }

    // Call the INPUTPROCESSING workflow
    INPUTPROCESSING(sample_sheet, meta_data)

    // Get the reads output from INPUTPROCESSING [sample_id, [file_R1, file_R2]]
    reads = INPUTPROCESSING.out.reads
    assay2sample = INPUTPROCESSING.out.assay2sample
    assay2info = INPUTPROCESSING.out.assay2info
    metadata = INPUTPROCESSING.out.meta_data

    // Call the PREPROCESSING workflow
    PREPROCESSING(reads,
                assay2sample,
                assay2info,
                metadata)

    // Get outputs from PREPROCESSING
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
    // Call the POSTPROCESSING workflow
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
    
    // Call the REPORTING workflow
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
	    kallisto_results )
}

workflow.onComplete {
    log.info "Workflow Summary:"
    log.info "Number of successfully ran process(es): ${workflow.stats.succeedCountFmt}"
    log.info "Number of ignored errored process(es): ${workflow.stats.ignoredCountFmt}"
    log.info "Number of failed process(es): ${workflow.stats.failedCountFmt}"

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
}

