process KALLISTO_QUANT {
    tag "${sample_name}"
    label 'kallisto_quant'
    label 'kallisto_quant_mem' 
    input:
    tuple val(sample_name), path(read1), path(read2) // Explicitly qualify inputs
    path kallisto_index                              // Kallisto index file
    //tuple sample_name, path(read1), path(read2) // Input tuple
    //path kallisto_index                          // Kallisto index file
    output:
    tuple val(sample_name), path("abundance.tsv"), path("run_info.json") , path("abundance.h5") //into kallisto_results

    //output:
    //path "${sample_name}_quant"               // Output quantification directory


    script:
    """
    kallisto quant \
        -i ${kallisto_index} \
        -o ./ \
        -b 100 \
        -t 8 \
        ${read1} ${read2}
    """
}

process COMBINE_ABUNDANCE_FILES {
    label 'combine_abundance'
    tag { sample_id }

    input:
    tuple val(sample_id), path(abundance_files)

    output:
    path("${sample_id}_abundance_combined.tsv") into combined_abundance_files

    script:
    """
    awk 'FNR==1 && NR==1 {print; next} FNR > 1 {
        if (!(\$1 in transcript)) {
            transcript[\$1]["length"] = \$2
            transcript[\$1]["eff_length"] = \$3
            transcript[\$1]["est_counts"] = \$4
            transcript[\$1]["tpm"] = \$5
        } else {
            transcript[\$1]["est_counts"] += \$4
            transcript[\$1]["tpm"] += \$5
        }
    } END {
        for (id in transcript) {
            print id, transcript[id]["length"], transcript[id]["eff_length"], transcript[id]["est_counts"], transcript[id]["tpm"]
        }
    }' ${abundance_files.join(' ')} > ${sample_id}_abundance_combined.tsv
    """
}
process CONCATENATE_FASTQ {
    label 'count_reads'

    input:
    tuple val(true_sample_id), path(r1_list), path(r2_list)

    output:
    tuple val(true_sample_id), path("${true_sample_id}_trimmed_R1.fastq.gz"), path("${true_sample_id}_trimmed_R2.fastq.gz", optional: true)

    script:
    def r1_files = r1_list.collect { it.toString() }.join(" ")
    def r2_files = r2_list.collect { it.toString() }.join(" ")

    """
    # Concatenate R1 files
    cat ${r1_files} > ${true_sample_id}_trimmed_R1.fastq.gz &
    # Concatenate R2 files (if they exist)
    if [ -n "${r2_files}" ]; then
        cat ${r2_files} > ${true_sample_id}_trimmed_R2.fastq.gz &
    fi
    # Wait for both concatenations to finish
    wait
    """
}
