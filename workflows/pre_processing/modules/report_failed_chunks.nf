#!/usr/bin/env nextflow

process REPORT_FAILED_CHUNKS {
    label 'report_failed_chunks'
    label 'report_failed_chunks_resources'

    input:
    tuple val(sample_id), path(r1_list), path(r2_list), path(sam_file_list), path(status_file_list), path(gsnap_log_list), val(round_list)

    output:
    path("${sample_id}_failed_chunks_summary.txt"), emit: failed_chunks_summary

    script:
    def outputLines = []
    outputLines << "echo 'Failed Chunks Summary Report' > ${sample_id}_failed_chunks_summary.txt"
    outputLines << "echo '======================================' >> ${sample_id}_failed_chunks_summary.txt"
    outputLines << "echo 'Sample ID: ${sample_id}' >> ${sample_id}_failed_chunks_summary.txt"
    outputLines << "echo '' >> ${sample_id}_failed_chunks_summary.txt"

    for (int i = 0; i < round_list.size(); i++) {
        outputLines << """
        echo 'Round: ${round_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo 'R1 File: ${r1_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo 'R2 File: ${r2_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo 'SAM File: ${sam_file_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo 'Status File: ${status_file_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo 'GSNAP Log: ${gsnap_log_list[i]}' >> ${sample_id}_failed_chunks_summary.txt
        echo '--------------------------------------' >> ${sample_id}_failed_chunks_summary.txt
        """
    }

    script:
    outputLines.join("\n")
}