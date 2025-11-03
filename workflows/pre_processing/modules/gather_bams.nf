nextflow.enable.dsl = 2
process GATHER_BAMS {
    label 'gather_bams'
    label 'gather_bams_resources'

    input:
    tuple val(sample_id), path(bam_files)

    output:
    tuple val(sample_id), path("${sample_id}_merged.bam"), path("${sample_id}_merged.bam.bai"), emit: merged_bam

    script:
    """
    # Temporary directory for intermediate files
    TEMP_DIR=\$(mktemp -d)

    # Maximum number of BAM files to merge in one command
    local_max_mergeable=${params.preprocessing.gather_bams.local_max_mergeable}

    # Convert the bam_files list to an array
    file_list=( ${bam_files} )

    if [ \${#file_list[@]} -eq 1 ]; then
        # If there's only one BAM file, copy it directly
        cp \${file_list[0]} "${sample_id}_merged.bam" || {
            echo "Error copying single BAM file."
            exit 1
        }
    else
        # Proceed with merging logic if more than one BAM file is provided
        while [ \${#file_list[@]} -gt 0 ]; do
            # Get the current batch of files to merge
            merge_set=( "\${file_list[@]:0:\$local_max_mergeable}" )
            file_list=( "\${file_list[@]:\$local_max_mergeable}" )

            if [ \${#file_list[@]} -eq 0 ]; then
                # Last merge, output to final file
                output_file="${sample_id}_merged.bam"
            else
                # Temporary partial merge file
                temp_file="\$TEMP_DIR/partial_merge_\$(uuidgen).bam"
                file_list+=(\$temp_file)
                output_file=\$temp_file
            fi

            # Merge BAM files in this batch
            samtools merge -f \$output_file \${merge_set[@]} || {
                echo "Error during BAM merge step."
                exit 1
            }
        done
    fi

    # Index the final merged BAM file
    samtools index "${sample_id}_merged.bam" || {
        echo "Error during BAM indexing step."
        exit 1
    }

    # Clean up temporary files
    rm -rf \$TEMP_DIR
    """
}

process GENEARTE_SAMPLE2BAM {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'
    
    input:
    path bam_files_ch
    
    output:
    path("sample2bam.txt"), emit: sample2bam
    
    script:
    """
    # Create sample2bam.txt
    for bam_file in *.bam; do
        sample_id=\$(basename \$bam_file _merged.bam)
        echo -e "\${sample_id}\t\$bam_file" >> sample2bam.txt
    done
    """
}

