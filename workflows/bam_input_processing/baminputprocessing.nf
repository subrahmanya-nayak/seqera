nextflow.enable.dsl=2

include { CREATE_METADATA } from "../input_processing/modules/create_metadata.nf"

workflow BAMINPUTPROCESSING {
    take:
    bam_sheet
    meta_data

    main:
    // Parse BAM sheet: sample_id<tab>bam_path
    parsed_bams = Channel
        .fromPath(bam_sheet)
        .splitText()
        .map { line ->
            // Skip empty lines and comments
            def trimmed = line.trim()
            if (trimmed.isEmpty() || trimmed.startsWith('#')) {
                return null
            }
            
            // Split by tab
            def parts = trimmed.split('\t')
            
            if (parts.size() < 2) {
                error "Invalid BAM sheet format. Expected: sample_id<TAB>bam_path. Got ${parts.size()} columns in line: ${trimmed}"
            }
            
            def sample_id = parts[0].trim()
            def bam_path = parts[1].trim()
            
            def bam_file = file(bam_path)
            def bai_file = file("${bam_path}.bai")
            
            // Validate BAM and index exist
            if (!bam_file.exists()) {
                error "BAM file not found for sample ${sample_id}: ${bam_file}"
            }
            if (!bai_file.exists()) {
                error "BAI file not found for sample ${sample_id}: ${bai_file}"
            }
            
            tuple(sample_id, bam_file, bai_file)
        }
        .filter { it != null }

    // Extract sample IDs
    sample_ids_ch = parsed_bams.map { it[0] }.collect()

    // Create Metadata
    CREATE_METADATA(sample_ids_ch, meta_data)
    assay2sample = CREATE_METADATA.out.assay2sample
    assay2info = CREATE_METADATA.out.assay2info
    meta_data_out = CREATE_METADATA.out.meta_data

    // Simply pass the bam_sheet directly to the process
    CREATE_BAM_MAPPING_FILE(bam_sheet)
    sample2bam = CREATE_BAM_MAPPING_FILE.out.sample2bam

    emit:
    bam = parsed_bams
    assay2sample
    assay2info
    meta_data = meta_data_out
    sample2bam
}

process CREATE_BAM_MAPPING_FILE {
    publishDir "${params.output_dir}/results/bam_input", mode: 'copy', overwrite: true
    
    label 'default'
    label 'fastqvp'
    
    input:
    path(bam_sheet_file)
    
    output:
    path("sample2bam.txt"), emit: sample2bam
    
    script:
    """
    #!/usr/bin/env bash
    
    # Create sample2bam.txt from bam_sheet
    touch sample2bam.txt
    
    while IFS=\$'\\t' read -r sample_id bam_path || [ -n "\${sample_id}" ]; do
        # Skip empty lines and comments
        [[ -z "\${sample_id}" || "\${sample_id}" =~ ^# ]] && continue
        
        # Extract just the filename from the path
        bam_filename=\$(basename "\${bam_path}")
        
        # Write to output
        echo -e "\${sample_id}\\t\${bam_filename}" >> sample2bam.txt
    done < ${bam_sheet_file}
    
    echo "Generated sample2bam.txt:"
    cat sample2bam.txt
    """
}
