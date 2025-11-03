#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
#==============================================
#CreateNewSamplesheet
#==============================================
*/

process CREATE_SAMPLESHEET {
    
    label 'create_samplesheet'
    label 'default'

       input:
    path(r1)
    path(r2)
    path(meta_data)

    output:
    path("*.csv"), emit: create_samplesheet_ch, optional: true
    path("results/meta_data/meta_data.txt"), emit: meta_data_ch
   // path("results/"), emit: meta_data_ch
    tuple  path("*_R1*.fq.gz"), path("*_R2*.fq.gz"), emit: fastqs_ch
   // tuple val(sample_id), path("${sample_id}_R1.fq.gz"), path("${sample_id}_R2.fq.gz"), emit: fastqs_ch

 //   afterScript '300'
    
    script:
    """
    mkdir -p results/meta_data
    create_samplesheet.py -path ./ -out ${file(params.output_dir).toAbsolutePath()}/results/create_samplesheet/ -meta ${meta_data}
    tmp_file=\$(mktemp)

    # Remove DOS carriage returns if they exist 
    echo "Preview of initial sample sheet"
     cat samplesheet.csv
    dos2unix samplesheet.csv 2>/dev/null || true
    
  #  while IFS=, read -r col1 col2 col3; do
  # IFS=\$'\\t'
   while IFS=\$'\\t' read -r col1 col2 col3; do
        # Ignore empty lines or header row if needed
        [[ -z "\$col1" || -z "\$col2" || -z "\$col3" ]] && continue
        # Strip leading slash and prepend s3://
        col2=\${col2#/}
        col3=\${col3#/}
        [[ "\$col2" != s3://* ]] && col2="s3://\$col2"
        [[ "\$col3" != s3://* ]] && col3="s3://\$col3"
#        echo "\$col1,\$col2,\$col3" >> "\$tmp_file"
    	echo -e "\$col1\t\$col2\t\$col3" >> "\$tmp_file"
	echo "DEBUG: \$col1 | \$col2 | \$col3"
    done < samplesheet.csv

    echo " Preview of transformed samplesheet:"
    cat "\$tmp_file"

    mv "\$tmp_file" samplesheet.csv

#    while IFS=\$'\\t' read -r sample_id _ _; do
#    [[ -z "\$sample_id" ]] && continue
#    r1_file=\$(find . -type f -name "*R1*.fq.gz" | grep "\$sample_id" | head -n 1)
#    r2_file=\$(find . -type f -name "*R2*.fq.gz" | grep "\$sample_id" | head -n 1)
#     if [[ -f "\$r1_file" && -f "\$r2_file" ]]; then
#        ln -s "\$r1_file" "\${sample_id}_R1.fq.gz"
#        ln -s "\$r2_file" "\${sample_id}_R2.fq.gz" 
#        echo "\$sample_id \$r1_file \$r2_file"
#    else
#        echo "WARNING: Could not find matching R1/R2 for sample ID: \$sample_id" >&2
#   fi
#   done < samplesheet.csv


    """
}



