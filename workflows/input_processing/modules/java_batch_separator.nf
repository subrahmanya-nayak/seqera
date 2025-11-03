#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
#==============================================
#SimpleOptimisticBatchSeparator
##==============================================
*/

process JCODE_BATCH_SEPARATOR1 {
    
    label 'jcode_batch_separator_resources'
    label 'jcode_batch_separator'
  

    input:
    tuple val(sample), path(r1), path(r2)
    val(classpath)

    output:
    path("*.fq.gz"), emit: jcode_batch_separator_ch1, optional: true
    script:
"""
echo "[DEBUG] Original R1 filename: \$(basename ${r1})"
    echo "[DEBUG] Sample ID: ${sample}"

    # Define new name as sample_R1_001.fastq.gz
     desired_name="${sample}_R1_001.fastq.gz"

    if [ "\$(basename ${r1})" != "\$desired_name" ]; then
        echo "[DEBUG] Copying ${r1} to \$desired_name"
        cp ${r1} ${sample}_R1_001.fastq.gz
    else
        echo "[DEBUG] Skipping copy: input file already has desired name"
    fi
    java -cp ${classpath} \
        com.lilly.ngs.fastq.SimpleOptimisticBatchSeparator \
        ${sample}_R1_001.fastq.gz 1 flowcell-lane ./ FORCE_WRITE
    """
}


/*     script:
    """
    java -cp ${classpath} \
        com.lilly.ngs.fastq.SimpleOptimisticBatchSeparator \
        ${r1} 1 flowcell-lane ./ FORCE_WRITE
    """
} */

process JCODE_BATCH_SEPARATOR2 {
    
    label 'jcode_batch_separator_resources'
    label 'jcode_batch_separator'
   

    input:
    tuple val(sample), path(r1), path(r2)
    val(classpath)

    output:
    path("*.fq.gz"), emit: jcode_batch_separator_ch2, optional: true

    script:
    """
    echo "[DEBUG] Original R1 filename: \$(basename ${r2})"
    echo "[DEBUG] Sample ID: ${sample}"
    desired_name="${sample}_R2_001.fastq.gz"
    if [ "\$(basename ${r2})" != "\$desired_name" ]; then
        echo "[DEBUG] Copying ${r2} to \$desired_name"
        cp ${r2} ${sample}_R2_001.fastq.gz
    else
        echo "[DEBUG] Skipping copy: input file already has desired name"
    fi
    java -cp ${classpath} \\
        com.lilly.ngs.fastq.SimpleOptimisticBatchSeparator \
        ${sample}_R2_001.fastq.gz 2 flowcell-lane ./ FORCE_WRITE
    """
}
  /*   """
    java -cp ${classpath} \
        com.lilly.ngs.fastq.SimpleOptimisticBatchSeparator \
        ${r2} 2 flowcell-lane ./ FORCE_WRITE
    """
} */

