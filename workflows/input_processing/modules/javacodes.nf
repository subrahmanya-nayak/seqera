#!/usr/bin/env nextflow
nextflow.enable.dsl=2

/*
#==============================================
FastqValidatingProfiler
#==============================================
*/

process FASTQVP {
    
    label 'fastqvp'
    label 'fastqvp_resources'

    input:
    tuple val(sample_id), path(read1), path(read2)
    val(classpath)
    
    output:
    path(".command.log"), emit: fastqvp_log

    script:
    """
    java -Xms28G -Xmx28G \
    -cp ${classpath} \
        com.lilly.ngs.fastq.FastqValidatingProfiler \
        -f ${read1} -f ${read2} 
    
    """
}

/* process FASTQVP2 {

    label 'fastqvp'
    label 'fastqvp_resources'

    input:
    tuple val(sample_id), path(read1), path(read2)
    val(classpath)

    output:
    path("*_FastqValidatingProfiler.log"), emit: fastqvp_ch2

    script:
    """
    java -cp ${classpath} \
        com.lilly.ngs.fastq.FastqValidatingProfiler \
        -f ${read2} -l ${sample_id}_R2_FastqValidatingProfiler.log
    """
} */

