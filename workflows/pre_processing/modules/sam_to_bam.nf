nextflow.enable.dsl = 2
process SAM_TO_BAM {
    label 'sam_to_bam_conversion'
    label 'sam_to_bam_conversion_resources'

    input:
    tuple val(sample_id), path(sam_file), val(round)

    output:
    tuple val(sample_id), path("${sam_file.baseName}.bam"), val(round), emit: bam_output

    script:
    // Set a temporary prefix for sorting
    def sort_tmp_prefix = "${sample_id}_sort_tmp"

    """
    samtools view -F 0x4 -bhS ${sam_file} | samtools sort -o - ${sort_tmp_prefix} > ${sam_file.baseName}.bam
    """
}
