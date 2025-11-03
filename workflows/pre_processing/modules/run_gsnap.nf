nextflow.enable.dsl = 2
process RUN_GSNAP {
    label 'gsnap_resources'
    label 'run_gsnap'

    input:
    tuple val(sample_id), path(trimmed_r1), path(trimmed_r2), val(round)
    path(gsnap_ref)

    output:
    tuple val(sample_id), path(trimmed_r1), path(trimmed_r2), path("${trimmed_r1.baseName}_${trimmed_r2?.baseName ?: 'SE'}.sam"), path("${trimmed_r1.baseName}_${trimmed_r2?.baseName ?: 'SE'}.status"), path("${trimmed_r1.baseName}_${trimmed_r2?.baseName ?: 'SE'}_gsnap_log.txt"), env(input_reads), val(round)

    script:
    def gunzip_flag = params.preprocessing.gsnap.enable_gunzip ? '--gunzip' : ''
    def multiple_primaries_flag = params.preprocessing.gsnap.multiple_primaries ? '--sam-multiple-primaries' : ''

    def gsnap_cmd = ""
    if (trimmed_r2.getName() != 'null') {
        // Paired-end mode
        gsnap_cmd = """
        gsnap -D ${gsnap_ref} -d ${params.gsnap.gmap_db_name} \\
            -A ${params.preprocessing.gsnap.output_format} \\
            -t ${task.cpus} -B ${params.preprocessing.gsnap.batch_mode} \\
            -N ${params.preprocessing.gsnap.no_splicing} \\
            --quality-protocol=${params.preprocessing.gsnap.quality_protocol} \\
            ${gunzip_flag} ${multiple_primaries_flag} \\
            --maxsearch=${params.preprocessing.gsnap.max_search} \\
            --npaths=${params.preprocessing.gsnap.max_paths} \\
            ${trimmed_r1} ${trimmed_r2} > ${trimmed_r1.baseName}_${trimmed_r2.baseName}.sam 2> ${trimmed_r1.baseName}_${trimmed_r2.baseName}_gsnap_log.txt && \\
            grep -q "Processed [0-9]* queries" ${trimmed_r1.baseName}_${trimmed_r2.baseName}_gsnap_log.txt && echo "success" > ${trimmed_r1.baseName}_${trimmed_r2.baseName}.status || echo "failure" > ${trimmed_r1.baseName}_${trimmed_r2.baseName}.status && \\
            export input_reads=\$(awk '/Processed/ {print \$2; exit}' ${trimmed_r1.baseName}_${trimmed_r2.baseName}_gsnap_log.txt || echo 0)
        """
    } else {
        // Single-end mode
        gsnap_cmd = """
        gsnap -D ${gsnap_ref} -d ${params.gsnap.gmap_db_name} \\
            -A ${params.preprocessing.gsnap.output_format} \\
            -t ${task.cpus} -B ${params.preprocessing.gsnap.batch_mode} \\
            -N ${params.preprocessing.gsnap.no_splicing} \\
            --quality-protocol=${params.preprocessing.gsnap.quality_protocol} \\
            ${gunzip_flag} ${multiple_primaries_flag} \\
            --maxsearch=${params.preprocessing.gsnap.max_search} \\
            --npaths=${params.preprocessing.gsnap.max_paths} \\
            ${trimmed_r1} > ${trimmed_r1.baseName}_SE.sam 2> ${trimmed_r1.baseName}_SE_gsnap_log.txt && \\
            grep -q "Processed [0-9]* queries" ${trimmed_r1.baseName}_SE_gsnap_log.txt && echo "success" > ${trimmed_r1.baseName}_SE.status || echo "failure" > ${trimmed_r1.baseName}_SE.status && \\
            export input_reads=\$(awk '/Processed/ {print \$2; exit}' ${trimmed_r1.baseName}_SE_gsnap_log.txt || echo 0)
        """
    }

    """
    # Execute the GSNAP command with embedded status writing
    ${gsnap_cmd}
    """
}
