
process FQTOOLS_FASTX {
    label 'fqtools'
    label 'fqtools_fastx'

    input:
    tuple val(sample_id), path(reads1), path(reads2)
    path(fqtools_cfg_env)
    path(fqtools_cfg_arg)

    output:
    tuple path("${sample_id}_1_fastx.txt"),
              path("${sample_id}_2_fastx.txt"),
              emit: fastx_reports

    script:
    """
    run_fqtools.pl \
        -T fastx \
        -o ${sample_id}_1_fastx.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        -n 33 \
        ${reads1}

    run_fqtools.pl \
        -T fastx \
        -o ${sample_id}_2_fastx.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        -n 33 \
        ${reads2}
    """
}

process FQTOOLS_COMBINE_FASTX {
    label 'fqtools'
    label 'fqtools_combine_fastx'

    input:
    path(fastx_reports)
    path(fqtools_cfg_env)
    path(fqtools_cfg_arg)

    output:
    path("fastx_report.txt"), emit: fastx_combine

    script:
    """
    find ./* -name "*fastx.txt" > fastx_results.txt
    run_fqtools.pl \
        -T combine \
        -S fastx \
        -o fastx_report.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        fastx_results.txt
    """
}