process FQTOOLS_KMER {
    label 'fqtools'
    label 'fqtools_kmer'

    input:
    tuple val(sample_id), path(reads1), path(reads2)
    path(fqtools_cfg_env)
    path(fqtools_cfg_arg)

    output:
    tuple path("${sample_id}_1_kmer.txt"),
              path("${sample_id}_2_kmer.txt"),
              emit: kmer_reports

    script:
    """
    run_fqtools.pl \
        -T kmer \
        -o ${sample_id}_1_kmer.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        -n 6 \
        ${reads1}

    run_fqtools.pl \
        -T kmer \
        -o ${sample_id}_2_kmer.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        -n 6 \
        ${reads2}
    """
}

process FQTOOLS_COMBINE_KMER {
    label 'fqtools'
    label 'fqtools_combine_kmer'

    input:
    path(kmer_reports)
    path(fqtools_cfg_env)
    path(fqtools_cfg_arg)

    output:
    path("kmer_report.txt")

    script:
    """
    find ./* -name "*kmer.txt" > kmer_results.txt
    run_fqtools.pl \
        -T combine \
        -S kmer \
        -o kmer_report.txt \
        -c ${fqtools_cfg_env} \
        -C ${fqtools_cfg_arg} \
        kmer_results.txt
    """
}