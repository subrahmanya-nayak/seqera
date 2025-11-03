process SAMPLE_FINGERPRINT {
    label 'perl'
    label 'default'

    input:
    path(sample2qfn)
    path(fingerprint001_b38)
    path(assay2sample)
    path(quant_files_ch)


    output:
    path("results/expression_qc/fingerprint/sample2fingerprint.txt"), emit: sample_fingerprint

    script:
    """
    mkdir -p results/expression_qc/fingerprint
    generateSample2FingerprintFileForHapmapQuantDir.pl \
        -s \
        -f ${fingerprint001_b38} \
        -d ${params.postprocessing.sample_fingerprint.minReadDepth} \
        -l ${sample2qfn} \
        -i ${params.postprocessing.sample_fingerprint.maxImbalance} \
        -m ${assay2sample} \
        -r results \
        -o results/expression_qc/fingerprint/sample2fingerprint.txt
    """
}