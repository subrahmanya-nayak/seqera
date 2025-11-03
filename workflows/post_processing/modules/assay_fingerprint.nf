process ASSAY_FINGERPRINT {
    label 'perl'
    label 'default'

    input:
    path(sample2qfn)
    path(fingerprint001_b38)
    path(quant_files_ch)


    output:
    path("results/expression_qc/fingerprint/assay2fingerprint.txt"), emit: assay_fingerprint

    script:
    """
    mkdir -p results/expression_qc/fingerprint
    generateAssay2FingerprintFileForHapmapQuantDir.pl \
        -s \
        -f ${fingerprint001_b38} \
        -d ${params.postprocessing.assay_fingerprint.minReadDepth} \
        -l ${sample2qfn} \
        -i ${params.postprocessing.assay_fingerprint.maxImbalance} \
        -o results/expression_qc/fingerprint/assay2fingerprint.txt
    """
}