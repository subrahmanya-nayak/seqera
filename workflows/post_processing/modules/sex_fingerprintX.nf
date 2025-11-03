process SEX_FINGERPRINT_X {
    label 'perl'
    label 'default'

    input:
    path(sample2qfn)
    path(chrX_het_fingerprint_b38)
    path(assay2sample)
    path(quant_files_ch)


    output:
    path("results/expression_qc/fingerprint/sample2chrXHetFingerprint.txt"), emit: sex_fingerprintX

    script:
    """
    mkdir -p results/expression_qc/fingerprint
    generateSample2FingerprintFileForHapmapQuantDir.pl \
        -s \
        -f ${chrX_het_fingerprint_b38} \
        -d ${params.postprocessing.sex_fingerprintX.minReadDepth} \
        -l ${sample2qfn} \
        -i ${params.postprocessing.sex_fingerprintX.maxImbalance} \
        -m ${assay2sample} \
        -r results \
        -o results/expression_qc/fingerprint/sample2chrXHetFingerprint.txt
    """
}