process SEX_FINGERPRINT_Y {
    label 'fingerprinty'
    label 'default'

    input:
    path(sample2bam)
    path(chrY_fingerprint_b38)
    path(assay2sample)
    path(assay2info)
    path(genome_aliases)
    path(bam_files_ch)


    output:
    path("results/expression_qc/fingerprint/sample2chrYFingerprint.txt"), emit: sex_fingerprintY

    script:
    """
    mkdir -p results/expression_qc/fingerprint
    mkdir meta_data
    cp assay2sample.txt meta_data/
    cp assay2info.txt meta_data/
    generateSample2FingerprintFileFromBAMs.pl \
        -s \
        -f ${chrY_fingerprint_b38} \
        -d ${params.postprocessing.sex_fingerprintY.minReadDepth} \
        -l ${sample2bam} \
        -e '' \
        -i ${params.postprocessing.sex_fingerprintY.maxImbalance} \
        -m ${assay2sample} \
        -r results \
        -o results/expression_qc/fingerprint/sample2chrYFingerprint.txt
    """
}