process SEX_INFERENCE {
    label 'fingerprinty'
    label 'default'


    input:
    path(sex_fingerprintX_ch)
    path(sex_fingerprintY_ch)
    path(simplistic_sample_level_rpm)
    path(genome_aliases)


    output:
    path("results/expression_qc/sex/sample_level_sex_inference.txt"), emit: sex_inference

    script:
    """
    mkdir -p results/expression_qc/sex
    generateSampleLevelSexInferenceFile.pl \
        -s \
        -a ${sex_fingerprintX_ch} \
        -d ${sex_fingerprintY_ch} \
        -b ${simplistic_sample_level_rpm} \
        -r results \
        -o results/expression_qc/sex/sample_level_sex_inference.txt \
    """
}