process SEX_NOTE_WARN {
    label 'note_warn'
    label 'default'

    input:
    path(meta_data)
    path(assay2sample)
    path(sex_inference)
    path(sex_fingerprintX_ch)
    path(sex_fingerprintY_ch)
    path(sample2qfn)
    path(sample2bam)
    path(genome_aliases)
    path(chrX_het_fingerprint_b38)
    path(chrY_fingerprint_b38)

    output:
    path("results/meta_data/QC_sex_results.txt")

    script:
    """
    mkdir -p results
    mkdir -p results/meta_data
    mv ${meta_data} results/meta_data
    mv ${assay2sample} results/meta_data
    mkdir -p results/expression_qc
    mkdir -p results/expression_qc/sex/
    mv ${sex_inference} results/expression_qc/sex/
    mkdir -p results/expression_qc/fingerprint
    mv ${sex_fingerprintX_ch} results/expression_qc/fingerprint
    mv ${sex_fingerprintY_ch} results/expression_qc/fingerprint
    mkdir -p results/hapmap_quant
    mv ${sample2qfn} results/hapmap_quant
    mv ${sample2bam} results

    generate_sex_note_warn.pl -v ./results
    """
}

