process BASE_QUALITY {
    label 'note_warn'
    label 'default'

    input:
    path(fastx_report)
    path(assay2sample)
    path(assay2info)
    path(meta_data)
    path(genome_aliases)
    val(classpath)

    output:
    path("results/meta_data/QC_basequality_results.txt"), emit: base_quality
    path("results/expression_qc/fastq/assay2baseQualityQCMetrics.txt")

    script:
    """
    mkdir -p results/fastq_QC
    mv fastx_report.txt results/fastq_QC
    mkdir -p results/meta_data
    mv assay* results/meta_data
    mv meta_data.txt results/meta_data
    mkdir -p results/expression_qc
    mkdir -p results/expression_qc/fastq

    java -cp ${classpath} \
        BaseQualityQCCalculator \
        results/fastq_QC/fastx_report.txt \
        results/expression_qc/fastq/assay2baseQualityQCMetrics.txt \
        50 -1 -1

    generate_base_quality_note_warn.pl -v ./results
    """
}

