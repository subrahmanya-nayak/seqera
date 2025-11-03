process REPORT_SIMPLE {
    label 'perl'
    label 'report_simple'

    input:
    path(raw_counts)
    path(gene2type)
    path(gene2title)
    path(gene2names)
    path(name2gene)
    path(gene2loc)
    path(gene_gff)
    path(std_gene_gff)
    path(report_simple_cfg_env)

    output:
    tuple path("raw_counts/simplistic_assay_level_rpm.txt"),
        path("raw_counts/simplistic_sample_level_rpm.txt"),
        path("raw_counts/simplistic_assay_level_counts.txt"),
        path("raw_counts/simplistic_sample_level_counts.txt")

    script:
    """
    mkdir -p counts
    mv *_counts.txt counts
    for file in counts/*_counts.txt; do
        sample=\$(basename "\$file" _counts.txt)
        echo -e "\$sample\t\$sample"
    done > assay2sample.txt

    report_simple_rpm.pl \
        -C ${report_simple_cfg_env} \
        -o raw_counts/simplistic_assay_level_rpm.txt \
        counts

    report_simple_rpm.pl \
        -C ${report_simple_cfg_env} \
        -o raw_counts/simplistic_sample_level_rpm.txt \
        -a ${params.reporting.report_simple.a_rpm} \
        counts

    report_simple_rpm.pl \
        -C ${report_simple_cfg_env} \
        -o raw_counts/simplistic_assay_level_counts.txt \
        -c \
        counts
    
    report_simple_rpm.pl \
        -C ${report_simple_cfg_env} \
        -o raw_counts/simplistic_sample_level_counts.txt \
        -a ${params.reporting.report_simple.a_counts} \
        counts
    """
}