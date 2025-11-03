process REPORT_COMBINED_ODDITY_COUNTS {
    label 'perl'
    label 'report_combined_oddity_counts'

    input:
    path(raw_oddity_counts)
    path(gene2type)
    path(gene2title)
    path(gene2names)
    path(name2gene)
    path(gene2loc)
    path(gene_gff)
    path(std_gene_gff)
    path(report_counts_cfg_env)

    output:
    path("raw_counts/*")

    script:
    """
    mkdir -p oddity_counts
    mv *.txt.gz* oddity_counts
    mkdir -p raw_counts
    report_combined_oddity_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/mito_oddities.txt \
        -O raw_counts/mito_oddity_stats.txt \
        -k -nuclear,-rRNA \
        oddity_counts

    report_combined_oddity_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/nuclear_oddities.txt \
        -O raw_counts/nuclear_oddity_stats.txt \
        -k -mito,-rRNA \
        oddity_counts
    
    """
}
