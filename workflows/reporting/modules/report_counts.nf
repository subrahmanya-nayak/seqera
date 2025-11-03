process REPORT_COUNTS {
    label 'perl'
    label 'report_counts'

    input:
    path(raw_counts)
    path(gene2type)
    path(gene2title)
    path(gene2names)
    path(name2gene)
    path(gene2loc)
    path(gene_gff)
    path(std_gene_gff)
    path(report_counts_cfg_env)

    output:
    path("raw_counts/*"), emit: report_counts
    path("raw_counts/gene_plus_count_totals.txt"), emit: gene_plus_counts
    path("raw_counts/gene_count_totals.txt"), emit: gene_count_totals

    script:
    """
    mkdir -p counts
    mv *_counts.txt counts
    mkdir -p raw_counts
    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/combined_gene_counts.txt \
        -O raw_counts/gene_count_totals.txt \
        -t "Gene" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/combined_gene_plus_counts.txt \
        -O raw_counts/gene_plus_count_totals.txt \
        -t "Novel_Exon_Gene" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/combined_junction_counts.txt \
        -O raw_counts/junction_count_totals.txt \
        -t "Junction" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/combined_exon_counts.txt \
        -O raw_counts/exon_count_totals.txt \
        -t "Exon" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/mito_combined_gene_counts.txt \
        -t "Gene" \
        -k "-nuclear,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/mito_combined_gene_plus_counts.txt \
        -t "Novel_Exon_Gene" \
        -k "-nuclear,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/mito_combined_junction_counts.txt \
        -t "Junction" \
        -k "-nuclear,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/mito_combined_exon_counts.txt \
        -t "Exon" \
        -k "-nuclear,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/rollup_mito \
        -t "Rollup" \
        -k "-nuclear,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/nuclear_combined_gene_counts.txt \
        -t "Gene" \
        -k "-mito,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/nuclear_combined_gene_plus_counts.txt \
        -t "Novel_Exon_Gene" \
        -k "-mito,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/nuclear_combined_junction_counts.txt \
        -t "Junction" \
        -k "-mito,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/nuclear_combined_exon_counts.txt \
        -t "Exon" \
        -k "-mito,-rRNA" \
        counts

    report_combined_counts.pl \
        -C ${report_counts_cfg_env} \
        -o raw_counts/rollup_nuclear \
        -t "Rollup" \
        -k "-mito,-rRNA" \
        counts
    """
}
