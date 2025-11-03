process GENE_CLASS_WARN {
    label 'fingerprinty'
    label 'default'

    input:
    path gene_plus_count_totals   // e.g. gene_plus_count_totals.txt
    path gene_count_totals        // e.g. gene_count_totals.txt
    path meta_data                // e.g. meta_data.txt and/or meta_data directory contents
    path assay2sample
    path assay2info
    path genome_aliases

    output:
    path("results/meta_data/QC_gene_class_results.txt"), emit: gene_class_warn

    script:
    """
    # Create the required directory structure
    mkdir -p results
    mkdir -p results/raw_counts
    mkdir -p results/meta_data

    mv ${gene_plus_count_totals} results/raw_counts/gene_plus_count_totals.txt
    mv ${gene_count_totals} results/raw_counts/gene_count_totals.txt

    cp ${meta_data} results/meta_data/meta_data.txt
    mv ${assay2sample} results/meta_data/assay2sample.txt
    mv ${assay2info} results/meta_data/assay2info.txt
    cp ${genome_aliases} results/meta_data/genome_aliases.txt

    generate_gene_class_note_warn.pl ./results
    """
}

