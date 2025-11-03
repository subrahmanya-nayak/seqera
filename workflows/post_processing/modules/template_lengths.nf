process TEMPLATE_LENGTHS {
    label 'note_warn'
    label 'default'

    input:
    path(template_lengths)
    path(assay2sample)
    path(assay2info)
    path(meta_data)
    path(genome_aliases)

    output:
    path("results/meta_data/QC_tlen_results.txt"), emit: template_lengths

    script:
    """
    mkdir -p results
    mkdir -p results/alignment_QC
    mv template_lengths.txt results/alignment_QC
    mkdir -p results/meta_data
    mv assay* results/meta_data
    mv meta_data.txt results/meta_data
    generate_template_length_note_warn.pl ./results
    """
}
