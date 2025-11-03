process ANCESTRY_NOTE_WARN {
    label 'note_warn'
    label 'default'

    input:
    path(structure_outfile)
    path(assay2sample)
    path(assay2info)
    path(meta_data)
    path(genome_aliases)
    path(modelParamsFile)
    path(ethnicityToModelMappingFile)
    path(zToPFile)

    output:
    path("results/meta_data/QC_ancestry_results.txt")

    script:
    """
    mkdir -p results
    mkdir -p results/meta_data
    mv assay* results/meta_data
    mv meta_data.txt results/meta_data
    mkdir -p results/expression_qc
    mkdir -p results/expression_qc/ancestry/
    mv ${structure_outfile} results/expression_qc/ancestry/
    
    generate_ancestry_note_warn.pl ./results
    """
}

