process ANCESTRY_PREDICTIONS {
    label 'perl'
    label 'ancestry'

    input:
    path(sample2qfn)
    path(quant_files_ch)
    path(assay2info)
    path(popAlleleFreqsDir)
    path(ancestry_scripts_dir)
    path(position_report)


    output:
    path("results/expression_qc/ancestry/ancestry_results_status.txt")
    path("results/expression_qc/ancestry/structure.outfile.txt"), emit: structure_outfile

    script:
    """
    mkdir -p results/expression_qc/ancestry
    mkdir -p results/hapmap_quant
    mv ${position_report} results/hapmap_quant
    mv ${quant_files_ch} results/hapmap_quant
    mv ${sample2qfn} results/hapmap_quant
    mkdir -p results/meta_data
    mv ${assay2info} results/meta_data
    mkdir -p results/tmp
    chmod -R u+x ancestry_predictions
    echo 'this is the current contents of the repo' 
    ls -lt results/*
    # Extract the last directory name from popAlleleFreqsDir
    popAlleleFreqsBaseName=\$(basename ${popAlleleFreqsDir})
    echo '\$popAllelleFreqsBaseName'
    generateAncestryPredictions.pl \
        -v \
        -b ${params.postprocessing.ancestry_predictions.genomeBuild} \
        -p \$popAlleleFreqsBaseName \
        -q results/hapmap_quant/sample2qfn.txt \
        -a results/meta_data/assay2info.txt \
        -o results/expression_qc/ancestry \
        -r results \
        -t results/tmp
    """
}
