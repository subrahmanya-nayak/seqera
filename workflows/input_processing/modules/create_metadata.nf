process CREATE_METADATA {
    label 'bias_testing'
    label 'default'
    
    input:
    val(sample_ids)
    path(meta_data)

    output:
    path("assay2sample.txt"), emit: assay2sample
    path("assay2info.txt"), emit: assay2info
    path("meta_data.txt"), emit: meta_data

    script:
    """
    echo "[DEBUG] CREATE_METADATA: Received meta_data file:"
    head -n 5 ${meta_data}

    # Join sample IDs into comma-separated list
    sample_ids_str=\$(echo ${sample_ids.join(',')})
    echo "[DEBUG] CREATE_METADATA: Joined sample_ids_str: \$sample_ids_str"
    echo "[DEBUG] Running R script: create_metadata.R '\$sample_ids_str' '${meta_data}'"

    # Actually run it
    create_metadata.R "\$sample_ids_str" "${meta_data}" 2>&1 | tee create_metadata.log

    echo "[DEBUG] Output meta_data.txt preview:"
    [ -f meta_data.txt ] && head -n 5 meta_data.txt || echo "meta_data.txt not created"

    echo "[DEBUG] Output files in current directory:"
    ls -lh

    """
}
