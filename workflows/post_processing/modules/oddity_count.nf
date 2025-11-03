process ODDITY_COUNT_SPLIT {
    label 'oddity_count'
    label 'oddity_count_resources'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path(oddity_count_cfg_env)
    path(oddity_count_cfg_arg)


    output:
    tuple val(sample_id), path("split/${sample_id}/split_1.sam.gz"), emit: oddity_count_split

    script:
    """
    mkdir -p split/${sample_id}

    run_oddity_counts.pl \
        -T split \
        -q \
        -o split/${sample_id} \
        -c ${oddity_count_cfg_env} \
        -C ${oddity_count_cfg_arg} \
        -n ${params.postprocessing.oddity_count.oddity_count_split.num_split} \
        -M ${params.postprocessing.oddity_count.oddity_count_split.m} \
        ${bam}
    """
}

process ODDITY_COUNT_XT_INDEX {
    label 'oddity_count'
    label 'oddity_count_resources'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path(oddity_count_cfg_env)
    path(oddity_count_cfg_arg)

    output:
    tuple val(sample_id), path("xt_index/${sample_id}/${sample_id}.xt_index.cdb"), emit: oddity_count_xt_index

    script:
    """
    mkdir -p xt_index/${sample_id}

    run_oddity_counts.pl \
        -T xt_index \
        -o xt_index/${sample_id}/${sample_id}.xt_index.cdb \
        -c ${oddity_count_cfg_env} \
        -C ${oddity_count_cfg_arg} \
        ${bam}
    """
}


process ODDITY_COUNT_COUNT {
    label 'oddity_count'
    label 'oddity_count_resources'

    input:
    tuple val(sample_id), path(split_sam), path(xt_index)
    path(gene_gff)
    path(oddity_count_cfg_env)
    path(oddity_count_cfg_arg)

    output:
    tuple val(sample_id), path("count/${sample_id}"), emit: oddity_count_count

    script:
    """
    mkdir -p count/${sample_id}

    run_oddity_counts.pl \
        -T count \
        -o count/${sample_id}/count.1 \
        -c ${oddity_count_cfg_env} \
        -C ${oddity_count_cfg_arg} \
        -M ${params.postprocessing.oddity_count.oddity_count_count.min_mapq} \
        -g ${gene_gff} \
        -x ${xt_index} \
        ${split_sam}
    """
}

process ODDITY_COUNT_MERGE_COUNTS {
    label 'oddity_count'
    label 'oddity_count_resources'

    input:
    tuple val(sample_id), path(count_dir)
    path(oddity_count_cfg_env)
    path(oddity_count_cfg_arg)

    output:
    path("raw_oddity/*"), emit: oddity_count_merge_counts

    script:
    """
    mkdir -p raw_oddity

    run_oddity_counts.pl \
        -T merge_counts \
        -o raw_oddity/${sample_id}.txt \
        -c ${oddity_count_cfg_env} \
        -C ${oddity_count_cfg_arg} \
        ${count_dir}
    """
}