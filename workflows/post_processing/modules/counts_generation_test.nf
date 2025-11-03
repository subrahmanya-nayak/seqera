process COUNTS_GENERATION_TEST {
    label 'counts_gen'
    label 'counts_gen_merge'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.1"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.1"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.1"), emit: counts_gen

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.1
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.1
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.1 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.1 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam}

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads

    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.1
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.1 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.1 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.1
    """
}

process COUNTS_GENERATION_MERGE_TEST {
    label 'counts_gen'
    label 'counts_gen_merge'

    input:
    tuple val(sample_id),
        path(unique_counts),
        path(multiple_counts)
    path(counts_gen_cfg_env)

    output:
    path("raw_counts/raw/${sample_id}_counts.txt"), emit: raw_counts

    script:
    """
    mkdir counts
    mv *_counts.* counts
    run_bam2simple_counts.pl \
        -T merge_results \
        -o raw_counts/raw/${sample_id}_counts.txt \
        -c ${counts_gen_cfg_env} \
        counts
    """
}