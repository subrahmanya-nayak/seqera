process COUNTS_GENERATION1 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.1"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.1"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.1"), emit: counts_gen1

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
        -r "chr1:1-248956422" \
        -O human_count_${sample_id}/multi_reads/multi_reads.1 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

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
        human_count_${sample_id}/setup_multiple/mreads.1 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION2 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.2"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.2"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.2"), emit: counts_gen2

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.2
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.2
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.2 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr2:1-242193529" \
        -O human_count_${sample_id}/multi_reads/multi_reads.2 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.2
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.2
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.2 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.2 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.2 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION3 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.3"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.3"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.3"), emit: counts_gen3

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.3
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.3
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.3 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr3:1-198295559" \
        -O human_count_${sample_id}/multi_reads/multi_reads.3 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.3
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.3
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.3 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.3 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.3 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION4 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.4"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.4"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.4"), emit: counts_gen4

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.4
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.4
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.4 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr4:1-190214555" \
        -O human_count_${sample_id}/multi_reads/multi_reads.4 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.4
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.4
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.4 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.4 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.4 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION5 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.5"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.5"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.5"), emit: counts_gen5

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.5
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.5
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.5 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr5:1-181538259" \
        -O human_count_${sample_id}/multi_reads/multi_reads.5 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.5
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.5
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.5 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.5 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.5 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION6 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.6"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.6"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.6"), emit: counts_gen6

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.6
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.6
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.6 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr6:1-170805979" \
        -O human_count_${sample_id}/multi_reads/multi_reads.6 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.6
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.6
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.6 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.6 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.6 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION7 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.7"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.7"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.7"), emit: counts_gen7

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.7
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.7
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.7 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr7:1-159345973" \
        -O human_count_${sample_id}/multi_reads/multi_reads.7 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.7
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.7
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.7 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.7 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.7 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION8 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.8"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.8"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.8"), emit: counts_gen8

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.8
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.8
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.8 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr8:1-145138636" \
        -O human_count_${sample_id}/multi_reads/multi_reads.8 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.8
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.8
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.8 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.8 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.8 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION9 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.9"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.9"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.9"), emit: counts_gen9

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.9
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.9
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.9 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr9:1-138394717" \
        -O human_count_${sample_id}/multi_reads/multi_reads.9 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.9
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.9
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.9 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.9 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.9 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION10 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.10"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.10"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.10"), emit: counts_gen10

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.10
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.10
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.10 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr10:1-133797422" \
        -O human_count_${sample_id}/multi_reads/multi_reads.10 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.10
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.10
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.10 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.10 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.10 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION11 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.11"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.11"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.11"), emit: counts_gen11

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.11
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.11
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.11 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr11:1-135086622" \
        -O human_count_${sample_id}/multi_reads/multi_reads.11 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.11
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.11
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.11 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.11 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.11 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION12 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.12"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.12"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.12"), emit: counts_gen12

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.12
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.12
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.12 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr12:1-133275309" \
        -O human_count_${sample_id}/multi_reads/multi_reads.12 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.12
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.12
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.12 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.12 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.12 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION13 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.13"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.13"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.13"), emit: counts_gen13

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.13
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.13
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.13 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr13:1-114364328" \
        -O human_count_${sample_id}/multi_reads/multi_reads.13 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.13
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.13
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.13 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.13 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.13 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION14 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.14"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.14"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.14"), emit: counts_gen14

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.14
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.14
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.14 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr14:1-107043718" \
        -O human_count_${sample_id}/multi_reads/multi_reads.14 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.14
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.14
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.14 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.14 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.14 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION15 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.15"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.15"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.15"), emit: counts_gen15

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.15
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.15
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.15 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr15:1-101991189" \
        -O human_count_${sample_id}/multi_reads/multi_reads.15 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.15
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.15
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.15 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.15 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.15 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION16 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.16"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.16"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.16"), emit: counts_gen16

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.16
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.16
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.16 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr16:1-90338345" \
        -O human_count_${sample_id}/multi_reads/multi_reads.16 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.16
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.16
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.16 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.16 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.16 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION17 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.17"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.17"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.17"), emit: counts_gen17

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.17
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.17
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.17 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr17:1-83257441" \
        -O human_count_${sample_id}/multi_reads/multi_reads.17 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.17
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.17
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.17 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.17 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.17 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION18 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.18"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.18"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.18"), emit: counts_gen18

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.18
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.18
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.18 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr18:1-80373285" \
        -O human_count_${sample_id}/multi_reads/multi_reads.18 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.18
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.18
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.18 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.18 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.18 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION19 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.19"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.19"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.19"), emit: counts_gen19

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.19
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.19
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.19 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr19:1-58617616" \
        -O human_count_${sample_id}/multi_reads/multi_reads.19 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.19
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.19
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.19 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.19 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.19 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION20 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.20"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.20"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.20"), emit: counts_gen20

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.20
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.20
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.20 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr20:1-64444167" \
        -O human_count_${sample_id}/multi_reads/multi_reads.20 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.20
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.20
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.20 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.20 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.20 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION21 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.21"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.21"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.21"), emit: counts_gen21

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.21
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.21
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.21 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr21:1-46709983" \
        -O human_count_${sample_id}/multi_reads/multi_reads.21 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.21
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.21
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.21 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.21 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.21 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION22 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.22"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.22"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.22"), emit: counts_gen22

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.22
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.22
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.22 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chr22:1-50818468" \
        -O human_count_${sample_id}/multi_reads/multi_reads.22 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.22
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.22
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.22 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.22 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.22 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION23 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.23"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.23"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.23"), emit: counts_gen23

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.23
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.23
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.23 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chrM:1-16569" \
        -O human_count_${sample_id}/multi_reads/multi_reads.23 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.23
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.23
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.23 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.23 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.23 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION24 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.24"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.24"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.24"), emit: counts_gen24

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.24
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.24
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.24 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chrX:1-156040895" \
        -O human_count_${sample_id}/multi_reads/multi_reads.24 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.24
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.24
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.24 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.24 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.24 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION25 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.25"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.25"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.25"), emit: counts_gen25

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.25
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.25
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.25 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "chrY:1-57227415" \
        -O human_count_${sample_id}/multi_reads/multi_reads.25 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.25
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.25
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.25 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.25 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.25 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION26 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.26"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.26"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.26"), emit: counts_gen26

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.26
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.26
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.26 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "NW_003315905.1:1-182439;NW_003315906.1:1-110268;NW_003315907.2:1-366580;NW_003315908.1:1-143390;NW_003315909.1:1-123821;NW_003315913.1:1-180671;NW_003315914.1:1-164536;NW_003315915.1:1-376187;NW_003315917.2:1-1612928;NW_003315918.1:1-101241;NW_003315919.1:1-173459;NW_003315920.1:1-82728;NW_003315921.1:1-124736;NW_003315922.2:1-119183;NW_003315928.1:1-162988;NW_003315929.1:1-71551;NW_003315930.1:1-171286;NW_003315931.1:1-60032;NW_003315934.1:1-179254;NW_003315935.1:1-309802;NW_003315936.1:1-154407;NW_003315938.1:1-120804;NW_003315939.2:1-169178;NW_003315940.1:1-184319;NW_003315941.1:1-138655;NW_003315942.2:1-152874;NW_003315943.1:1-296527;NW_003315944.2:1-388773;NW_003315945.1:1-192462;NW_003315946.1:1-89672;NW_003315952.3:1-375691;NW_003315953.2:1-133151;NW_003315954.1:1-223995;NW_003315955.1:1-90219;NW_003315956.1:1-289831;NW_003315957.1:1-104552;NW_003315958.1:1-167950;NW_003315959.1:1-164789;NW_003315960.1:1-198278;NW_003315961.1:1-159547;NW_003315962.1:1-385657;NW_003315963.1:1-155864;NW_003315964.2:1-170222;NW_003315965.1:1-188024;NW_003315966.2:1-128386;NW_003315967.2:1-63917;NW_003315968.2:1-201197;NW_003315969.2:1-74653;NW_003315970.2:1-116689;NW_003315971.2:1-162811;NW_003315972.2:1-96924;NW_003571033.2:1-96131;NW_003571036.1:1-226852;NW_003571049.1:1-167313;NW_003571050.1:1-408271;NW_003571054.1:1-987716;NW_003571055.2:1-729520;NW_003571056.2:1-1064304;NW_003571057.2:1-1091841;NW_003571058.2:1-1066390;NW_003571059.2:1-1002683;NW_003571060.1:1-987100;NW_003571061.2:1-796479;NW_003871060.2:1-173151;NW_003871073.1:1-200998;NW_003871074.1:1-191409;NW_003871091.1:1-278131;NW_003871092.1:1-70345;NW_003871093.1:1-88070;NW_004166862.2:1-185823;NW_004504305.1:1-74013;NW_009646194.1:1-186494;NW_009646195.1:1-166200;NW_009646196.1:1-122022;NW_009646197.1:1-451168;NW_009646198.1:1-305979;NW_009646199.1:1-139087;NW_009646200.1:1-268330;NW_009646201.1:1-330164;NW_009646202.1:1-277797;NW_009646203.1:1-108875;NW_009646204.1:1-211377;NW_009646205.1:1-35455;NW_009646206.1:1-370917;NW_009646207.1:1-156562;NW_009646208.1:1-153027;NW_009646209.1:1-101150;NW_011332687.1:1-460100;NW_011332688.1:1-305542;NW_011332689.1:1-208149;NW_011332690.1:1-365499;NW_011332691.1:1-415308;NW_011332692.1:1-14347;NW_011332693.1:1-85284;NW_011332694.1:1-420164;NW_011332695.1:1-203552;NW_011332696.1:1-541038;NW_011332697.1:1-86533;NW_011332698.1:1-206320;NW_011332699.1:1-356766;NW_011332700.1:1-148762;NW_011332701.1:1-4998962" \
        -O human_count_${sample_id}/multi_reads/multi_reads.26 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.26
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.26
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.26 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.26 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.26 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION27 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.27"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.27"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.27"), emit: counts_gen27

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.27
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.27
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.27 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "NT_113793.3:1-209709;NT_113796.3:1-201709;NT_113888.1:1-191469;NT_113889.1:1-161147;NT_113891.3:1-4795265;NT_113901.1:1-182896;NT_113930.2:1-185591;NT_113948.1:1-92689;NT_113949.2:1-177381;NT_167208.1:1-164239;NT_167209.1:1-137718;NT_167211.2:1-176608;NT_167213.1:1-179198;NT_167214.1:1-161802;NT_167215.1:1-155397;NT_167218.1:1-179693;NT_167219.1:1-211173;NT_167220.1:1-15008;NT_167244.2:1-4672374;NT_167245.2:1-4604811;NT_167246.2:1-4677643;NT_167247.2:1-4827813;NT_167248.2:1-4606388;NT_167249.2:1-4929269;NT_167250.2:1-586476;NT_167251.2:1-1821992;NT_187361.1:1-175055;NT_187362.1:1-32032;NT_187363.1:1-127682;NT_187364.1:1-66860;NT_187365.1:1-40176;NT_187366.1:1-42210;NT_187367.1:1-176043;NT_187368.1:1-40745;NT_187369.1:1-41717;NT_187370.1:1-161471;NT_187371.1:1-153799;NT_187372.1:1-40062;NT_187373.1:1-38054;NT_187374.1:1-176845;NT_187375.1:1-39050;NT_187376.1:1-100316;NT_187377.1:1-194050;NT_187378.1:1-38115;NT_187379.1:1-39555;NT_187380.1:1-172810;NT_187381.1:1-43739;NT_187382.1:1-448248;NT_187383.1:1-1872759;NT_187384.1:1-280839;NT_187385.1:1-112551;NT_187386.1:1-150754;NT_187387.1:1-41543;NT_187388.1:1-179772;NT_187389.1:1-165050;NT_187390.1:1-42811;NT_187391.1:1-181920;NT_187392.1:1-103838;NT_187393.1:1-99375;NT_187394.1:1-73985;NT_187395.1:1-37240;NT_187396.1:1-2274;NT_187397.1:1-2165;NT_187398.1:1-1942;NT_187399.1:1-1472;NT_187400.1:1-21476;NT_187401.1:1-4416;NT_187402.1:1-1201;NT_187403.1:1-1444;NT_187404.1:1-2276;NT_187405.1:1-998;NT_187406.1:1-12399;NT_187407.1:1-37690;NT_187408.1:1-1179;NT_187409.1:1-2646;NT_187410.1:1-2489;NT_187411.1:1-1029;NT_187412.1:1-2145;NT_187413.1:1-2321;NT_187414.1:1-2140;NT_187415.1:1-2043;NT_187416.1:1-1445;NT_187417.1:1-981;NT_187418.1:1-1884;NT_187419.1:1-1361;NT_187420.1:1-392061;NT_187421.1:1-1233;NT_187422.1:1-1774;NT_187423.1:1-3920;NT_187424.1:1-92983;NT_187425.1:1-112505;NT_187426.1:1-4055;NT_187427.1:1-2415;NT_187428.1:1-2318;NT_187429.1:1-2186;NT_187430.1:1-1951;NT_187431.1:1-1300;NT_187432.1:1-22689;NT_187433.1:1-138126;NT_187434.1:1-5674" \
        -O human_count_${sample_id}/multi_reads/multi_reads.27 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.27
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.27
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.27 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.27 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.27 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION28 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.28"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.28"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.28"), emit: counts_gen28

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.8
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.28
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.28 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "NT_187435.1:1-8127;NT_187436.1:1-6361;NT_187437.1:1-5353;NT_187438.1:1-3253;NT_187439.1:1-1899;NT_187440.1:1-2983;NT_187441.1:1-2168;NT_187442.1:1-993;NT_187443.1:1-91309;NT_187444.1:1-1202;NT_187445.1:1-1599;NT_187446.1:1-1400;NT_187447.1:1-2969;NT_187448.1:1-1553;NT_187449.1:1-7046;NT_187450.1:1-31033;NT_187451.1:1-44474;NT_187452.1:1-4685;NT_187453.1:1-4513;NT_187454.1:1-6504;NT_187455.1:1-6158;NT_187456.1:1-3041;NT_187457.1:1-5796;NT_187458.1:1-1652;NT_187459.1:1-1040;NT_187460.1:1-1368;NT_187461.1:1-2699;NT_187462.1:1-1048;NT_187463.1:1-1428;NT_187464.1:1-1428;NT_187465.1:1-1026;NT_187466.1:1-1121;NT_187467.1:1-1803;NT_187468.1:1-2855;NT_187469.1:1-3530;NT_187470.1:1-8320;NT_187471.1:1-1048;NT_187472.1:1-1045;NT_187473.1:1-1298;NT_187474.1:1-2387;NT_187475.1:1-1537;NT_187476.1:1-1143;NT_187477.1:1-1880;NT_187478.1:1-1216;NT_187479.1:1-970;NT_187480.1:1-1788;NT_187481.1:1-1484;NT_187482.1:1-1750;NT_187483.1:1-1308;NT_187484.1:1-1658;NT_187485.1:1-971;NT_187486.1:1-1930;NT_187487.1:1-990;NT_187488.1:1-4215;NT_187489.1:1-1136;NT_187490.1:1-2656;NT_187491.1:1-1650;NT_187492.1:1-1451;NT_187493.1:1-2378;NT_187494.1:1-2805;NT_187495.1:1-7992;NT_187496.1:1-7642;NT_187497.1:1-157432;NT_187498.1:1-210658;NT_187499.1:1-168472;NT_187500.1:1-41891;NT_187501.1:1-66486;NT_187502.1:1-198735;NT_187503.1:1-93321;NT_187504.1:1-158759;NT_187505.1:1-148850;NT_187506.1:1-150742;NT_187507.1:1-27745;NT_187508.1:1-62944;NT_187509.1:1-40191;NT_187510.1:1-36723;NT_187511.1:1-79590;NT_187512.1:1-71251;NT_187513.1:1-186739;NT_187514.1:1-109528;NT_187515.1:1-354444;NT_187516.1:1-425601;NT_187517.1:1-256271;NT_187518.1:1-165834;NT_187519.1:1-911658;NT_187520.1:1-185285;NT_187521.1:1-50258;NT_187522.1:1-120616;NT_187523.1:1-161578;NT_187524.1:1-133041;NT_187525.1:1-136240;NT_187526.1:1-70887;NT_187527.1:1-174166;NT_187528.1:1-110099;NT_187529.1:1-223625;NT_187530.1:1-110395;NT_187531.1:1-138019;NT_187532.1:1-205312;NT_187533.1:1-173649;NT_187534.1:1-162429" \
        -O human_count_${sample_id}/multi_reads/multi_reads.28 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.28
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.28
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.28 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.28 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.28 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION29 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.29"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.29"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.29"), emit: counts_gen29

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.29
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.29
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.29 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "NT_187535.1:1-109187;NT_187536.1:1-248252;NT_187537.1:1-224108;NT_187538.1:1-113034;NT_187539.1:1-184404;NT_187540.1:1-220246;NT_187541.1:1-111943;NT_187542.1:1-119912;NT_187543.1:1-244096;NT_187544.1:1-158965;NT_187545.1:1-205944;NT_187546.1:1-131892;NT_187547.1:1-195710;NT_187548.1:1-179043;NT_187549.1:1-172708;NT_187550.1:1-126136;NT_187551.1:1-164558;NT_187552.1:1-197536;NT_187553.1:1-271782;NT_187554.1:1-152148;NT_187555.1:1-175808;NT_187556.1:1-870480;NT_187557.1:1-75005;NT_187558.1:1-157952;NT_187559.1:1-158166;NT_187560.1:1-209988;NT_187561.1:1-209586;NT_187562.1:1-1111570;NT_187563.1:1-126434;NT_187564.1:1-271455;NT_187565.1:1-292436;NT_187566.1:1-141812;NT_187567.1:1-374415;NT_187568.1:1-282736;NT_187569.1:1-132244;NT_187570.1:1-300230;NT_187571.1:1-305841;NT_187572.1:1-145606;NT_187573.1:1-158983;NT_187574.1:1-133535;NT_187575.1:1-36640;NT_187576.1:1-985506;NT_187577.1:1-624492;NT_187578.1:1-439082;NT_187579.1:1-181496;NT_187580.1:1-188315;NT_187581.1:1-186169;NT_187582.1:1-67707;NT_187583.1:1-204059;NT_187584.1:1-177092;NT_187585.1:1-296895;NT_187586.1:1-210133;NT_187587.1:1-238139;NT_187588.1:1-40090;NT_187589.1:1-76061;NT_187590.1:1-119498;NT_187591.1:1-56134;NT_187592.1:1-306913;NT_187593.1:1-180306;NT_187594.1:1-191684;NT_187595.1:1-169134;NT_187596.1:1-37287;NT_187597.1:1-103832;NT_187598.1:1-322166;NT_187599.1:1-180703;NT_187600.1:1-1351393;NT_187601.1:1-1511111;NT_187602.1:1-478999;NT_187603.1:1-327382;NT_187604.1:1-263054;NT_187605.1:1-244917;NT_187606.1:1-430880;NT_187607.1:1-2659700;NT_187608.1:1-232857;NT_187609.1:1-63982;NT_187610.1:1-134193;NT_187611.1:1-196688;NT_187612.1:1-178921;NT_187613.1:1-391357;NT_187614.1:1-2877074;NT_187615.1:1-235827;NT_187616.1:1-108763;NT_187617.1:1-167999;NT_187618.1:1-111737;NT_187619.1:1-43156;NT_187620.1:1-233762;NT_187621.1:1-52969;NT_187622.1:1-61734;NT_187623.1:1-118774;NT_187624.1:1-183433;NT_187625.1:1-58661;NT_187626.1:1-82692;NT_187627.1:1-143900;NT_187628.1:1-166743;NT_187629.1:1-259914;NT_187630.1:1-263666;NT_187631.1:1-101331;NT_187632.1:1-186262;NT_187633.1:1-304135;NT_187634.1:1-284869" \
        -O human_count_${sample_id}/multi_reads/multi_reads.29 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.29
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.29
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.29 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.29 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.29 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION30 {
    label 'counts_gen_merge'
    label 'counts_gen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(counts_gff)
    path(counts_gen_cfg_env)

    output:
    tuple path("human_count_${sample_id}/multi_reads/multi_reads.30"),
        path("human_count_${sample_id}/setup_multiple")
    tuple val(sample_id),
        path("human_count_${sample_id}/unique_counts/unique_counts.30"),
        path("human_count_${sample_id}/multiple_counts/multiple_counts.30"), emit: counts_gen30

    script:
    """
    tabix -p gff ${counts_gff}
    mkdir -p human_count_${sample_id}/unique_counts
    touch human_count_${sample_id}/unique_counts/unique_counts.30
    mkdir -p human_count_${sample_id}/multi_reads
    touch human_count_${sample_id}/multi_reads/multi_reads.30
    run_bam2simple_counts.pl \
        -T count_unique \
        -o human_count_${sample_id}/unique_counts/unique_counts.30 \
        -c ${counts_gen_cfg_env} \
        -q \
        -r "NT_187635.1:1-144206;NT_187636.1:1-248807;NT_187637.1:1-170399;NT_187638.1:1-157053;NT_187639.1:1-171027;NT_187640.1:1-204239;NT_187641.1:1-209512;NT_187642.1:1-155532;NT_187643.1:1-170698;NT_187644.1:1-184499;NT_187645.1:1-170680;NT_187646.1:1-162212;NT_187647.1:1-161218;NT_187648.1:1-214158;NT_187649.1:1-162896;NT_187650.1:1-378547;NT_187651.1:1-1144418;NT_187652.1:1-130957;NT_187653.1:1-190869;NT_187654.1:1-318687;NT_187655.1:1-136959;NT_187656.1:1-106711;NT_187657.1:1-214625;NT_187658.1:1-572349;NT_187659.1:1-196384;NT_187660.1:1-5161414;NT_187661.1:1-325800;NT_187662.1:1-137721;NT_187663.1:1-1423190;NT_187664.1:1-157099;NT_187665.1:1-174061;NT_187666.1:1-157710;NT_187667.1:1-274009;NT_187668.1:1-205194;NT_187669.1:1-170665;NT_187670.1:1-184516;NT_187671.1:1-190932;NT_187672.1:1-123111;NT_187673.1:1-170701;NT_187674.1:1-198005;NT_187675.1:1-282224;NT_187676.1:1-187935;NT_187677.1:1-189352;NT_187678.1:1-166540;NT_187679.1:1-555799;NT_187680.1:1-229282;NT_187681.1:1-218612;NT_187682.1:1-176103;NT_187683.1:1-186203;NT_187684.1:1-200773;NT_187685.1:1-170148;NT_187686.1:1-215732;NT_187687.1:1-170537;NT_187688.1:1-163458;NT_187689.1:1-197351;NT_187690.1:1-164170;NT_187691.1:1-165607;NT_187692.1:1-76752;NT_187693.1:1-1066800" \
        -O human_count_${sample_id}/multi_reads/multi_reads.30 \
        -d "${params.postprocessing.counts_gen.count_unique.d}" \
        -m ${params.postprocessing.counts_gen.count_unique.m} \
        -M ${params.postprocessing.counts_gen.count_unique.M} \
        -g ${counts_gff} \
        ${bam} > ${sample_id}_counts_generation.log 2>&1

    mkdir -p human_count_${sample_id}/setup_multiple
    run_bam2simple_counts.pl \
        -T setup_multiple \
        -o human_count_${sample_id}/setup_multiple \
        -c ${counts_gen_cfg_env} \
        -n ${params.postprocessing.counts_gen.setup_multiple.n} \
        -d ${params.postprocessing.counts_gen.setup_multiple.d} \
        human_count_${sample_id}/multi_reads > ${sample_id}_counts_generation.log 2>&1

    mv human_count_${sample_id}/setup_multiple/mreads.1 human_count_${sample_id}/setup_multiple/mreads.30
    mkdir -p human_count_${sample_id}/multiple_counts
    touch human_count_${sample_id}/multiple_counts/multiple_counts.30
    run_bam2simple_counts.pl \
        -T count_multiple \
        -o human_count_${sample_id}/multiple_counts/multiple_counts.30 \
        -c ${counts_gen_cfg_env} \
        -q \
        -O human_count_${sample_id}/multi_reads/multi_reads.30 \
        -d "${params.postprocessing.counts_gen.count_multiple.d}" \
        -m ${params.postprocessing.counts_gen.count_multiple.m} \
        -M ${params.postprocessing.counts_gen.count_multiple.M} \
        -g ${counts_gff} \
        human_count_${sample_id}/setup_multiple/mreads.30 > ${sample_id}_counts_generation.log 2>&1
    """
}

process COUNTS_GENERATION_MERGE {
    label 'counts_gen'
    label 'counts_gen_merge'

    input:
    tuple val(sample_id), path(unique_counts1), path(multiple_counts1)
    tuple val(sample_id), path(unique_counts2), path(multiple_counts2)
    tuple val(sample_id), path(unique_counts3), path(multiple_counts3)
    tuple val(sample_id), path(unique_counts4), path(multiple_counts4)
    tuple val(sample_id), path(unique_counts5), path(multiple_counts5)
    tuple val(sample_id), path(unique_counts6), path(multiple_counts6)
    tuple val(sample_id), path(unique_counts7), path(multiple_counts7)
    tuple val(sample_id), path(unique_counts8), path(multiple_counts8)
    tuple val(sample_id), path(unique_counts9), path(multiple_counts9)
    tuple val(sample_id), path(unique_counts10), path(multiple_counts10)
    tuple val(sample_id), path(unique_counts11), path(multiple_counts11)
    tuple val(sample_id), path(unique_counts12), path(multiple_counts12)
    tuple val(sample_id), path(unique_counts13), path(multiple_counts13)
    tuple val(sample_id), path(unique_counts14), path(multiple_counts14)
    tuple val(sample_id), path(unique_counts15), path(multiple_counts15)
    tuple val(sample_id), path(unique_counts16), path(multiple_counts16)
    tuple val(sample_id), path(unique_counts17), path(multiple_counts17)
    tuple val(sample_id), path(unique_counts18), path(multiple_counts18)
    tuple val(sample_id), path(unique_counts19), path(multiple_counts19)
    tuple val(sample_id), path(unique_counts20), path(multiple_counts20)
    tuple val(sample_id), path(unique_counts21), path(multiple_counts21)
    tuple val(sample_id), path(unique_counts22), path(multiple_counts22)
    //tuple val(sample_id), path(unique_counts23), path(multiple_counts23)
    tuple val(sample_id), path(unique_counts24), path(multiple_counts24)
    tuple val(sample_id), path(unique_counts25), path(multiple_counts25)
    tuple val(sample_id), path(unique_counts26), path(multiple_counts26)
    tuple val(sample_id), path(unique_counts27), path(multiple_counts27)
    tuple val(sample_id), path(unique_counts28), path(multiple_counts28)
    tuple val(sample_id), path(unique_counts29), path(multiple_counts29)
    tuple val(sample_id), path(unique_counts30), path(multiple_counts30)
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
        counts > ${sample_id}_counts_generation.log 2>&1
    """
}

