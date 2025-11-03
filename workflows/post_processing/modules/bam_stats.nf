process BAM_FLAGSTAT {
    label 'runbamtools'
    label 'bam_flagstat'

    input:
    tuple val(sample_id), path(bam)
    path(bam_stats_flagstat_cfg_env)

    output:
    path("flagstat/${sample_id}/${sample_id}.txt"), emit: flagstat_logs

    script:
    """
    mkdir -p flagstat
    echo ${params.postprocessing.bam_stats.flagstat.cfg_env}
    run_bamtools.pl \
        -T flagstat \
        -o flagstat/${sample_id}/${sample_id}.txt \
        -c ${bam_stats_flagstat_cfg_env} \
        -N ${sample_id} \
        $bam
    """
}

process FLAGSTAT_COMBINE {
    label 'runbamtools'
    label 'flagstat_combine'

    input:
    path(flagstat_logs)
    path(bam_stats_flagstat_cfg_env)

    output:
    path("alignment_QC/combined_flagstat.txt")

    script:
    """
    mkdir -p alignment_QC
    find ./* -name "*.txt" > flagstat.txt
    run_bamtools.pl \
        -T combine \
        -o alignment_QC/combined_flagstat.txt \
        -c ${bam_stats_flagstat_cfg_env} \
        -S flagstat \
        flagstat.txt
    """
}

process BAM_TLEN {
    label 'runbamtools'
    label 'bam_tlen'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(bam_stats_tlen_cfg_env)

    output:
    path("tlen/${sample_id}/${sample_id}.txt"), emit: tlen_logs

    script:
    """
    mkdir -p tlen
    run_bamtools.pl \
        -T tlen \
        -o tlen/${sample_id}/${sample_id}.txt \
        -c ${bam_stats_tlen_cfg_env} \
        -N ${sample_id} \
        $bam
    """
}

process TLEN_COMBINE {
    label 'runbamtools'
    label 'tlen_combine'
    
    input:
    path(tlen_logs)
    path(bam_stats_tlen_cfg_env)

    output:
    path("alignment_QC/template_lengths.txt"), emit: template_lengths

    script:
    """
    if [ ! -d alignment_QC ]; then
        mkdir -p alignment_QC
    fi
    find ./* -name "*.txt" > tlen.txt
    run_bamtools.pl \
        -T combine \
        -o alignment_QC/template_lengths.txt \
        -c ${bam_stats_tlen_cfg_env} \
        -S tlen \
        tlen.txt
    """
    
}

process BAM_DUP_COUNT {
    label 'runbamtools'
    label 'bam_dup_count'

    input:
    tuple val(sample_id), path(bam)
    path(bam_stats_dupcount_cfg_env)

    output:
    path("dup_count/${sample_id}/${sample_id}_dup_count.txt"), emit: dup_logs

    script:
    """
    mkdir -p dup_count/${sample_id}
    run_bamtools.pl \
        -T dup_count \
        -o dup_count/${sample_id}/${sample_id}_dup_count.txt \
        -c ${bam_stats_dupcount_cfg_env} \
        -N ${sample_id} \
        $bam
    """
}

process DUP_COUNT_COMBINE {
    label 'runbamtools'
    label 'dup_count_combine'

    input:
    path(dup_logs)
    path(bam_stats_dupcount_cfg_env)
    
    output:
    path("alignment_QC/dup_counts.txt")

    script:
    """
    if [ ! -d alignment_QC ]; then
        mkdir -p alignment_QC
    fi
    find ./* -name "*.txt" > dup_counts.txt
    run_bamtools.pl \
        -T combine \
        -o alignment_QC/dup_counts.txt \
        -c ${bam_stats_dupcount_cfg_env} \
        -S dup_count \
        dup_counts.txt
    """
}

