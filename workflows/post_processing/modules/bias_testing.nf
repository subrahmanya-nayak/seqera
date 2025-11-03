process BIAS_TESTING_GET_GFF {
    label 'bias_testing'
    label 'default'

    input:
    path(gff_file)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("get_gff/"), emit: get_gff

    script:
    """
    run_3p_bias_testing.pl \
        -T get_gff \
        -o get_gff/xscript_gff. \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        -m ${params.postprocessing.bias_testing.get_gff.m} \
        -n ${params.postprocessing.bias_testing.get_gff.n} \
        ${gff_file} > bias_testing.log 2>&1
    """
}

process BIAS_TESTING_COUNT {
    label 'bias_testing'
    label 'default'

    input:
    tuple val(sample_id), path(bam), path(bai)
    path(get_gff)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("3p_bias/count/${sample_id}.xscript_gff.*"), emit: bias_counts

    script:
    """
    mkdir -p 3p_bias/count

    for i in {0..9}; do
    # Run the command for each xscript_gff file
    run_3p_bias_testing.pl \
        -T count \
        -o 3p_bias/count/${sample_id}.xscript_gff.\${i} \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        -N ${sample_id} \
        -n ${params.postprocessing.bias_testing.count.n} \
        -b "${params.postprocessing.bias_testing.count.b}" \
        ${get_gff}/xscript_gff.\${i} \
        ${bam} > ${sample_id}_bias_testing.log 2>&1
    done
    """
}

process BIAS_TESTING_COMBINE {
    label 'bias_testing'
    label 'default'

    input:
    path(bias_counts)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("alignment_QC/sample_3p_bias_data.txt"), emit: combine_counts

    script:
    """
    find ./* -name "*xscript_gff*" > bias_results.txt
    run_3p_bias_testing.pl \
        -T combine \
        -o alignment_QC/sample_3p_bias_data.txt \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        -m ${params.postprocessing.bias_testing.combine.m} \
        -n ${params.postprocessing.bias_testing.combine.n} \
        bias_results.txt > bias_testing.log 2>&1
    """
}

process BIAS_TESTING_SORT_COUNT {
    label 'bias_testing'
    label 'default'

    input:
    path(bias_counts)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("3p_bias/sort_count/*.sort_count.*"), emit: sort_counts

    script:
    """
    mkdir -p 3p_bias/sort_count
    sample_file=\$(ls *.xscript_gff.0 2>/dev/null | head -n 1)
    sample_id=\$(basename "\$sample_file" | cut -d'.' -f1)

    for i in {0..9}; do
    # Run the command for each xscript_gff file
    run_3p_bias_testing.pl \
        -T sort_counts \
        -o 3p_bias/sort_count/\${sample_id}.sort_count.\${i} \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        *.xscript_gff.\${i} > bias_testing.log 2>&1
    done
    """
}

process BIAS_TESTING_REASSORT_COUNTS {
    label 'bias_testing'
    label 'default'

    input:
    path(sort_counts)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("alignment_QC/sample_3p_sort_data.txt"), emit: reassort_counts

    script:
    """
    mkdir sort_results
    mv *sort_count* sort_results
    run_3p_bias_testing.pl \
        -T reassort_counts \
        -o alignment_QC/sample_3p_sort_data.txt \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        -n ${params.postprocessing.bias_testing.reassort_counts.n} \
        sort_results > bias_testing.log 2>&1
    """
}

process BIAS_TESTING_SLOPE {
    label 'bias_testing'
    label 'default'

    input:
    path(bias_counts)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("3p_bias/slopes/*.slope.*"), emit: slope_counts

    script:
    """
    mkdir -p 3p_bias/slopes
    sample_file=\$(ls *.xscript_gff.0 2>/dev/null | head -n 1)
    sample_id=\$(basename "\$sample_file" | sed -E 's/\\.xscript_gff\\.[0-9]+\$//')
   

    for i in {0..9}; do
    slope.R \
        \${sample_id}.xscript_gff.\${i} \
        3p_bias/slopes/\${sample_id}.slope.\${i} \
        ${params.postprocessing.bias_testing.slopes.m}
    done
    """
}

process BIAS_TESTING_REASSORT_SLOPES {
    label 'bias_testing'
    label 'default'

    input:
    path(slope_counts)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("3p_bias/reassort_slopes/*"), emit: reassort_slopes

    script:
    """
    mkdir slope_results
    mv *.slope.* slope_results
    mkdir -p 3p_bias/reassort_slopes
    run_3p_bias_testing.pl \
        -T reassort_slopes \
        -o 3p_bias/reassort_slopes \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        -n ${params.postprocessing.bias_testing.reassort_slopes.n} \
        slope_results > bias_testing.log 2>&1
    """
}

process BIAS_TESTING_DENSITY {
    label 'bias_testing'
    label 'default'

    input:
    path(reassort_slopes)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("3p_bias/density/*"), emit: density_results

    script:
    """
    mkdir -p 3p_bias/density
    num_files=\$(ls split.* 2>/dev/null | wc -l)
    for i in \$(seq 1 \$((num_files - 1))); do
    density.R \
        split.\${i} \
        3p_bias/density/density.\${i} \
        ${params.postprocessing.bias_testing.density.mode}
    done
    """
}

process BIAS_TESTING_FINAL_DENSITY {
    label 'bias_testing'
    label 'default'

    input:
    path(density_results)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("alignment_QC/sample_slope_density.txt"), emit: final_density

    script:
    """
    mkdir density_results
    mv *density.* density_results
    run_3p_bias_testing.pl \
        -T final_density \
        -o alignment_QC/sample_slope_density.txt \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        density_results > bias_testing.log 2>&1
    """
}

process BIAS_TESTING_SAMPLE_REPORT {
    label 'bias_testing'
    label 'default'

    input:
    path(final_density)
    path(bias_testing_cfg_env)
    path(bias_testing_cfg_arg)

    output:
    path("alignment_QC/sample_3p_bias_report.txt"), emit: sample_report

    script:
    """
    run_3p_bias_testing.pl \
        -T sample_report \
        -o alignment_QC/sample_3p_bias_report.txt \
        -c ${bias_testing_cfg_env} \
        -C ${bias_testing_cfg_arg} \
        ${final_density} > bias_testing.log 2>&1
    """
}

