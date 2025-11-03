/* process HAPMAP_QUANT_SPLIT {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'

    input:
    path(rgn_fn)
    path(hapmap_quant_cfg_env)

    output:
    tuple path("split/0000"),
        path("split/0001"),
        path("split/0002"),
        path("split/0003"),
        path("split/0004"),
        path("split/0005"),
        path("split/0006"),
        path("split/0007"),
        path("split/0008"),
        path("split/0009"), emit: hapmap_quant_split

    script:
    """
    mkdir -p split

    run_bam2rgn_quant.pl \
        -T split \
        -o split \
        -c ${hapmap_quant_cfg_env} \
        -m ${params.postprocessing.hapmap_quant.quant_split.m} \
        ${rgn_fn}
    """
} */
process HAPMAP_QUANT_SPLIT {
  label 'hapmap_quant'
  label 'hapmap_quant_resources'

    input:
    path(rgn_fn)
    path(hapmap_quant_cfg_env)

  output:
    tuple path("split/0000"),
        path("split/0001"),
        path("split/0002"),
        path("split/0003"),
        path("split/0004"),
        path("split/0005"),
        path("split/0006"),
        path("split/0007"),
        path("split/0008"),
        path("split/0009"), emit: hapmap_quant_split

  script:
  """

  echo "[HAPMAP_QUANT_SPLIT] PWD: \$(pwd)"
  echo "[HAPMAP_QUANT_SPLIT] Inputs:"
  ls -l
  echo "[HAPMAP_QUANT_SPLIT] Head of region file:"
  head -n 5 ${rgn_fn} || true

  mkdir -p split

  # TODO: your actual split command; placeholder shown:
  echo "[HAPMAP_QUANT_SPLIT] Running region split..."
      run_bam2rgn_quant.pl \
        -T split \
        -o split \
        -c ${hapmap_quant_cfg_env} \
        -m ${params.postprocessing.hapmap_quant.quant_split.m} \
        ${rgn_fn}

  echo "[HAPMAP_QUANT_SPLIT] Output listing:"
  find split -maxdepth 1 -type f -printf "%p\\t%k KB\\n" | sort || true
  """
}

/* process HAPMAP_QUANT_B2Q {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'

    input:
    tuple val(sample_id), path(bam), path(bai), path(split_file)
    path(hapmap_quant_cfg_env)

    output:
    tuple val(sample_id), path("b2q/${sample_id}/*"), emit: hapmap_quant_counts

    script:
    """
    mkdir -p b2q/${sample_id}

    split_name=\$(basename "${split_file}")
    shortened_name=\$(echo \${split_name} | sed 's/^0*\\([0-9]\\)/\\1/')
    
    run_bam2rgn_quant.pl \
        -T bam2quant \
        -F "${params.postprocessing.hapmap_quant.bam2quant.f}" \
        -c ${hapmap_quant_cfg_env} \
        -o b2q/${sample_id}/\${shortened_name} \
        -r ${split_file} \
        ${bam}
    """
}
 */
/* process HAPMAP_QUANT_COMBINE {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'

    input:
    tuple val(sample_id), path(b2q_dir)
    path(hapmap_quant_cfg_env)

    output:
    tuple val(sample_id), path("${sample_id}_quant.txt"), emit: hapmap_combined_quant

    script:
    """
    run_bam2rgn_quant.pl \
        -T combine \
        -c ${hapmap_quant_cfg_env} \
        -o ${sample_id}_quant.txt \
        ${b2q_dir}
    """
} */

/*
process HAPMAP_QUANT_COMBINE {
  label 'hapmap_quant'
  label 'hapmap_quant_resources'

  input:
  tuple val(sample_id), path(b2q_dir)
  path hapmap_quant_cfg_env

  output:
  tuple val(sample_id), path("${sample_id}_quant.txt"), emit: hapmap_combined_quant

  script:
  """
  

  echo "[HAPMAP_QUANT_COMBINE] PWD: \$(pwd)"
  echo "[HAPMAP_QUANT_COMBINE] sample_id='${sample_id}'"
  echo "[HAPMAP_QUANT_COMBINE] b2q_dir='${b2q_dir}'"
  if [[ ! -d "${b2q_dir}" ]]; then echo "[COMBINE][ERROR] b2q_dir missing"; exit 3; fi

  echo "[HAPMAP_QUANT_COMBINE] Listing b2q_dir files:"
  find ${b2q_dir} -maxdepth 1 -type f -printf "%p\\t%k KB\\n" | sort || true

  echo "[HAPMAP_QUANT_COMBINE] Running combine..."
  run_bam2rgn_quant.pl \
      -T combine \
      -c ${hapmap_quant_cfg_env} \
      -o ${sample_id}_quant.txt \
      ${b2q_dir}

  echo "[HAPMAP_QUANT_COMBINE] Output file size:"
  if [[ -s "${sample_id}_quant.txt" ]]; then
    wc -l ${sample_id}_quant.txt
  else
    echo "[COMBINE][ERROR] ${sample_id}_quant.txt not produced or empty"
    exit 4
  fi
  """
} */

process HAPMAP_QUANT_COMBINE {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'

    input:
    tuple val(sample_id), path(input_files)  // Now receives files, not directory
    path hapmap_quant_cfg_env

    output:
    tuple val(sample_id), path("${sample_id}_quant.txt"), emit: hapmap_combined_quant

    script:
    """
    # Create the directory structure that the combine script expects
    mkdir -p b2q_input
    
    # Copy all input files to the directory
    for file in ${input_files}; do
        cp "\$file" b2q_input/
    done
    
    echo "[HAPMAP_QUANT_COMBINE] Directory contents:"
    find b2q_input -type f -printf "%p\\t%k KB\\n" | sort || true

    run_bam2rgn_quant.pl \
        -T combine \
        -c ${hapmap_quant_cfg_env} \
        -o ${sample_id}_quant.txt \
        b2q_input

    if [[ -s "${sample_id}_quant.txt" ]]; then
        echo "[COMBINE] Success: \$(wc -l ${sample_id}_quant.txt)"
    else
        echo "[COMBINE][ERROR] ${sample_id}_quant.txt not produced or empty"
        exit 4
    fi
    """
}


process GENERATE_SAMPLE2QFN {
    label 'hapmap_quant'
    label 'hapmap_quant_resources'

    input:
    path quant_files_ch

    output:
    path("sample2qfn.txt"), emit: sample2qfn

    script:
    """
    # Create sample2qfn.txt
    for quant_file in *_quant.txt; do
        sample_id=\$(basename \$quant_file _quant.txt)
        echo -e "\${sample_id}\t\$quant_file" >> sample2qfn.txt
    done
    """
}



process HAPMAP_QUANT_B2Q {
  label 'hapmap_quant'
  label 'hapmap_quant_resources'

  input:
  tuple val(sample_id), path(bam), path(bai), path(split_file)
  path hapmap_quant_cfg_env

  output:
  tuple val(sample_id), path("b2q/${sample_id}/*"), emit: hapmap_quant_counts

  script:
  """


  echo "[HAPMAP_QUANT_B2Q] PWD: \$(pwd)"
  echo "[HAPMAP_QUANT_B2Q] sample_id='${sample_id}'"
  echo "[HAPMAP_QUANT_B2Q] Inputs (ls -l):"
  ls -l
  for f in "${bam}" "${bai}" "${split_file}" "${hapmap_quant_cfg_env}"; do
    if [[ ! -e "\$f" ]]; then echo "[B2Q][ERROR] Missing \$f"; exit 2; fi
    if [[ ! -s "\$f" ]]; then echo "[B2Q][ERROR] Empty   \$f"; exit 2; fi
  done

  mkdir -p b2q/${sample_id}

  split_name=\$(basename "${split_file}")
  shortened_name=\$(echo \${split_name} | sed 's/^0*\\([0-9]\\)/\\1/')

  echo "[HAPMAP_QUANT_B2Q] Running bam2quant -> b2q/${sample_id}/\${shortened_name}"
  run_bam2rgn_quant.pl \
      -T bam2quant \
      -F "${params.postprocessing.hapmap_quant.bam2quant.f}" \
      -c ${hapmap_quant_cfg_env} \
      -o b2q/${sample_id}/\${shortened_name} \
      -r ${split_file} \
      ${bam}

  echo "[HAPMAP_QUANT_B2Q] Output directory tree for sample '${sample_id}':"
  find b2q/${sample_id} -type f -printf "%p\\t%k KB\\n" | sort || true
  """
}


