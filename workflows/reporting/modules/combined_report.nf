
process COMBINED_REPORT {
  label "combined_report"
  label 'default'
  input:
  tuple val(sample_id), path(kallisto_abundance)                  // <-- from ids_kjson
  path generef
  tuple path(assay_rpm), path(sample_rpm), path(assay_counts), path(sample_counts)
  path report_counts_output
  path report_script

  output:
  path "${sample_id}_summary.txt"
  path "${sample_id}_combined_gene_results.tsv"
  path "${sample_id}_gene_results.tsv"
  path "${sample_id}_scatterplot.png"

  script:
  """
  set -euo pipefail
  python3 "${report_script}" \
    --output "${params.output_dir}" \
    --generef "${generef}" \
    --sample_id "${sample_id}" \
    --threads ${task.cpus} \
    --gsnap_counts "${sample_counts}" \
    --kallisto_abundance '${kallisto_abundance}'
  """
}
