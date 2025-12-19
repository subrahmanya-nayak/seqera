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
  path "${sample_id}_combined_gene_results.tsv", emit: combined_results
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

process AGGREGATE_KALLISTO_GSNAP {
  label "combined_report"
  label 'default'
  
  input:
  path combined_results_files
  path aggregate_script
  
  output:
  path "aggregate_scatterplot.png"
  path "aggregate_summary_stats.txt"
  path "aggregate_scatterplot_errorbar_zoom.png"
  path "aggregate_scatterplot_bland_altman.png"
  path "aggregate_scatterplot_top_variable_genes.png"
  path "aggregate_scatterplot_distributions.png"
  path "aggregate_summary_stats_gene_level.tsv"
  
  script:
  """
  python3 "${aggregate_script}" \
    --combined_results ${combined_results_files} \
    --output_plot aggregate_scatterplot.png \
    --output_stats aggregate_summary_stats.txt \
    --output_errorbar_zoom aggregate_scatterplot_errorbar_zoom.png \
    --output_bland_altman aggregate_scatterplot_bland_altman.png \
    --output_top_variable aggregate_scatterplot_top_variable_genes.png \
    --output_distributions aggregate_scatterplot_distributions.png \
    --output_gene_stats aggregate_summary_stats_gene_level.tsv
  """
}


