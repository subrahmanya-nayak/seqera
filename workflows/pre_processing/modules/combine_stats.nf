nextflow.enable.dsl = 2
process COMBINE_STATS {
    label 'combine_stats'
    label 'perl'

    input:
    tuple val(sample_id), path(stats_files)

    output:
    tuple val(sample_id), path("${sample_id}_combined_alignment_stats.txt"), emit: combined_stats

    script:
    """
    # Temporary output file for combined stats
    output_file="${sample_id}_combined_alignment_stats.txt"
    
    # Initialize totals
    total_pairs_in=0
    total_pairs_aligned=0
    total_singles_in=0
    total_singles_aligned=0

    # Process each stats file and sum totals
    for stats_file in ${stats_files}; do
        while IFS='=' read -r key value; do
            value=\$(echo "\$value" | tr -d ',')  # Remove commas, if any
            case "\$key" in
                PairsIn)
                    total_pairs_in=\$((total_pairs_in + value))
                    ;;
                PairsAligned)
                    total_pairs_aligned=\$((total_pairs_aligned + value))
                    ;;
                SinglesIn)
                    total_singles_in=\$((total_singles_in + value))
                    ;;
                SinglesAligned)
                    total_singles_aligned=\$((total_singles_aligned + value))
                    ;;
            esac
        done < "\$stats_file"
    done

    # Recalculate percentages
    pairs_mapped_pct=0.00
    if [ \$total_pairs_in -gt 0 ]; then
        pairs_mapped_pct=\$(awk -v aligned="\$total_pairs_aligned" -v total="\$total_pairs_in" 'BEGIN {printf "%.2f", aligned * 100 / total}')
    fi

    singles_mapped_pct=0.00
    if [ \$total_singles_in -gt 0 ]; then
        singles_mapped_pct=\$(awk -v aligned="\$total_singles_aligned" -v total="\$total_singles_in" 'BEGIN {printf "%.2f", aligned * 100 / total}')
    fi

    fragments_mapped_pct=0.00
    total_fragments=\$((total_pairs_in + total_singles_in))
    fragments_aligned=\$((total_pairs_aligned + total_singles_aligned))
    if [ \$total_fragments -gt 0 ]; then
        fragments_mapped_pct=\$(awk -v aligned="\$fragments_aligned" -v total="\$total_fragments" 'BEGIN {printf "%.2f", aligned * 100 / total}')
    fi

    # Write combined stats to output file
    cat > "\$output_file" <<EOF
PairsIn=\$total_pairs_in
PairsAligned=\$total_pairs_aligned
SinglesIn=\$total_singles_in
SinglesAligned=\$total_singles_aligned
PairsMappedPct=\$pairs_mapped_pct
SinglesMappedPct=\$singles_mapped_pct
FragmentsMappedPct=\$fragments_mapped_pct
EOF
    """
}
