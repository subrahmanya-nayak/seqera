nextflow.enable.dsl = 2

process GENERATE_ALIGNMENT_STATS {
    label 'generate_alignment_stats'
    label 'generate_alignment_stats_resources'

    input:
    tuple val(sample_id), path(sam_file), val(input_reads), val(round)

    // We don't know the exact name at compile time; accept the suffix
    output:
    tuple val(sample_id), path("*_alignment_stats.txt"), val(round), emit: alignment_stats

    script:
    """
    #!/bin/bash

    # Extract input read count from the file
    input_reads_val="${input_reads}"

    # Create a temp directory if task.tmpdir isn't available
    TEMP_DIR=\${TMPDIR:-/tmp}

    # --- Build a shorter output filename from the SAM name ---
    # Base without extension (.sam)
    sam_base="\$(basename "${sam_file}")"
    sam_base="\${sam_base%.sam}"

    # Preserve batch + part; stop at the first 'trimmed'
    if [[ "\$sam_base" == *".trimmed_R1"* ]]; then
        out_stem="\${sam_base%%.trimmed_R1*}"
    elif [[ "\$sam_base" == *".trimmed"* ]]; then
        out_stem="\${sam_base%%.trimmed*}"
    else
        if [[ "\$sam_base" == *"_R2"* ]]; then
            out_stem="\${sam_base%%_R2*}"
        else
            out_stem="\$sam_base"
        fi
    fi

    # Optional: drop trailing .fastq/.fq so it ends at part_###
    out_stem="\${out_stem%.fastq}"
    out_stem="\${out_stem%.fq}"

    # Final short filename (your requested style)
    out_file="\${out_stem}._alignment_stats.txt"

    # Determine if the SAM file is paired-end or single-end
    paired_end=\$(samtools view -c -S -f 1 ${sam_file})

    if [ "\${paired_end}" -gt 0 ]; then
        # Paired-end alignment statistics
        pairs_in="\${input_reads_val}"

        # Construct command to count aligned pairs and singles in paired-end mode
        cnt_cmd="samtools view -S -F 0x4 -X ${sam_file} | cut -f1,2"
        cnt_cmd+=" | sed 's/\\t.*\\([12]\\).*/\\/\\1/'"
        cnt_cmd+=" | sort -u -T \${TEMP_DIR}"
        cnt_cmd+=" | sed 's/\\/[12]\$//'"
        cnt_cmd+=" | uniq -c"
        cnt_cmd+=" | sed 's/^ *//' | sed 's/ .*//'"
        cnt_cmd+=" | sort | uniq -c"

        # Execute the constructed command
        aligned_reads=\$(bash -c "set -o pipefail; \$cnt_cmd")

        aln_singles=0
        aln_pairs=0

        # Extract counts for aligned singles and pairs
        if [[ \${aligned_reads} =~ ([0-9]+)[[:space:]]+1 ]]; then
            aln_singles=\${BASH_REMATCH[1]}
        fi
        if [[ \${aligned_reads} =~ ([0-9]+)[[:space:]]+2 ]]; then
            aln_pairs=\${BASH_REMATCH[1]}
        fi

        # Calculate statistics
        pairs_mapped_pct=\$(awk -v pairs_in="\${pairs_in}" -v aln_pairs="\${aln_pairs}" 'BEGIN {if (pairs_in > 0) printf "%.2f", aln_pairs * 100 / pairs_in; else print "0"}')
        fragments_mapped_pct=\$(awk -v pairs_in="\${pairs_in}" -v aln_pairs="\${aln_pairs}" -v aln_singles="\${aln_singles}" 'BEGIN {if (pairs_in > 0) printf "%.2f", (aln_pairs + aln_singles) * 100 / pairs_in; else print "0"}')

        # Output statistics to the SHORT file name
        echo -e "PairsIn=\${pairs_in}\\nPairsAligned=\${aln_pairs}\\nSinglesAligned=\${aln_singles}\\nPairsMappedPct=\${pairs_mapped_pct}\\nFragmentsMappedPct=\${fragments_mapped_pct}" > "\$out_file"

    else
        # Single-end alignment statistics
        singles_in="\${input_reads_val}"

        # Construct command to count aligned single reads in the single-end SAM file
        cnt_cmd="grep -v '^@' ${sam_file}"
        cnt_cmd+=" | awk '{if (and(\$2,0x4)==0) print \$1}'"
        cnt_cmd+=" | sort -u -T \${TEMP_DIR}"
        cnt_cmd+=" | wc -l"

        # Execute the constructed command
        aligned_reads=\$(bash -c "set -o pipefail; \$cnt_cmd")

        # Calculate statistics
        singles_mapped_pct=\$(awk -v singles_in="\${singles_in}" -v aligned="\${aligned_reads}" 'BEGIN {if (singles_in > 0) printf "%.2f", aligned * 100 / singles_in; else print "0"}')
        singles_not_discarded_pct=\$(awk -v singles_in="\${singles_in}" -v aligned="\${aligned_reads}" 'BEGIN {if (singles_in > 0) printf "%.2f", (singles_in - aligned) * 100 / singles_in; else print "0"}')

        # Output statistics to the SHORT file name
        echo -e "SinglesIn=\${singles_in}\\nSinglesAligned=\${aligned_reads}\\nSinglesMappedPct=\${singles_mapped_pct}\\nSinglesNotDiscardedPct=\${singles_not_discarded_pct}" > "\$out_file"
    fi
    """
}
