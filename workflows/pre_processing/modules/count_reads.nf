nextflow.enable.dsl = 2
process COUNT_READS {
    label 'count_reads'
    label 'count_reads_resources'

    input:
    tuple val(sample_id), path(fastq1), path(fastq2), val(round)

    output:
    tuple val(sample_id), path("${sample_id}_read_counts_chunks.txt"), path(fastq1), path(fastq2), val(round), emit: read_counts

    script:
    """
    # Calculate read count for R1
    read_count_r1=\$(seqkit stats ${fastq1} | awk 'NR==2 {print \$4}' | tr -d ',')

    # Determine chunks based on read count ranges
    if [ "\$read_count_r1" -gt 0 ] && [ "\$read_count_r1" -le 50000 ]; then
        initial_chunks=3; resplit_chunks=1; resplit_chunks2=1
    elif [ "\$read_count_r1" -gt 50000 ] && [ "\$read_count_r1" -le 100000 ]; then
        initial_chunks=6; resplit_chunks=2; resplit_chunks2=1
    elif [ "\$read_count_r1" -gt 100000 ] && [ "\$read_count_r1" -le 500000 ]; then
        initial_chunks=10; resplit_chunks=4; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 500000 ] && [ "\$read_count_r1" -le 1000000 ]; then
        initial_chunks=15; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 1000000 ] && [ "\$read_count_r1" -le 5000000 ]; then
        initial_chunks=22; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 5000000 ] && [ "\$read_count_r1" -le 7500000 ]; then
        initial_chunks=28; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 7500000 ] && [ "\$read_count_r1" -le 10000000 ]; then
        initial_chunks=35; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 10000000 ] && [ "\$read_count_r1" -le 25000000 ]; then
        initial_chunks=42; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 25000000 ] && [ "\$read_count_r1" -le 50000000 ]; then
        initial_chunks=48; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 50000000 ] && [ "\$read_count_r1" -le 75000000 ]; then
        initial_chunks=55; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 75000000 ] && [ "\$read_count_r1" -le 100000000 ]; then
        initial_chunks=62; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 100000000 ] && [ "\$read_count_r1" -le 250000000 ]; then
        initial_chunks=65; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 250000000 ] && [ "\$read_count_r1" -le 500000000 ]; then
        initial_chunks=75; resplit_chunks=5; resplit_chunks2=2
    elif [ "\$read_count_r1" -gt 500000000 ] && [ "\$read_count_r1" -le 1000000000 ]; then
        initial_chunks=85; resplit_chunks=5; resplit_chunks2=2
    else
        initial_chunks=95; resplit_chunks=5; resplit_chunks2=2
    fi

    # Write read count and chunk values to output file
    echo "${sample_id} \$read_count_r1 \$initial_chunks \$resplit_chunks \$resplit_chunks2" > ${sample_id}_read_counts_chunks.txt
    """
}
