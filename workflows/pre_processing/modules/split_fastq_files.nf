nextflow.enable.dsl = 2
process SPLIT_FASTQ_FILES1 {
    label 'split_fastq_files'
    label 'split_fastq_files_resources'

    input:
    tuple val(sample_id), path(read_counts_file), path(fastq1), path(fastq2), val(round)

    output:
    tuple val(sample_id), path("r1/*.part_*.gz"), path("r2/*.part_*.gz"), val(round), emit: initial_chunks

    script:
    """
    mkdir -p r1 r2

    # Extract initial_chunks from the read_counts_file
    initial_chunks=\$(awk '{print \$3}' ${read_counts_file})

    # Split FASTQ files
    seqkit split2 -p \$initial_chunks -O r1 ${fastq1} -j ${task.cpus}
    if [ -n "${fastq2}" ]; then
        seqkit split2 -p \$initial_chunks -O r2 ${fastq2} -j ${task.cpus}
    fi
    """
}

process SPLIT_FASTQ_FILES2 {
    label 'split_fastq_files'
    label 'split_fastq_files_resources'

    input:
    tuple val(sample_id), path(read_counts_file), path(fastq1), path(fastq2), val(round)

    output:
    tuple val(sample_id), path("r1/*.part_*.gz"), path("r2/*.part_*.gz"), val(round), emit: resplit_chunks2

    script:
    """
    mkdir -p r1 r2

    # Extract resplit_chunks from the read_counts_file
    resplit_chunks=\$(awk '{print \$4}' ${read_counts_file})

    # Split FASTQ files
    seqkit split2 -p \$resplit_chunks -O r1 ${fastq1} -j ${task.cpus}
    if [ -n "${fastq2}" ]; then
        seqkit split2 -p \$resplit_chunks -O r2 ${fastq2} -j ${task.cpus}
    fi
    """
}

process SPLIT_FASTQ_FILES3 {
    label 'split_fastq_files'
    label 'split_fastq_files_resources'

    input:
    tuple val(sample_id), path(read_counts_file), path(fastq1), path(fastq2), val(round)

    output:
    tuple val(sample_id), path("r1/*.part_*.gz"), path("r2/*.part_*.gz"), val(round), emit: resplit_chunks3

    script:
    """
    mkdir -p r1 r2

    # Extract resplit_chunks2 from the read_counts_file
    resplit_chunks2=\$(awk '{print \$5}' ${read_counts_file})

    # Split FASTQ files
    seqkit split2 -p \$resplit_chunks2 -O r1 ${fastq1} -j ${task.cpus}
    if [ -n "${fastq2}" ]; then
        seqkit split2 -p \$resplit_chunks2 -O r2 ${fastq2} -j ${task.cpus}
    fi
    """
}