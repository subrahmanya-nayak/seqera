nextflow.enable.dsl = 2
process CUTADAPT {
    label 'cutadapt'
    label 'cutadapt_resources'

    input:
    tuple val(sample_id), path(r1), path(r2), val(round)

    output:
    tuple val(sample_id), path("${r1.baseName}.trimmed_R1.fastq.gz"), path("${r2.baseName}.trimmed_R2.fastq.gz", optional: true), val(round), emit: trimmed_chunks

    script:
    def pe1_parms = "--quality-base=33 -a 'G{150}' -A 'G{150}'"
    def se1_parms = "--quality-base=33 -a 'G{150}'"

    def pe2_parms = "-a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC -A AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT \
                     --quality-base=33 -q 20 -n 2 --trim-n -m 20 --max-n=.2 \
                     -a 'A{150}' -A 'A{150}' -a 'T{150}' -A 'T{150}' \
                     -g 'A{150}' -G 'A{150}' -g 'T{150}' -G 'T{150}' \
                     -g AAGCAGTGGTATCAACGCAGAG -G AAGCAGTGGTATCAACGCAGAG \
                     -g AAGCAGTGGTATCAACGCAGAGTAC -G AAGCAGTGGTATCAACGCAGAGTAC"

    def se2_parms = "-a AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC \
                     --quality-base=33 -q 20 -n 2 --trim-n -m 20 --max-n=.2 \
                     -a 'A{150}'  -a 'T{150}' \
                     -g 'A{150}'  -g 'T{150}' \
                     -g AAGCAGTGGTATCAACGCAGAG -g AAGCAGTGGTATCAACGCAGAGTAC"

    def cmd = ''

    if (r2) {
        // Paired-end mode
        cmd = """
        cutadapt -j ${task.cpus} ${pe1_parms} -o ${r1.baseName}.trimmed_pe1_R1.fastq.gz -p ${r2.baseName}.trimmed_pe1_R2.fastq.gz ${r1} ${r2} &&
        cutadapt -j ${task.cpus} ${pe2_parms} -o ${r1.baseName}.trimmed_pe2_R1.fastq.gz -p ${r2.baseName}.trimmed_pe2_R2.fastq.gz ${r1.baseName}.trimmed_pe1_R1.fastq.gz ${r2.baseName}.trimmed_pe1_R2.fastq.gz &&
        
        # Concatenate R1 and R2 files
        cat ${r1.baseName}.trimmed_pe1_R1.fastq.gz ${r1.baseName}.trimmed_pe2_R1.fastq.gz > ${r1.baseName}.trimmed_R1.fastq.gz &&
        cat ${r2.baseName}.trimmed_pe1_R2.fastq.gz ${r2.baseName}.trimmed_pe2_R2.fastq.gz > ${r2.baseName}.trimmed_R2.fastq.gz
        """
    } else {
        // Single-end mode
        cmd = """
        cutadapt -j ${task.cpus} ${se1_parms} -o ${r1.baseName}.trimmed_se1.fastq.gz ${r1} &&
        cutadapt -j ${task.cpus} ${se2_parms} -o ${r1.baseName}.trimmed_se2.fastq.gz ${r1.baseName}.trimmed_se1.fastq.gz &&
        mv ${r1.baseName}.trimmed_se2.fastq.gz ${r1.baseName}.trimmed_R1.fastq.gz
        """
    }

    """
    ${cmd}
    """
}
