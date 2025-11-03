#!/usr/bin/env nextflow

nextflow.enable.dsl=2

/*
#==============================================
#CreateNewSamplesheet
#==============================================
*/

process CREATE_SAMPLESHEET_SLURM {
    
    label 'create_samplesheet'
    label 'default'

    input:
    path(r1)
    path(r2)
    path(meta_data)

    output:
    path("*.csv"), emit: create_samplesheet_ch, optional: true
    path("results/meta_data/meta_data.txt"), emit: meta_data_ch
    tuple path("*R1*.fq.gz"), path("*R2*.fq.gz"), emit: fastqs_ch

    //afterScript '300'

    script:
    """
    mkdir -p results/meta_data
    create_samplesheet.py -path ./ -out ${file(params.output_dir).toAbsolutePath()}/results/create_samplesheet/ -meta ${meta_data}
    """
}

