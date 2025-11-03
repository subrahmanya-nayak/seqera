process CONTAM_TESTING_FETCH {
    label 'contam_testing'
    label 'default'

    input:
    tuple val(sample_id), path(reads1), path(reads2)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    tuple val(sample_id),
        path("fq_fetch/${sample_id}/${sample_id}_1.1"),
        path("fq_fetch/${sample_id}/${sample_id}_2.1"), emit: fq_fetch
    tuple path("fq_fetch/${sample_id}/${sample_id}_1.stats"),
        path("fq_fetch/${sample_id}/${sample_id}_2.stats"), emit: fq_stats
    tuple path("fq_homopolymer/${sample_id}_1"),
        path("fq_homopolymer/${sample_id}_2"),
        path("fq_homopolymer/${sample_id}_1_read_details.txt"),
        path("fq_homopolymer/${sample_id}_2_read_details.txt"), emit: fq_homopolymer

    script:
    """
    run_contam_testing.pl \
        -T fq_fetch \
        -o fq_fetch/${sample_id}/${sample_id}_1 \
        -S .4 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -O fq_homopolymer/${sample_id}_1 \
        -D fq_homopolymer/${sample_id}_1_read_details.txt \
        -m ${params.preprocessing.contam_testing.m} \
        -n ${params.preprocessing.contam_testing.n} \
        ${reads1}

    run_contam_testing.pl \
        -T fq_fetch \
        -o fq_fetch/${sample_id}/${sample_id}_2 \
        -S .4 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -O fq_homopolymer/${sample_id}_2 \
        -D fq_homopolymer/${sample_id}_2_read_details.txt \
        -m ${params.preprocessing.contam_testing.m} \
        -n ${params.preprocessing.contam_testing.n} \
        ${reads2}
    """
}

process CONTAM_TESTING_BLAST_STANDARD {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(fq_fetch_1), path(fq_fetch_2)
    path(blast_db)
    path(path_data)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    tuple path("org_blast_standard_org/${sample_id}/blast_1.1"),
        path("org_blast_standard_org/${sample_id}/blast_2.1")
    tuple path("org_sum_standard/${sample_id}/org_by_read.1"),
        path("org_sum_standard/${sample_id}/org_by_hit.1"),
        path("org_sum_standard/${sample_id}/read_details.1")
    tuple path("org_sum_standard_org/${sample_id}_final_organism_read_counts.txt"),
        path("org_sum_standard_org/${sample_id}_final_organism_hit_counts.txt"),
        path("org_sum_standard_org/${sample_id}_final_read_details.txt"), emit: org_sum_standard_org

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o org_blast_standard_org/${sample_id}/blast_1.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.standard.n} \
        -f ${params.preprocessing.contam_testing.blast.standard.f} \
        -e ${params.preprocessing.contam_testing.blast.standard.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.standard.t} \
        ${sample_id}_1.1

    run_contam_testing.pl \
        -T blast \
        -o org_blast_standard_org/${sample_id}/blast_2.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.standard.n} \
        -f ${params.preprocessing.contam_testing.blast.standard.f} \
        -e ${params.preprocessing.contam_testing.blast.standard.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.standard.t} \
        ${sample_id}_2.1

    run_contam_testing.pl \
        -T org_sum \
        -o org_sum_standard/${sample_id}/org_by_read.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -O org_sum_standard/${sample_id}/org_by_hit.1 \
        -D org_sum_standard/${sample_id}/read_details.1 \
        -m ${params.preprocessing.contam_testing.org_sum.m} \
        -t ${params.preprocessing.contam_testing.org_sum.t} \
        -r ${params.preprocessing.contam_testing.org_sum.r} \
        -i ${params.preprocessing.contam_testing.org_sum.i} \
        -p ${path_data} \
        -h ${params.preprocessing.contam_testing.org_sum.h} \
        org_blast_standard_org/${sample_id}/blast_1.1
    
    run_contam_testing.pl \
        -T org_report \
        -o org_sum_standard_org/${sample_id}_final_organism_read_counts.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -O org_sum_standard_org/${sample_id}_final_organism_hit_counts.txt \
        -D org_sum_standard_org/${sample_id}_final_read_details.txt \
        -l ${params.preprocessing.contam_testing.org_report.l} \
        org_sum_standard/${sample_id}
    """
}

process CONTAM_TESTING_BLAST_ADAPTOR {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(fq_fetch_1), path(fq_fetch_2)
    path(blast_db)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    tuple path("id_blast_ngs_adaptor/${sample_id}/blast_1.1"),
        path("id_blast_ngs_adaptor/${sample_id}/blast_2.1")
    tuple path("count_blast_ngs_adaptor/${sample_id}_adaptor.counts"),
        path("count_blast_ngs_adaptor/${sample_id}_adaptor_read_details.txt"), emit: count_blast_ngs_adaptor

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_ngs_adaptor/${sample_id}/blast_1.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.adaptor.n} \
        -f ${params.preprocessing.contam_testing.blast.adaptor.f} \
        -e ${params.preprocessing.contam_testing.blast.adaptor.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.adaptor.t} \
        -w ${params.preprocessing.contam_testing.blast.adaptor.w} \
        ${sample_id}_1.1

    run_contam_testing.pl \
        -T blast \
        -o id_blast_ngs_adaptor/${sample_id}/blast_2.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.adaptor.n} \
        -f ${params.preprocessing.contam_testing.blast.adaptor.f} \
        -e ${params.preprocessing.contam_testing.blast.adaptor.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.adaptor.t} \
        -w ${params.preprocessing.contam_testing.blast.adaptor.w} \
        ${sample_id}_2.1

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_ngs_adaptor/${sample_id}_adaptor.counts \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D count_blast_ngs_adaptor/${sample_id}_adaptor_read_details.txt \
        -s ${params.preprocessing.contam_testing.count_blast_matches.adaptor.s} \
        -S "${params.preprocessing.contam_testing.count_blast_matches.adaptor.S}" \
        id_blast_ngs_adaptor/${sample_id}
    """
}

process CONTAM_TESTING_BLAST_VECTOR {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(fq_fetch_1), path(fq_fetch_2)
    path(blast_db)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    tuple path("id_blast_vector/${sample_id}/blast_1.1"),
        path("id_blast_vector/${sample_id}/blast_2.1")
    tuple path("count_blast_vector/${sample_id}_vector.counts"),
        path("count_blast_vector/${sample_id}_vector_read_details.txt"), emit: count_blast_vector

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_vector/${sample_id}/blast_1.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.vector.n} \
        -f ${params.preprocessing.contam_testing.blast.vector.f} \
        -e ${params.preprocessing.contam_testing.blast.vector.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.vector.t} \
        -w ${params.preprocessing.contam_testing.blast.vector.w} \
        ${sample_id}_1.1

    run_contam_testing.pl \
        -T blast \
        -o id_blast_vector/${sample_id}/blast_2.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.vector.n} \
        -f ${params.preprocessing.contam_testing.blast.vector.f} \
        -e ${params.preprocessing.contam_testing.blast.vector.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.vector.t} \
        -w ${params.preprocessing.contam_testing.blast.vector.w} \
        ${sample_id}_2.1

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_vector/${sample_id}_vector.counts \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D count_blast_vector/${sample_id}_vector_read_details.txt \
        -s ${params.preprocessing.contam_testing.count_blast_matches.vector.s} \
        -S ${params.preprocessing.contam_testing.count_blast_matches.vector.S} \
        id_blast_vector/${sample_id}
    """
}

process CONTAM_TESTING_BLAST_RNA {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(fq_fetch_1), path(fq_fetch_2)
    path(blast_db)
    path(path_data)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    tuple path("id_blast_rRNA/${sample_id}/blast_1.1"),
        path("id_blast_rRNA/${sample_id}/blast_2.1")
    tuple path("count_blast_rRNA/${sample_id}_rna.counts"),
        path("count_blast_rRNA/${sample_id}_rna_read_details.txt"), emit: count_blast_rRNA

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_rRNA/${sample_id}/blast_1.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.rRNA.n} \
        -f ${params.preprocessing.contam_testing.blast.rRNA.f} \
        -e ${params.preprocessing.contam_testing.blast.rRNA.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.rRNA.t} \
        -w ${params.preprocessing.contam_testing.blast.rRNA.w} \
        ${sample_id}_1.1
    
    run_contam_testing.pl \
        -T blast \
        -o id_blast_rRNA/${sample_id}/blast_2.1 \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -n ${params.preprocessing.contam_testing.blast.rRNA.n} \
        -f ${params.preprocessing.contam_testing.blast.rRNA.f} \
        -e ${params.preprocessing.contam_testing.blast.rRNA.e} \
        -d ${blast_db} \
        -t ${params.preprocessing.contam_testing.blast.rRNA.t} \
        -w ${params.preprocessing.contam_testing.blast.rRNA.w} \
        ${sample_id}_2.1

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_rRNA/${sample_id}_rna.counts \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D count_blast_rRNA/${sample_id}_rna_read_details.txt \
        -s ${params.preprocessing.contam_testing.count_blast_matches.rRNA.s} \
        -S "${params.preprocessing.contam_testing.count_blast_matches.rRNA.S}" \
        id_blast_rRNA/${sample_id}
    """
}

process CONTAM_TESTING_SUM_REPORT {
    label 'contam_testing'
    label 'default'

    input:
    path(fq_fetch_dir)
    path(fq_homopolymer_dir)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    path("fetch_stats.txt"), emit: fetch_stats
    path("fq_homopolymer_report.txt")
    path("fq_homopolymer_details.txt.gz")

    script:
    """
    mkdir fq_fetch
    mv *.stats fq_fetch
    run_contam_testing.pl \
        -T fetch_sum \
        -o fetch_stats.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        fq_fetch

    mkdir fq_homopolymer
    mv *_1* fq_homopolymer
    mv *_2* fq_homopolymer
    run_contam_testing.pl \
        -T poly_report \
        -o fq_homopolymer_report.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D fq_homopolymer_details.txt.gz \
        -s fetch_stats.txt \
        fq_homopolymer
    """
}

process CONTAM_TESTING_BLAST_REPORT {
    label 'contam_testing'
    label 'default'

    input:
    path(count_blast_ngs_adaptor)
    path(count_blast_vector)
    path(count_blast_rRNA)
    path(org_sum_standard_org)
    path(fetch_stats)
    path(path_data)
    path(term_data)
    path(contam_testing_cfg_env)
    path(contam_testing_cfg_arg)

    output:
    path("ngs_adaptor_summary_report.txt")
    path("ngs_adaptor_read_details.txt.gz")
    path("vector_summary_report.txt")
    path("vector_read_details.txt.gz")
    path("rRNA_summary_report.txt")
    path("rRNA_read_details.txt.gz")
    path("standard_org_read_summary_report.txt")
    path("standard_org_hit_summary_report.txt")
    path("standard_org_read_details.txt.gz")

    script:
    """
    find ./* -name "*adaptor.counts" > ngs_adaptor_count_matches.txt
    find ./* -name "*adaptor_read_details.txt" > ngs_adaptor_details.txt
    find ./* -name "*vector.counts" > vector_count_matches.txt
    find ./* -name "*vector_read_details.txt" > vector_details.txt
    find ./* -name "*rna.counts" > rRNA_count_matches.txt
    find ./* -name "*rna_read_details.txt" > rRNA_details.txt
    find ./* -name "*read_counts.txt" > standard_org_org_rd_reports.txt
    find ./* -name "*hit_counts.txt" > standard_org_org_hit_reports.txt
    find ./* -name "*final_read_details.txt" > standard_org_org_detail_reports.txt


    run_contam_testing.pl \
        -T final_id_report \
        -o ngs_adaptor_summary_report.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D ngs_adaptor_read_details.txt.gz \
        -s fetch_stats.txt \
        ngs_adaptor_count_matches.txt \
        ngs_adaptor_details.txt

    run_contam_testing.pl \
        -T final_id_report \
        -o vector_summary_report.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D vector_read_details.txt.gz \
        -s fetch_stats.txt \
        vector_count_matches.txt \
        vector_details.txt
    
    run_contam_testing.pl \
        -T final_id_report \
        -o rRNA_summary_report.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -D rRNA_read_details.txt.gz \
        -s fetch_stats.txt \
        rRNA_count_matches.txt \
        rRNA_details.txt

    run_contam_testing.pl \
        -T final_org \
        -o standard_org_read_summary_report.txt \
        -c ${contam_testing_cfg_env} \
        -C ${contam_testing_cfg_arg} \
        -O standard_org_hit_summary_report.txt \
        -D standard_org_read_details.txt.gz \
        -t ${params.preprocessing.contam_testing.final_org.t} \
        -s ${params.preprocessing.contam_testing.final_org.s} \
        standard_org_org_rd_reports.txt \
        standard_org_org_hit_reports.txt \
        standard_org_org_detail_reports.txt
    """
}
