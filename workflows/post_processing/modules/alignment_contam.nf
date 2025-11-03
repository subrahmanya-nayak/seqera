process ALIGN_CONTAM_FETCH {
    label 'contam_testing'
    label 'default'

    input:
    tuple val(sample_id), path(bam), path(bam_bai)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    tuple val(sample_id),
        path("bam_fetch/${sample_id}/${sample_id}.1"), emit: bam_fetch
    path("bam_fetch/${sample_id}/${sample_id}.stats"), emit: bam_stats
    tuple path("bam_homopolymer/${sample_id}"),
        path("bam_homopolymer/${sample_id}_read_details.txt"), emit: bam_homopolymer

    script:
    """
    run_contam_testing.pl \
        -T bam_fetch \
        -o bam_fetch/${sample_id}/${sample_id} \
        -S .4 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -O bam_homopolymer/${sample_id} \
        -D bam_homopolymer/${sample_id}_read_details.txt \
        -m ${params.postprocessing.aln_contam.m} \
        -n ${params.postprocessing.aln_contam.n} \
        ${bam}
    """
}

process ALIGN_CONTAM_BLAST_STANDARD {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(bam_fetch)
    path(blast_db)
    path(path_data)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("org_blast_standard_org/${sample_id}/blast.1", optional: true)
    tuple path("org_sum_standard/${sample_id}/org_by_read.1", optional: true),
        path("org_sum_standard/${sample_id}/org_by_hit.1", optional: true),
        path("org_sum_standard/${sample_id}/read_details.1", optional: true)
    tuple path("org_sum_standard_org/${sample_id}_final_organism_read_counts.txt", optional: true),
        path("org_sum_standard_org/${sample_id}_final_organism_hit_counts.txt", optional: true),
        path("org_sum_standard_org/${sample_id}_final_read_details.txt", optional: true), emit: org_sum_standard_org

    when:
        bam_fetch.size() > 0

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o org_blast_standard_org/${sample_id}/blast.1 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -n ${params.postprocessing.aln_contam.blast.standard.n} \
        -f ${params.postprocessing.aln_contam.blast.standard.f} \
        -e ${params.postprocessing.aln_contam.blast.standard.e} \
        -d ${blast_db} \
        -t ${params.postprocessing.aln_contam.blast.standard.t} \
        ${bam_fetch}

    run_contam_testing.pl \
        -T org_sum \
        -o org_sum_standard/${sample_id}/org_by_read.1 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -O org_sum_standard/${sample_id}/org_by_hit.1 \
        -D org_sum_standard/${sample_id}/read_details.1 \
        -m ${params.postprocessing.aln_contam.org_sum.m} \
        -t ${params.postprocessing.aln_contam.org_sum.t} \
        -r ${params.postprocessing.aln_contam.org_sum.r} \
        -i ${params.postprocessing.aln_contam.org_sum.i} \
        -p ${params.postprocessing.aln_contam.org_sum.p} \
        -h ${params.postprocessing.aln_contam.org_sum.h} \
        org_blast_standard_org/${sample_id}/blast.1
    
    run_contam_testing.pl \
        -T org_report \
        -o org_sum_standard_org/${sample_id}/final_organism_read_counts.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -O org_sum_standard_org/${sample_id}/final_organism_hit_counts.txt \
        -D org_sum_standard_org/${sample_id}/final_read_details.txt \
        -l ${params.postprocessing.aln_contam.org_report.l} \
        org_sum_standard_org/${sample_id}
    """
}

process ALIGN_CONTAM_BLAST_ADAPTOR {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(bam_fetch)
    path(blast_db)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("id_blast_ngs_adaptor/${sample_id}/blast.1", optional: true)
    tuple path("count_blast_ngs_adaptor/${sample_id}_adaptor.counts", optional: true),
        path("count_blast_ngs_adaptor/${sample_id}_adaptor_read_details.txt", optional: true), emit: count_blast_ngs_adaptor

    when:
        bam_fetch.size() > 0

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_ngs_adaptor/${sample_id}/blast.1 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -n ${params.postprocessing.aln_contam.blast.adaptor.n} \
        -f ${params.postprocessing.aln_contam.blast.adaptor.f} \
        -e ${params.postprocessing.aln_contam.blast.adaptor.e} \
        -d ${blast_db} \
        -t ${params.postprocessing.aln_contam.blast.adaptor.t} \
        -w ${params.postprocessing.aln_contam.blast.adaptor.w} \
        ${bam_fetch}

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_ngs_adaptor/${sample_id}.counts \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D count_blast_ngs_adaptor/${sample_id}_read_details.txt \
        -s ${params.postprocessing.aln_contam.count_blast_matches.adaptor.s} \
        -S "${params.postprocessing.aln_contam.count_blast_matches.adaptor.S}" \
        id_blast_ngs_adaptor/${sample_id}
    """
}

process ALIGN_CONTAM_BLAST_VECTOR {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(bam_fetch)
    path(blast_db)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("id_blast_vector/${sample_id}/blast.1", optional: true)
    tuple path("count_blast_vector/${sample_id}_vector.counts", optional: true),
        path("count_blast_vector/${sample_id}_vector_read_details.txt", optional: true), emit: count_blast_vector

    when:
        bam_fetch.size() > 0

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_vector/${sample_id}/blast.1 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -n ${params.postprocessing.aln_contam.blast.vector.n} \
        -f ${params.postprocessing.aln_contam.blast.vector.f} \
        -e ${params.postprocessing.aln_contam.blast.vector.e} \
        -d ${blast_db} \
        -t ${params.postprocessing.aln_contam.blast.vector.t} \
        -w ${params.postprocessing.aln_contam.blast.vector.w} \
        ${bam_fetch}

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_vector/${sample_id}.counts \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D count_blast_vector/${sample_id}_read_details.txt \
        -s ${params.postprocessing.aln_contam.count_blast_matches.s} \
        -S "${params.postprocessing.aln_contam.count_blast_matches.S}" \
        id_blast_vector/${sample_id}
    """
}

process ALIGN_CONTAM_BLAST_RNA {
    label 'contam_testing'
    label 'blast'

    input:
    tuple val(sample_id), path(bam_fetch)
    path(blast_db)
    path(path_data)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("id_blast_rRNA/${sample_id}/blast.1", optional: true)
    tuple path("count_blast_rRNA/${sample_id}_rna.counts", optional: true),
        path("count_blast_rRNA/${sample_id}_rna_read_details.txt", optional: true), emit: count_blast_rRNA

    when:
        bam_fetch.size() > 0

    script:
    """
    run_contam_testing.pl \
        -T blast \
        -o id_blast_rRNA/${sample_id}/blast.1 \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -n ${params.postprocessing.aln_contam.blast.rRNA.n} \
        -f ${params.postprocessing.aln_contam.blast.rRNA.f} \
        -e ${params.postprocessing.aln_contam.blast.rRNA.e} \
        -d ${blast_db} \
        -t ${params.postprocessing.aln_contam.blast.rRNA.t} \
        -w ${params.postprocessing.aln_contam.blast.rRNA.w} \
        ${bam_fetch}

    run_contam_testing.pl \
        -T count_blast_matches \
        -o count_blast_rRNA/${sample_id}.counts \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D count_blast_rRNA/${sample_id}_read_details.txt \
        -s ${params.postprocessing.aln_contam.count_blast_matches.rRNA.s} \
        -S "${params.postprocessing.aln_contam.count_blast_matches.rRNA.S}" \
        id_blast_rRNA/${sample_id}
    """
}

process ALIGN_CONTAM_SUM_REPORT {
    label 'contam_testing'
    label 'default'

    input:
    path(bam_fetch_dir)
    path(bam_homopolymer_dir)
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("alignment_QC/fetch_stats.txt"), emit: fetch_stats
    path("alignment_QC/bam_homopolymer_report.txt")
    path("alignment_QC/bam_homopolymer_details.txt.gz")

    script:
    """
    mkdir bam_fetch
    mv *.stats bam_fetch
    run_contam_testing.pl \
        -T fetch_sum \
        -o alignment_QC/fetch_stats.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        bam_fetch

    mkdir bam_homopolymer
    mv *_read_details.txt bam_homopolymer
    run_contam_testing.pl \
        -T poly_report \
        -o alignment_QC/bam_homopolymer_report.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D alignment_QC/bam_homopolymer_details.txt.gz \
        -s alignment_QC/fetch_stats.txt \
        bam_homopolymer
    """
}

process ALIGN_CONTAM_BLAST_REPORT {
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
    path(aln_contam_cfg_env)
    path(aln_contam_cfg_arg)

    output:
    path("ngs_adaptor_summary_report.txt", optional: true)
    path("ngs_adaptor_read_details.txt.gz", optional: true)
    path("vector_summary_report.txt", optional: true)
    path("vector_read_details.txt.gz", optional: true)
    path("rRNA_summary_report.txt", optional: true)
    path("rRNA_read_details.txt.gz", optional: true)
    path("standard_org_read_summary_report.txt", optional: true)
    path("standard_org_hit_summary_report.txt", optional: true)
    path("standard_org_read_details.txt.gz", optional: true)

    when:
    count_blast_ngs_adaptor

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
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D ngs_adaptor_read_details.txt.gz \
        -s fetch_stats.txt \
        ngs_adaptor_count_matches.txt \
        ngs_adaptor_details.txt

    run_contam_testing.pl \
        -T final_id_report \
        -o vector_summary_report.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D vector_read_details.txt.gz \
        -s fetch_stats.txt \
        vector_count_matches.txt \
        vector_details.txt
    
    run_contam_testing.pl \
        -T final_id_report \
        -o rRNA_summary_report.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -D rRNA_read_details.txt.gz \
        -s fetch_stats.txt \
        rRNA_count_matches.txt \
        rRNA_details.txt

    run_contam_testing.pl \
        -T final_org \
        -o standard_org_read_summary_report.txt \
        -c ${aln_contam_cfg_env} \
        -C ${aln_contam_cfg_arg} \
        -O standard_org_hit_summary_report.txt \
        -D standard_org_read_details.txt.gz \
        -t ${params.preprocessing.contam_testing.final_org.t} \
        -s ${params.preprocessing.contam_testing.final_org.s} \
        standard_org_org_rd_reports.txt \
        standard_org_org_hit_reports.txt \
        standard_org_org_detail_reports.txt
    """
}