process NEAREST_NEIGHBOR {
    label 'nearest_neighbor'
    label 'nearest_neighbor_resources'

    input:
    tuple val(sample_id), path(quants)
    path(nearest_neighbor_cfg_env)
    path(nn_cdb)
    path(nn_nnlite)

    output:
    path("summary*"), emit: nnout1
    path("all_*"), emit: nnout2

    script:
    """
    echo "${sample_id}"
    touch all_quant_files_${sample_id}.txt
    echo "Experimental	quant	Experimental.${sample_id}	${quants}	pos_limit/Experimental/pos_limited_quant_0.txt" >> all_quant_files_${sample_id}.txt
    run_nearest_neighbor.pl \
        -T quant_report \
        -o summary_${sample_id} \
        -c ${nearest_neighbor_cfg_env} \
        -d 20 \
        -r "1,6" \
        all_quant_files_${sample_id}.txt
    """
}

process MERGE {
    label 'create_samplesheet'
    label 'default'

    input:
    path(summary)
    path(quant)
    path(nn_cdb)
    path(nn_nnlite)

    output:
    tuple path("quant_rep/"),
        path("all_quant_files.txt"),
        path("pdist/"), emit: merge_out

    script:
    """
    mkdir -p quant_rep
    cat summary_* > quant_rep/summary_0
    cat all_* > all_quant_files.txt

    mkdir -p pdist/input
    create_pairwise_file.py -quant all_quant_files.txt
    """
}

process NN_MERGE {
    label 'nearest_neighbor'
    label 'nearest_neighbor_resources'

    input:
    tuple path(quant),
        path("all_quant_files.txt"),
        path(pdist)
    path(nearest_neighbor_cfg_env)
    path(hapmap_combined_quant)
    path(nn_cdb)
    path(nn_nnlite)

    output:
    tuple path("merge_report/"),
        path("eval_pos/"),
        path("pick_pos/"),
        path("pos_limit/"),
        path("pdist/"), emit: nnmerge_out
    path("combine/pairwise_distance.txt"), emit: pairwise_distance
    path("eval_pos/position_report.txt"), emit: position_report

    script:
    """
    chmod -R u+x cdb
    chmod -R u+x nnlite
    mkdir -p merge_report
    run_nearest_neighbor.pl \
        -T merge_report \
        -o merge_report/merged_Experimental_quant.txt \
        -c ${nearest_neighbor_cfg_env} \
        -m 2 \
        quant_rep/

    mkdir -p eval_pos
    run_nearest_neighbor.pl \
        -T eval_pos \
        -o eval_pos/ranked_positions.txt \
        -O eval_pos/position_report.txt \
        -c ${nearest_neighbor_cfg_env} \
        -t quant \
        -d 20 \
        -m .25 \
        -i 3 \
        -n 100000 \
        merge_report/merged_Experimental_quant.txt

    mkdir -p pick_pos
    run_nearest_neighbor.pl \
        -T pick_pos \
        -o pick_pos/positions.txt \
        -c ${nearest_neighbor_cfg_env} \
        -n 1000 \
        eval_pos/ranked_positions.txt

    mkdir -p pos_limit
    run_nearest_neighbor.pl \
        -T pos_limit \
        -p pick_pos/positions.txt \
        -c ${nearest_neighbor_cfg_env} \
        -r "1,6" \
        -v quant \
        all_quant_files.txt

    mkdir -p pdist/results
    run_nearest_neighbor.pl \
        -T pairwise \
        -o pdist/results/set.0 \
        -c ${nearest_neighbor_cfg_env} \
        -i all_quant_files.txt \
        pdist/input/set.0

    mkdir -p combine
    run_nearest_neighbor.pl \
        -T combine \
        -o combine/pairwise_distance.txt \
        -c ${nearest_neighbor_cfg_env} \
        pdist/results/
    """
}

