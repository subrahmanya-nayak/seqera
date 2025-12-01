include { BAM_FLAGSTAT                } from "./modules/bam_stats.nf"
include { FLAGSTAT_COMBINE            } from "./modules/bam_stats.nf"
include { BAM_TLEN                    } from "./modules/bam_stats.nf"
include { TLEN_COMBINE                } from "./modules/bam_stats.nf"
include { BAM_DUP_COUNT               } from "./modules/bam_stats.nf"
include { DUP_COUNT_COMBINE           } from "./modules/bam_stats.nf"
include { ALIGN_CONTAM_FETCH          } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_BLAST_STANDARD } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_BLAST_ADAPTOR  } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_BLAST_VECTOR   } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_BLAST_RNA      } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_BLAST_REPORT   } from "./modules/alignment_contam.nf"
include { ALIGN_CONTAM_SUM_REPORT     } from "./modules/alignment_contam.nf"
include { BIAS_TESTING_GET_GFF        } from "./modules/bias_testing.nf"
include { BIAS_TESTING_COUNT          } from "./modules/bias_testing.nf"
include { BIAS_TESTING_COMBINE        } from "./modules/bias_testing.nf"
include { BIAS_TESTING_SORT_COUNT     } from "./modules/bias_testing.nf"
include { BIAS_TESTING_REASSORT_COUNTS } from "./modules/bias_testing.nf"
include { BIAS_TESTING_SLOPE          } from "./modules/bias_testing.nf"
include { BIAS_TESTING_REASSORT_SLOPES } from "./modules/bias_testing.nf"
include { BIAS_TESTING_DENSITY        } from "./modules/bias_testing.nf"
include { BIAS_TESTING_FINAL_DENSITY  } from "./modules/bias_testing.nf"
include { BIAS_TESTING_SAMPLE_REPORT  } from "./modules/bias_testing.nf"
include { HAPMAP_QUANT_SPLIT          } from "./modules/hapmap_quant.nf"
include { HAPMAP_QUANT_B2Q            } from "./modules/hapmap_quant.nf"
include { HAPMAP_QUANT_COMBINE        } from "./modules/hapmap_quant.nf"
include { GENERATE_SAMPLE2QFN         } from './modules/hapmap_quant.nf'
include { ASSAY_FINGERPRINT           } from './modules/assay_fingerprint.nf'
include { SAMPLE_FINGERPRINT          } from './modules/sample_fingerprint.nf'
include { SEX_FINGERPRINT_X           } from './modules/sex_fingerprintX.nf'
include { SEX_FINGERPRINT_Y           } from "./modules/sex_fingerprintY.nf"
include { ANCESTRY_PREDICTIONS        } from "./modules/ancestry_predictions.nf"
include { ANCESTRY_NOTE_WARN          } from "./modules/ancestry_note_warn.nf"
include { NEAREST_NEIGHBOR            } from "./modules/nearest_neighbor.nf"
include { MERGE                       } from "./modules/nearest_neighbor.nf"
include { NN_MERGE                    } from "./modules/nearest_neighbor.nf"
include { ODDITY_COUNT_SPLIT          } from "./modules/oddity_count.nf"
include { ODDITY_COUNT_XT_INDEX       } from "./modules/oddity_count.nf"
include { ODDITY_COUNT_COUNT          } from "./modules/oddity_count.nf"
include { ODDITY_COUNT_MERGE_COUNTS   } from "./modules/oddity_count.nf"
include { COUNTS_GENERATION1          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION2          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION3          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION4          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION5          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION6          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION7          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION8          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION9          } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION10         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION11         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION12         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION13         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION14         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION15         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION16         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION17         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION18         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION19         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION20         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION21         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION22         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION23         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION24         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION25         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION26         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION27         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION28         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION29         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION30         } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION_MERGE     } from "./modules/counts_generation.nf"
include { COUNTS_GENERATION_TEST      } from './modules/counts_generation_test.nf'
include { COUNTS_GENERATION_MERGE_TEST} from './modules/counts_generation_test.nf'
include { TEMPLATE_LENGTHS            } from "./modules/template_lengths.nf"
include { NN_NOTE_WARN                } from "./modules/nn_note_warn.nf"

workflow POSTPROCESSING {
    take:
        bam
        blast_std_db
        blast_adpt_db
        blast_vec_db
        blast_rna_db
        path_data
        term_data
        assay2sample
        assay2info
        meta_data
        genome_aliases
        sample2bam
        
    main:
        // Load all cfg files
        aln_contam_cfg_env = Channel.fromPath("${params.postprocessing.aln_contam.cfg_env}", checkIfExists: true).collect()
        aln_contam_cfg_arg = Channel.fromPath("${params.postprocessing.aln_contam.cfg_arg}", checkIfExists: true).collect()
        bam_stats_flagstat_cfg_env = Channel.fromPath("${params.postprocessing.bam_stats.flagstat.cfg_env}", checkIfExists: true).collect()
        bam_stats_tlen_cfg_env = Channel.fromPath("${params.postprocessing.bam_stats.tlen.cfg_env}", checkIfExists: true).collect()
        bam_stats_dupcount_cfg_env = Channel.fromPath("${params.postprocessing.bam_stats.dup_count.cfg_env}", checkIfExists: true).collect()
        counts_gen_cfg_env = Channel.fromPath("${params.postprocessing.counts_gen.cfg_env}", checkIfExists: true).collect()
        bias_testing_cfg_env = Channel.fromPath("${params.postprocessing.bias_testing.cfg_env}", checkIfExists: true).collect()
        bias_testing_cfg_arg = Channel.fromPath("${params.postprocessing.bias_testing.cfg_arg}", checkIfExists: true).collect()
        hapmap_quant_cfg_env = Channel.fromPath("${params.postprocessing.hapmap_quant.cfg_env}", checkIfExists: true).collect()
        oddity_count_cfg_env = Channel.fromPath("${params.postprocessing.oddity_count.cfg_env}", checkIfExists: true).collect()
        oddity_count_cfg_arg = Channel.fromPath("${params.postprocessing.oddity_count.cfg_arg}", checkIfExists: true).collect()
        nearest_neighbor_cfg_env = Channel.fromPath("${params.postprocessing.nearest_neighbor.cfg_env}", checkIfExists: true).collect()

        // Load all resource files
        gene2type = Channel.fromPath("${params.postprocessing.gene2type}", checkIfExists: true).collect()
        gene2title = Channel.fromPath("${params.postprocessing.gene2title}", checkIfExists: true).collect()
        gene2names = Channel.fromPath("${params.postprocessing.gene2names}", checkIfExists: true).collect()
        name2gene = Channel.fromPath("${params.postprocessing.name2gene}", checkIfExists: true).collect()
        gene2loc = Channel.fromPath("${params.postprocessing.gene2loc}", checkIfExists: true).collect()
        gene_gff = Channel.fromPath("${params.postprocessing.gene_gff}", checkIfExists: true).collect()
        std_gene_gff = Channel.fromPath("${params.postprocessing.std_gene_gff}", checkIfExists: true).collect()
        rgn_fn = Channel.fromPath("${params.postprocessing.hapmap_quant.rgn_fn}", checkIfExists: true).collect()
        nn_cdb = Channel.fromPath("${params.postprocessing.nearest_neighbor.nn_cdb}", checkIfExists: true).collect()
        nn_nnlite = Channel.fromPath("${params.postprocessing.nearest_neighbor.nn_nnlite}", checkIfExists: true).collect()
        fingerprint001_b38 = Channel.fromPath("${params.postprocessing.fingerprint001_b38}", checkIfExists: true).collect()
        chrX_het_fingerprint_b38 = Channel.fromPath("${params.postprocessing.chrX_het_fingerprint_b38}", checkIfExists: true).collect()
        chrY_fingerprint_b38 = Channel.fromPath("${params.postprocessing.chrY_fingerprint_b38}", checkIfExists: true).collect()
        popAlleleFreqsDir = Channel.fromPath("${params.postprocessing.ancestry_predictions.popAlleleFreqsDir}", checkIfExists: true).collect()
        ancestry_scripts_dir = Channel.fromPath("${params.postprocessing.ancestry_predictions.scripts_dir}", checkIfExists: true).collect()
        modelParamsFile = Channel.fromPath("${params.postprocessing.ancestry_note_warn.modelParamsFile}", checkIfExists: true).collect()
        ethnicityToModelMappingFile = Channel.fromPath("${params.postprocessing.ancestry_note_warn.ethnicityToModelMappingFile}", checkIfExists: true).collect()
        zToPFile = Channel.fromPath("${params.postprocessing.ancestry_note_warn.zToPFile}", checkIfExists: true).collect()

        // BAM stats
        bam_channel = bam.map { tuple(it[0], it[1]) }
        BAM_FLAGSTAT(bam_channel, bam_stats_flagstat_cfg_env)
        flagstat_logs = BAM_FLAGSTAT.out.flagstat_logs.collect()
        FLAGSTAT_COMBINE(flagstat_logs, bam_stats_flagstat_cfg_env)
        
        BAM_TLEN(bam, bam_stats_tlen_cfg_env)    
        tlen_logs = BAM_TLEN.out.tlen_logs.collect()
        TLEN_COMBINE(tlen_logs, bam_stats_tlen_cfg_env)
        
        BAM_DUP_COUNT(bam_channel, bam_stats_dupcount_cfg_env)
        dup_logs = BAM_DUP_COUNT.out.dup_logs.collect()
        DUP_COUNT_COMBINE(dup_logs, bam_stats_dupcount_cfg_env)

        // BAM contamination testing
        ALIGN_CONTAM_FETCH(bam,
                            aln_contam_cfg_env,
                            aln_contam_cfg_arg)
        bam_fetch = ALIGN_CONTAM_FETCH.out.bam_fetch
        bam_stats_collect = ALIGN_CONTAM_FETCH.out.bam_stats.collect()
        bam_homopolymer_collect = ALIGN_CONTAM_FETCH.out.bam_homopolymer.collect()

        // BLAST
        ALIGN_CONTAM_BLAST_STANDARD(bam_fetch,
                                    blast_std_db,
                                    path_data,
                                    aln_contam_cfg_env,
                                    aln_contam_cfg_arg)
        org_sum_standard_org = ALIGN_CONTAM_BLAST_STANDARD.out.org_sum_standard_org.collect()
        ALIGN_CONTAM_BLAST_ADAPTOR(bam_fetch,
                                    blast_adpt_db,
                                    aln_contam_cfg_env,
                                    aln_contam_cfg_arg)
        count_blast_ngs_adaptor = ALIGN_CONTAM_BLAST_ADAPTOR.out.count_blast_ngs_adaptor.collect()
        ALIGN_CONTAM_BLAST_VECTOR(bam_fetch,
                                    blast_vec_db,
                                    aln_contam_cfg_env,
                                    aln_contam_cfg_arg)
        count_blast_vector = ALIGN_CONTAM_BLAST_VECTOR.out.count_blast_vector.collect()
        ALIGN_CONTAM_BLAST_RNA(bam_fetch,
                                blast_rna_db,
                                path_data,
                                aln_contam_cfg_env,
                                aln_contam_cfg_arg)
        count_blast_rRNA = ALIGN_CONTAM_BLAST_RNA.out.count_blast_rRNA.collect()

        // QC Reports
        ALIGN_CONTAM_SUM_REPORT(bam_stats_collect,
                                bam_homopolymer_collect,
                                aln_contam_cfg_env,
                                aln_contam_cfg_arg)
        fetch_stats = ALIGN_CONTAM_SUM_REPORT.out.fetch_stats
        ALIGN_CONTAM_BLAST_REPORT(count_blast_ngs_adaptor,
                                    count_blast_vector,
                                    count_blast_rRNA,
                                    org_sum_standard_org,
                                    fetch_stats,
                                    path_data,
                                    term_data,
                                    aln_contam_cfg_env,
                                    aln_contam_cfg_arg)

        // Hapmap Quantification
        HAPMAP_QUANT_SPLIT(rgn_fn, hapmap_quant_cfg_env)

        bam_with_splits = bam.combine(HAPMAP_QUANT_SPLIT.out.hapmap_quant_split.flatten())

        HAPMAP_QUANT_B2Q(bam_with_splits, hapmap_quant_cfg_env)

        combine_input_paths = HAPMAP_QUANT_B2Q.out.hapmap_quant_counts
            .groupTuple()
            .map { sample_id, files ->
                // Create a staging directory that contains all files
                tuple(sample_id, files)
            }

        //combine_input_paths = HAPMAP_QUANT_B2Q.out.hapmap_quant_counts
        //    .groupTuple()
        //    .map { sample_id, _files ->
        //        tuple(sample_id, file("${params.output_dir}/results/hapmap_quant/b2q/${sample_id}"))
        //    }

        /*combine_input_paths = HAPMAP_QUANT_B2Q.out.hapmap_quant_counts
            .groupTuple()
            .map { sample_id, files ->
                // Take the directory of the first file for this sample
                def b2q_dir = files.first().parent
                tuple(sample_id, b2q_dir)
            }
        */

/* combine_input_paths = HAPMAP_QUANT_B2Q.out.hapmap_quant_counts
    .groupTuple()
    .tap { grouped ->
        println "[DEBUG] --> GroupTuple stage triggered"
        if (grouped) {
            println "[DEBUG] Received tuple: ${grouped}"
        } else {
            println "[DEBUG] [WARNING] Empty or null groupTuple emission"
        }
    }
    .map { sample_id, files ->
        println "[DEBUG] --> Map stage: Processing sample '${sample_id}'"
        println "[DEBUG] Files list: ${files}"

        if (!files || files.isEmpty()) {
            println "[WARNING] No files found for sample '${sample_id}'"
        }

        def b2q_dir = files?.first()?.parent
        println "[DEBUG] Derived directory for sample '${sample_id}': ${b2q_dir}"

        def resultTuple = tuple(sample_id, b2q_dir)
        println "[DEBUG] Emitting tuple: ${resultTuple}"
        return resultTuple
    }
    .tap { t ->
        println "[DEBUG] --> Tuple emitted downstream: ${t}"
    } */
/*
        // Add subscription to print final emissions before COMBINE
        combine_input_paths.subscribe { t ->
            println "[DEBUG] Subscription -> Sample ID: ${t[0]} | Dir: ${t[1]}"
        } 
*/
        HAPMAP_QUANT_COMBINE(combine_input_paths, hapmap_quant_cfg_env)

        // Generate sample2qfn.txt
        quant_files_ch = HAPMAP_QUANT_COMBINE.out.hapmap_combined_quant.map{ it[1] }.collect()
        GENERATE_SAMPLE2QFN(quant_files_ch)

        // Assay Fingerprinting
        sample2qfn = GENERATE_SAMPLE2QFN.out.sample2qfn.collect()

        ASSAY_FINGERPRINT(sample2qfn,
                        fingerprint001_b38,
                        quant_files_ch)

        // Sample Fingerprinting
        SAMPLE_FINGERPRINT(sample2qfn,
                            fingerprint001_b38,
                            assay2sample,
                            quant_files_ch)

        // Sex Fingerprinting chrX
        SEX_FINGERPRINT_X(sample2qfn,
                        chrX_het_fingerprint_b38,
                        assay2sample,
                        quant_files_ch) 

        // Sex Fingerprinting chrY
        bam_files_ch = bam.map { tuple(it[1], it[2]) }.collect() 
        SEX_FINGERPRINT_Y(sample2bam,
                        chrY_fingerprint_b38,
                        assay2sample,
                        assay2info,
                        genome_aliases,
                        bam_files_ch)

        // Sex Fingerprinting files
        sex_fingerprintX_ch = SEX_FINGERPRINT_X.out.sex_fingerprintX.collect()
        sex_fingerprintY_ch = SEX_FINGERPRINT_Y.out.sex_fingerprintY.collect()

        hapmap_combined_quant = HAPMAP_QUANT_COMBINE.out.hapmap_combined_quant.map { it[1] }.collect()

        // Nearest Neighbor
        if (!params.skip_nearest_neighbor) {
            // Run Nearest Neighbor when there are 2 or more samples used
            NEAREST_NEIGHBOR(HAPMAP_QUANT_COMBINE.out.hapmap_combined_quant,
                            nearest_neighbor_cfg_env,
                            nn_cdb,
                            nn_nnlite)
            MERGE(NEAREST_NEIGHBOR.out.nnout1.collect(),
                            NEAREST_NEIGHBOR.out.nnout2.collect(),
                            nn_cdb,
                            nn_nnlite)
            NN_MERGE(MERGE.out.merge_out.collect(),
                    nearest_neighbor_cfg_env,
                    hapmap_combined_quant,
                    nn_cdb,
                    nn_nnlite)

            NN_NOTE_WARN(NN_MERGE.out.pairwise_distance,
                        assay2sample,
                        assay2info,
                        meta_data,
                        genome_aliases)

            if (!params.skip_ancestry_steps) {
                ANCESTRY_PREDICTIONS(sample2qfn,
                                    quant_files_ch,
                                    assay2info,
                                    popAlleleFreqsDir,
                                    ancestry_scripts_dir,
                                    NN_MERGE.out.position_report)


                ANCESTRY_NOTE_WARN(ANCESTRY_PREDICTIONS.out.structure_outfile,
                                                        assay2sample,
                                                        assay2info,
                                                        meta_data,
                                                        genome_aliases,
                                                        modelParamsFile,
                                                        ethnicityToModelMappingFile,
                                                        zToPFile)
            }
        }

        // Oddity Count
        ODDITY_COUNT_SPLIT(bam, oddity_count_cfg_env, oddity_count_cfg_arg)

        ODDITY_COUNT_XT_INDEX(bam, oddity_count_cfg_env, oddity_count_cfg_arg)

        joined_results = ODDITY_COUNT_SPLIT.out.oddity_count_split
                            .join(ODDITY_COUNT_XT_INDEX.out.oddity_count_xt_index, by: 0)

        ODDITY_COUNT_COUNT(joined_results, gene_gff, oddity_count_cfg_env, oddity_count_cfg_arg)

        ODDITY_COUNT_MERGE_COUNTS(ODDITY_COUNT_COUNT.out.oddity_count_count,
                                oddity_count_cfg_env,
                                oddity_count_cfg_arg)

        raw_oddity_counts = ODDITY_COUNT_MERGE_COUNTS.out.oddity_count_merge_counts.collect()

        // Bias Testing
        BIAS_TESTING_GET_GFF(std_gene_gff,
                                bias_testing_cfg_env,
                                bias_testing_cfg_arg)
        BIAS_TESTING_COUNT(bam,
                            BIAS_TESTING_GET_GFF.out.get_gff,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        bias_counts_collect = BIAS_TESTING_COUNT.out.bias_counts.collect()
        BIAS_TESTING_COMBINE(bias_counts_collect,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        BIAS_TESTING_SORT_COUNT(BIAS_TESTING_COUNT.out.bias_counts,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        sort_counts_collect = BIAS_TESTING_SORT_COUNT.out.sort_counts.collect()
        BIAS_TESTING_REASSORT_COUNTS(sort_counts_collect,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        BIAS_TESTING_SLOPE(BIAS_TESTING_COUNT.out.bias_counts,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        slope_collect = BIAS_TESTING_SLOPE.out.slope_counts.collect()
        BIAS_TESTING_REASSORT_SLOPES(slope_collect,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        reassort_slope_collect = BIAS_TESTING_REASSORT_SLOPES.out.reassort_slopes.collect()
        BIAS_TESTING_DENSITY(reassort_slope_collect,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        density_collect = BIAS_TESTING_DENSITY.out.density_results.collect()
        BIAS_TESTING_FINAL_DENSITY(density_collect,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)
        BIAS_TESTING_SAMPLE_REPORT(BIAS_TESTING_FINAL_DENSITY.out.final_density,
                            bias_testing_cfg_env,
                            bias_testing_cfg_arg)


        // Counts Generation
        if (workflow.profile.contains('test') || 
        workflow.profile.contains('test_bam')) {
            counts_gff = Channel.fromPath("${params.postprocessing.counts_gen.gff}", checkIfExists: true).collect()
            COUNTS_GENERATION_TEST(bam, counts_gff, counts_gen_cfg_env)

            COUNTS_GENERATION_MERGE_TEST(COUNTS_GENERATION_TEST.out.counts_gen, counts_gen_cfg_env)

            raw_counts = COUNTS_GENERATION_MERGE_TEST.out.raw_counts.collect()

        } else {
            counts_gff = Channel.fromPath("${params.postprocessing.counts_gen.gff}", checkIfExists: true).collect()
            COUNTS_GENERATION1(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION2(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION3(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION4(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION5(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION6(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION7(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION8(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION9(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION10(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION11(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION12(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION13(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION14(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION15(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION16(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION17(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION18(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION19(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION20(bam, counts_gff, counts_gen_cfg_env)            
            COUNTS_GENERATION21(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION22(bam, counts_gff, counts_gen_cfg_env)            
            //COUNTS_GENERATION23(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION24(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION25(bam, counts_gff, counts_gen_cfg_env)            
            COUNTS_GENERATION26(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION27(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION28(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION29(bam, counts_gff, counts_gen_cfg_env)
            COUNTS_GENERATION30(bam, counts_gff, counts_gen_cfg_env)

            COUNTS_GENERATION_MERGE(COUNTS_GENERATION1.out.counts_gen1,
                                    COUNTS_GENERATION2.out.counts_gen2,    
                                    COUNTS_GENERATION3.out.counts_gen3,
                                    COUNTS_GENERATION4.out.counts_gen4,
                                    COUNTS_GENERATION5.out.counts_gen5,
                                    COUNTS_GENERATION6.out.counts_gen6,
                                    COUNTS_GENERATION7.out.counts_gen7,
                                    COUNTS_GENERATION8.out.counts_gen8,
                                    COUNTS_GENERATION9.out.counts_gen9,
                                    COUNTS_GENERATION10.out.counts_gen10,
                                    COUNTS_GENERATION11.out.counts_gen11,
                                    COUNTS_GENERATION12.out.counts_gen12,
                                    COUNTS_GENERATION13.out.counts_gen13,
                                    COUNTS_GENERATION14.out.counts_gen14,
                                    COUNTS_GENERATION15.out.counts_gen15,
                                    COUNTS_GENERATION16.out.counts_gen16,
                                    COUNTS_GENERATION17.out.counts_gen17,
                                    COUNTS_GENERATION18.out.counts_gen18,
                                    COUNTS_GENERATION19.out.counts_gen19,
                                    COUNTS_GENERATION20.out.counts_gen20,
                                    COUNTS_GENERATION21.out.counts_gen21,
                                    COUNTS_GENERATION22.out.counts_gen22,
                                    //COUNTS_GENERATION23.out.counts_gen23,
                                    COUNTS_GENERATION24.out.counts_gen24,
                                    COUNTS_GENERATION25.out.counts_gen25,
                                    COUNTS_GENERATION26.out.counts_gen26,
                                    COUNTS_GENERATION27.out.counts_gen27,
                                    COUNTS_GENERATION28.out.counts_gen28,
                                    COUNTS_GENERATION29.out.counts_gen29,
                                    COUNTS_GENERATION30.out.counts_gen30,
                                    counts_gen_cfg_env)

            raw_counts = COUNTS_GENERATION_MERGE.out.raw_counts.collect()
        }

        TEMPLATE_LENGTHS(TLEN_COMBINE.out.template_lengths,
                        assay2sample,
                        assay2info,
                        meta_data,
                        genome_aliases)

        emit:
        raw_counts
        raw_oddity_counts
        gene2type
        gene2title
        gene2names
        name2gene
        gene2loc
        gene_gff
        std_gene_gff
        combine_input_paths
        sex_fingerprintX_ch
        sex_fingerprintY_ch
        sample2qfn
        chrX_het_fingerprint_b38
        chrY_fingerprint_b38
}

