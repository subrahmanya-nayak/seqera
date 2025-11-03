include { FQTOOLS_FASTX                      } from "./modules/fqtools_fastx.nf"
include { FQTOOLS_COMBINE_FASTX              } from "./modules/fqtools_fastx.nf"
include { FQTOOLS_KMER                       } from "./modules/fqtools_kmer.nf"
include { FQTOOLS_COMBINE_KMER               } from "./modules/fqtools_kmer.nf"
include { CONTAM_TESTING_FETCH               } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_BLAST_STANDARD      } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_BLAST_ADAPTOR       } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_BLAST_VECTOR        } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_BLAST_RNA           } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_BLAST_REPORT        } from "./modules/contam_testing.nf"
include { CONTAM_TESTING_SUM_REPORT          } from "./modules/contam_testing.nf"
include { COUNT_READS                        } from "./modules/count_reads.nf"
include { SPLIT_FASTQ_FILES1                 } from "./modules/split_fastq_files.nf"
include { SPLIT_FASTQ_FILES2                 } from "./modules/split_fastq_files.nf"
include { SPLIT_FASTQ_FILES3                 } from "./modules/split_fastq_files.nf"
include { CUTADAPT                           } from './modules/cutadapt.nf'
include { RUN_GSNAP as RUN_GSNAP1            } from "./modules/run_gsnap.nf"
include { RUN_GSNAP as RUN_GSNAP2            } from "./modules/run_gsnap.nf"
include { RUN_GSNAP as RUN_GSNAP3            } from "./modules/run_gsnap.nf"
include { GENERATE_ALIGNMENT_STATS as STATS1 } from "./modules/generate_alignment_stats.nf"
include { GENERATE_ALIGNMENT_STATS as STATS2 } from "./modules/generate_alignment_stats.nf"
include { GENERATE_ALIGNMENT_STATS as STATS3 } from "./modules/generate_alignment_stats.nf"
include { SAM_TO_BAM as BAM1 } from "./modules/sam_to_bam.nf"
include { SAM_TO_BAM as BAM2 } from "./modules/sam_to_bam.nf"
include { SAM_TO_BAM as BAM3 } from "./modules/sam_to_bam.nf"
include { GATHER_BAMS } from "./modules/gather_bams.nf"
include { COMBINE_STATS } from "./modules/combine_stats.nf"
include { KALLISTO_QUANT } from "./modules/kallisto_test.nf"
include { CONCATENATE_FASTQ } from "./modules/kallisto_test.nf"
include { REPORT_FAILED_CHUNKS } from "./modules/report_failed_chunks.nf"
include { BASE_QUALITY } from './modules/base_quality.nf'
include { GENEARTE_SAMPLE2BAM         } from "./modules/gather_bams.nf"


workflow PREPROCESSING {
    take:
        reads
        assay2sample
        assay2info
        meta_data

    main:
        // Load all cfg files
        fqtools_cfg_env = Channel.fromPath("${params.preprocessing.fqtools.cfg_env}", checkIfExists: true).collect()
        fqtools_cfg_arg = Channel.fromPath("${params.preprocessing.fqtools.cfg_arg}", checkIfExists: true).collect()
        contam_testing_cfg_env = Channel.fromPath("${params.preprocessing.contam_testing.cfg_env}", checkIfExists: true).collect()
        contam_testing_cfg_arg = Channel.fromPath("${params.preprocessing.contam_testing.cfg_arg}", checkIfExists: true).collect()
        genome_aliases = Channel.fromPath("${params.preprocessing.base_quality.genome_aliases}", checkIfExists: true).collect()
        gsnap_ref = Channel.fromPath("${params.gsnap.reference_dir}", checkIfExists: true).collect()

        // Generate quality reports using the Fastx toolkit
        FQTOOLS_FASTX(reads,
                    fqtools_cfg_env,
                    fqtools_cfg_arg)

        fastx_reports = FQTOOLS_FASTX.out.fastx_reports.collect()
        FQTOOLS_COMBINE_FASTX(fastx_reports,
                        fqtools_cfg_env,
                        fqtools_cfg_arg)
        FQTOOLS_KMER(reads,
                    fqtools_cfg_env,
                    fqtools_cfg_arg)

        kmer_reports = FQTOOLS_KMER.out.kmer_reports.collect()
        FQTOOLS_COMBINE_KMER(kmer_reports,
                        fqtools_cfg_env,
                        fqtools_cfg_arg)

        if (workflow.profile.contains('docker')) {
            classpath = '/lib/javacodes/util/qc_note_warn/fastq_qc/'
            BASE_QUALITY(FQTOOLS_COMBINE_FASTX.out.fastx_combine,
                   assay2sample,
                   assay2info,
                   meta_data,
                   genome_aliases,
                   classpath)
        } else {
            classpath = "${params.preprocessing.base_quality.java_env}"
            BASE_QUALITY(FQTOOLS_COMBINE_FASTX.out.fastx_combine,
                  assay2sample,
                  assay2info,
                  meta_data,
                  genome_aliases,
                  classpath)
        }

        // Load blast db
        blast_std_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.standard.d}", checkIfExists: true).collect()
        blast_adpt_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.adaptor.d}", checkIfExists: true).collect()
        blast_vec_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.vector.d}", checkIfExists: true).collect()
        blast_rna_db = Channel.fromPath("${params.preprocessing.contam_testing.blast.rRNA.d}", checkIfExists: true).collect()
        path_data = Channel.fromPath("${params.preprocessing.contam_testing.org_sum.p}", checkIfExists: true).collect()
        term_data = Channel.fromPath("${params.preprocessing.contam_testing.final_org.p}", checkIfExists: true).collect()

        // Fastq contamination testing
        CONTAM_TESTING_FETCH(reads,
                            contam_testing_cfg_env,
                            contam_testing_cfg_arg)

        fq_fetch = CONTAM_TESTING_FETCH.out.fq_fetch
        fq_stats_collect = CONTAM_TESTING_FETCH.out.fq_stats.collect()
        fq_homopolymer_collect = CONTAM_TESTING_FETCH.out.fq_homopolymer.collect()

        // BLAST
        CONTAM_TESTING_BLAST_STANDARD(fq_fetch,
                                    blast_std_db,
                                    path_data,
                                    contam_testing_cfg_env,
                                    contam_testing_cfg_arg)

        org_sum_standard_org = CONTAM_TESTING_BLAST_STANDARD.out.org_sum_standard_org.collect()
        CONTAM_TESTING_BLAST_ADAPTOR(fq_fetch,
                                    blast_adpt_db,
                                    contam_testing_cfg_env,
                                    contam_testing_cfg_arg)

        count_blast_ngs_adaptor = CONTAM_TESTING_BLAST_ADAPTOR.out.count_blast_ngs_adaptor.collect()
        CONTAM_TESTING_BLAST_VECTOR(fq_fetch,
                                    blast_vec_db,
                                    contam_testing_cfg_env,
                                    contam_testing_cfg_arg)

        count_blast_vector = CONTAM_TESTING_BLAST_VECTOR.out.count_blast_vector.collect()
        CONTAM_TESTING_BLAST_RNA(fq_fetch,
                                blast_rna_db,
                                path_data,
                                contam_testing_cfg_env,
                                contam_testing_cfg_arg)

        count_blast_rRNA = CONTAM_TESTING_BLAST_RNA.out.count_blast_rRNA.collect()

        // QC Reports
        CONTAM_TESTING_SUM_REPORT(fq_stats_collect,
                                fq_homopolymer_collect,
                                contam_testing_cfg_env,
                                contam_testing_cfg_arg)

        fetch_stats = CONTAM_TESTING_SUM_REPORT.out.fetch_stats
        CONTAM_TESTING_BLAST_REPORT(count_blast_ngs_adaptor,
                                    count_blast_vector,
                                    count_blast_rRNA,
                                    org_sum_standard_org,
                                    fetch_stats,
                                    path_data,
                                    term_data,
                                    contam_testing_cfg_env,
                                    contam_testing_cfg_arg)


// Scatter-Gather
    // Step 0: Define Input Samples
    input_fastq_files = reads.map { sample_id, r1, r2 -> tuple(sample_id, file(r1), file(r2), "round1") }

    // Step 1: Count Reads
    read_counts = COUNT_READS(input_fastq_files)

    // Step 2: Split FastQ Files (Flattened Output)
    initial_chunks = SPLIT_FASTQ_FILES1(read_counts)

    initial_chunks_flat = initial_chunks.flatMap { sample_id, r1_list, r2_list, round ->
        // Ensure r1_list and r2_list are lists of File objects
        def r1_chunks = (r1_list instanceof List ? r1_list : [r1_list]).collect { file(it) }
        def r2_chunks = (r2_list instanceof List ? r2_list : [r2_list]).collect { file(it) }

        // Combine R1 and R2 chunks into tuples
        r1_chunks.indices.collect { idx ->
            tuple(sample_id, r1_chunks[idx], r2_chunks[idx], round)
        }
    }

    // Step 3: Cutadapt Trimming
    trimmed_chunks = CUTADAPT(initial_chunks_flat)

if (!params.skip_kallisto) {
	// Run KALLISTO_QUANT
	//reconcatenate the cutadapt reads
    // Step 3.1: Concatenate FASTQ Files by Sample //updated to handle any number of "." appearances in the sample name 
	// Step 3.1: Concatenate FASTQ Files by Sample
	// Derive true_sample_id from the actual R1 filename:
// 1) take everything before the LAST ".part_<digits>"
// 2) then drop a trailing "_R1_###" or "_R2_###" if present
    grouped_chunks = trimmed_chunks
    .map { sample_id, r1, r2, round ->
          // Prefer R1 name; fall back to R2 if needed
        def fname = (r1?.name ?: r2.name) as String

        // Capture everything before the LAST ".part_<digits>"
        def m = (fname =~ /(.*)\.part_\d+.*$/)
        def prefix = m.find() ? m.group(1) : fname

        // Remove a trailing "_R1_###" or "_R2_###" (or just _R1/_R2)
        def true_sample_id = prefix.replaceFirst(/_R[12](?:_\d+)?$/, "")

        tuple(true_sample_id, r1, r2)
    }
    .groupTuple()

    /*  grouped_chunks = trimmed_chunks  //this is the old code chunk 
         .map { sample_id, r1, r2, round ->
        // Split the name by the first '.' and keep the first part
        def base_name = sample_id.split('\\.')[0]

        // Remove "_R1" or "_R2" from the base name to get the true sample ID
        def true_sample_id = base_name.replaceAll(/_R[12]$/, "")

        tuple(true_sample_id, r1, r2)
         }
        .groupTuple() // Group by true_sample_id */
	// Step 3.2: Call the CONCATENATE_FASTQ process
	concatenated_chunks = CONCATENATE_FASTQ(grouped_chunks)
	//print new_samples
	// Step 3.3: Run Kallisto Quantification
	kallisto_index = file(params.kallisto_index)

	kallisto_results = KALLISTO_QUANT(concatenated_chunks, kallisto_index)

}else {
    kallisto_results = Channel.empty()
}

    // Step 4: Run GSNAP for Round 1
    gsnap1_results = RUN_GSNAP1(trimmed_chunks, gsnap_ref)

    // Step 5: Filter and Separate Successful and Failed Chunks
    gsnap1_chunks_with_status = gsnap1_results.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round)
    }

    gsnap1_successful_chunks = gsnap1_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "success"
    }

    failed_chunks_round1 = gsnap1_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "failure"
    }

    // Step 6: Stats and BAM Conversion for Successful Chunks (Round 1)
    stats1_input = gsnap1_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, input_reads, round)
    }
    stats1 = STATS1(stats1_input)

    bam1 = BAM1(gsnap1_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, round)
    })
   // Step 7: Resplit Failed Chunks for Round 2
    resplit_chunks2 = SPLIT_FASTQ_FILES2(failed_chunks_round1.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        def read_counts_file_path = file("${params.output_dir}/results/scatter_gather/${sample_id}/scatter/count_reads/${sample_id}_read_counts_chunks.txt")
        tuple(sample_id, read_counts_file_path, r1, r2, "round2")
    })

    // Flatten Resplit Chunks for Round 2
    resplit_chunks2_flat = resplit_chunks2.flatMap { sample_id, r1_list, r2_list, round ->
        def r1_chunks = (r1_list instanceof List ? r1_list : [r1_list]).collect { file(it) }
        def r2_chunks = (r2_list instanceof List ? r2_list : [r2_list]).collect { file(it) }

        r1_chunks.indices.collect { idx ->
            tuple(sample_id, r1_chunks[idx], r2_chunks[idx], round)
        }
    }

    // Step 8: Run GSNAP for Round 2
    gsnap2_results = RUN_GSNAP2(resplit_chunks2_flat, gsnap_ref)

    // Step 9: Filter GSNAP2 Results
    gsnap2_chunks_with_status = gsnap2_results.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round)
    }
    gsnap2_successful_chunks = gsnap2_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "success"
    }

    failed_chunks_round2 = gsnap2_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "failure"
    }

    // Step 10: Stats and BAM Conversion for Successful Chunks (Round 2)
    stats2_input = gsnap2_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, input_reads, round)
    }
    stats2 = STATS2(stats2_input)

    bam2 = BAM2(gsnap2_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, round)
    })
    // Step 11: Resplit Failed Chunks for Round 3
    resplit_chunks3 = SPLIT_FASTQ_FILES3(failed_chunks_round2.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        def read_counts_file_path = file("${params.output_dir}/results/scatter_gather/${sample_id}/scatter/count_reads/${sample_id}_read_counts_chunks.txt")
        tuple(sample_id, read_counts_file_path, r1, r2, "round3")
    })

    // Flatten Resplit Chunks for Round 3
    resplit_chunks3_flat = resplit_chunks3.flatMap { sample_id, r1_list, r2_list, round ->
        def r1_chunks = (r1_list instanceof List ? r1_list : [r1_list]).collect { file(it) }
        def r2_chunks = (r2_list instanceof List ? r2_list : [r2_list]).collect { file(it) }

        r1_chunks.indices.collect { idx ->
            tuple(sample_id, r1_chunks[idx], r2_chunks[idx], round)
        }
    }

    // Step 12: Run GSNAP for Round 3
    gsnap3_results = RUN_GSNAP3(resplit_chunks3_flat, gsnap_ref)

    // Step 13: Filter GSNAP2 Results
    gsnap3_chunks_with_status = gsnap3_results.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round)
    }
    gsnap3_successful_chunks = gsnap3_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "success"
    }

    failed_chunks_round3 = gsnap3_chunks_with_status.filter { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        status_file.text.trim() == "failure"
    }

    // Step 14: Stats and BAM Conversion for Successful Chunks (Round 3)
    stats3_input = gsnap3_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, input_reads, round)
    }

    // Generate Stats3
    stats3 = STATS3(stats3_input)

    bam3 = BAM3(gsnap3_successful_chunks.map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
        tuple(sample_id, sam_file, round)
    })

    // Step 15: Combine bams and stats
    all_bam_files = bam1.concat(bam2).concat(bam3)
        .map { sample_id, bam_file, round -> tuple(sample_id, bam_file) }
        .groupTuple()
    gathered_bams = GATHER_BAMS(all_bam_files)

    // Generate sample2bam.txt
    bam_files_ch = gathered_bams.map { tuple(it[1], it[2]) }.collect() // Extract the BAM and Bai files
    GENEARTE_SAMPLE2BAM(bam_files_ch)
    sample2bam = GENEARTE_SAMPLE2BAM.out.sample2bam.collect()

  // Combine Stats
    all_stats_files = stats1.concat(stats2).concat(stats3)
        .map { sample_id, stats_file, round -> tuple(sample_id, stats_file) }
        .groupTuple()
    combined_stats = COMBINE_STATS(all_stats_files)

    // Report Failed Chunks
    grouped_failed_chunks = Channel
        .empty() // Start with an empty channel
        .concat(failed_chunks_round1)
        .concat(failed_chunks_round2)
        .concat(failed_chunks_round3)
        .map { sample_id, r1, r2, sam_file, status_file, gsnap_log, input_reads, round ->
            tuple(sample_id, r1, r2, sam_file, status_file, gsnap_log, round)
        }
        .groupTuple()

    // Create Failed Chunks report
    failed_chunks_summary = REPORT_FAILED_CHUNKS(grouped_failed_chunks)

    emit:
        bam = gathered_bams
        blast_std_db
        blast_adpt_db
        blast_vec_db
        blast_rna_db
        path_data
        term_data
        genome_aliases
        sample2bam
        kallisto_results
}
