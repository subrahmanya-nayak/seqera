
include { JCODE_BATCH_SEPARATOR1 } from "./modules/java_batch_separator.nf"
include { JCODE_BATCH_SEPARATOR2 } from "./modules/java_batch_separator.nf"
include { CREATE_SAMPLESHEET     } from "./modules/create_samplesheet.nf"
include { CREATE_SAMPLESHEET_SLURM } from "./modules/create_samplesheet_slurm.nf"
include { CREATE_METADATA        } from "./modules/create_metadata.nf"

include { FASTQVP               } from "./modules/javacodes.nf" 
//include { FASTQVP2               } from "./modules/javacodes.nf"

workflow INPUTPROCESSING {
    take:
    sample_sheet
    meta_data

    main:
    parsed_samples = Channel
        .fromPath(sample_sheet)
        .splitCsv(header: false, sep: '\t')
        .map { row ->
            tuple(
                row[0] as String, // Sample ID at index 0
                file(row[1]),     // R1 file path at index 1
                file(row[2])      // R2 file path at index 2
            )
        }

    // print parsed samples
    parsed_samples.subscribe { sample ->
        println "Sample ID: ${sample[0]}, Reads 1: ${sample[1]}, Reads 2: ${sample[2]}"
    }
// insert working lines 
    // print parsed samples
    parsed_samples.subscribe { sample ->
        println "Sample ID: ${sample[0]}, Reads 1: ${sample[1]}, Reads 2: ${sample[2]}"
    }
/*     //new chunk
    renamed_samples = parsed_samples.map { sample_id, r1, r2 ->

    println "[DEBUG] Processing sample: ${sample_id}"
    println "[DEBUG] Original R1 file: ${r1}"
    println "[DEBUG] Original R2 file: ${r2}"

    def rename_fastq = { File fq, String read_marker ->
        def base = fq.getName()
        println "[DEBUG] Inspecting FASTQ file: ${base}"

        // Match suffix like _R1.fastq.gz, _R1_001.fq.gz, etc.
        def match = base =~ /(_${read_marker}(?:_[0-9]+)?\.(?:f(ast)?q\.gz|fq\.gz))$/
        if (!match) {
            throw new RuntimeException("Filename does not match expected pattern for ${read_marker}: ${base}")
        }

        def suffix = match[0][1]  // The matched read suffix
        def new_name = "${sample_id}${suffix}"
        println "[DEBUG] New filename will be: ${new_name}"

        def renamed = fq.getParent() ? new File(fq.getParent(), new_name) : new File(new_name)

        if (fq.getName() != new_name && !renamed.exists()) {
            println "[DEBUG] Creating symlink: ${fq} -> ${renamed}"
            fq.symlink(renamed)
        } else if (fq.getName() == new_name) {
            println "[DEBUG] No renaming needed: ${fq.getName()} already matches sample_id"
        } else if (renamed.exists()) {
            println "[DEBUG] Skipping symlink: ${renamed} already exists"
        }

        return renamed
    }

    def new_r1 = rename_fastq(r1, "R1")
    def new_r2 = rename_fastq(r2, "R2")

    println "[DEBUG] Renamed R1: ${new_r1}"
    println "[DEBUG] Renamed R2: ${new_r2}"

    tuple(sample_id, new_r1, new_r2)
} */
    // Run the Java process (independent of the parsed_samples output)
    if (workflow.profile.contains('docker')) {
        classpath = '/lib/javacodes/util/'
        jcode_batch_separator_ch1 = JCODE_BATCH_SEPARATOR1(parsed_samples, classpath)
        jcode_batch_separator_ch2 = JCODE_BATCH_SEPARATOR2(parsed_samples, classpath)
    } else {
        classpath = "${params.inputprocessing.java_codes.java_env}"
        jcode_batch_separator_ch1 = JCODE_BATCH_SEPARATOR1(parsed_samples, classpath)
        jcode_batch_separator_ch2 = JCODE_BATCH_SEPARATOR2(parsed_samples, classpath)
    }

    // create_samplesheet_ch = CREATE_SAMPLESHEET(JCODE_BATCH_SEPARATOR1.out.collect(),
    //    JCODE_BATCH_SEPARATOR2.out.collect(), meta_data)
   def create_samplesheet_result =
    workflow.profile.contains('docker') ?
   CREATE_SAMPLESHEET(
        JCODE_BATCH_SEPARATOR1.out.collect(),
        JCODE_BATCH_SEPARATOR2.out.collect(),
        meta_data
    ) :
    CREATE_SAMPLESHEET_SLURM(
        JCODE_BATCH_SEPARATOR1.out.collect(),
        JCODE_BATCH_SEPARATOR2.out.collect(),
        meta_data
    )
    // View fastqs channel output from whichever CREATE_SAMPLESHEET variant was selected
   def create_samplesheet_fastqs_ch = create_samplesheet_result.fastqs_ch
   def create_samplesheet_meta_data_ch = create_samplesheet_result.meta_data_ch
   def create_samplesheet_ch = create_samplesheet_result.create_samplesheet_ch
   // Assuming fastqs_ch is: tuple path("*R1*.fq.gz"), path("*R2*.fq.gz")
   // Step 1: flatten the channel of tuples
  create_samplesheet_result.fastqs_ch
   .map { List r1s, List r2s ->

    assert r1s.size() == r2s.size() : "Mismatched number of R1 and R2 files"

       return r1s.indices.collect { i ->
            def r1 = r1s[i]
            def r2 = r2s[i]
            def sample_id = r1.getName().replaceFirst(/_R1(_001)?\.fq\.gz$/, '')

             println "DEBUG: Tuple => sample_id: ${sample_id}, R1: ${r1}, R2: ${r2}"
             tuple(sample_id, r1, r2) //emit is the wrong syntax 

        }
    } 
    .flatMap { it } 
    .set{new_samples}

     println "[DEBUG] new_samples_for_ids"
     new_samples.view()
   new_samples_for_ids = new_samples  // clone reference for separate use
    sample_ids_ch = new_samples_for_ids.map { tuple3 -> 
    def sid = tuple3[0]
//    println "[DEBUG] Collecting sample ID: ${sid}"
    return sid
}
  .collect()  


 

    // Create Metadata

    CREATE_METADATA(sample_ids_ch, meta_data)
    assay2sample = CREATE_METADATA.out.assay2sample
    assay2info = CREATE_METADATA.out.assay2info
    meta_data = CREATE_METADATA.out.meta_data


    // Fastq Validator

    if (workflow.profile.contains('docker')) {
        classpath = '/lib/javacodes/util/'
        jcodes_samples = FASTQVP(new_samples, classpath)
    } else {
        classpath = "${params.inputprocessing.java_codes.java_env}"
        jcodes_samples = FASTQVP(new_samples, classpath)
    }

    emit:
        reads = new_samples
        assay2sample
        assay2info
        meta_data

 
 }
