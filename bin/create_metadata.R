#!/usr/bin/env Rscript

# Check if arguments are passed
args <- commandArgs(trailingOnly = TRUE)

# Validate arguments
if (length(args) < 2) {
  stop("Usage: create_metadata.R <sample_ids> <meta_data_file>")
}

# Get arguments
sample_ids_str <- args[1]
meta_data_file <- args[2]

# Convert the input string of sample IDs into a character vector
sample_ids <- unlist(strsplit(sample_ids_str, ","))

# ---------------------------
# Step 1: Create assay2sample.txt
# ---------------------------
write.table(data.frame(SampleID = sample_ids, SampleID = sample_ids), 
            file = "assay2sample.txt", sep = "\t", quote = FALSE, 
            row.names = FALSE, col.names = FALSE)

# ---------------------------
# Step 2: Create assay2info.txt
# ---------------------------
assay_info <- data.frame(
  AssayID = sample_ids,
  SampleID = sample_ids,
  MachineID = rep(".", length(sample_ids)),
  RunNum = rep(".", length(sample_ids)),
  FlowCellID = rep(".", length(sample_ids)),
  LaneNum = rep(".", length(sample_ids))
)

write.table(assay_info, file = "assay2info.txt", sep = "\t", quote = FALSE, 
            row.names = FALSE)

### new chunk from online suggestion to handle multiple fields
# ---------------------------
# Step 3: Clean and Update Metadata
# ---------------------------

# Read metadata file as a data frame
meta_df <- read.delim(meta_data_file, header = TRUE, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

# Extract the base sample ID (prefix before "_") from each batch sample
# sample_id_expanded <- data.frame(
#   batch_id = sample_ids,
#   base_id = sub("_.*", "", sample_ids),
#   stringsAsFactors = FALSE
# )
sample_id_expanded <- data.frame(
  batch_id = sample_ids,
  base_id = sub("_(batch_.*|NOBATCH)$", "", sample_ids),
  stringsAsFactors = FALSE
)

cat("DEBUG: sample_id_expanded:\n")
print(sample_id_expanded)

# Initialize output metadata with duplicated rows
meta_updated <- do.call(rbind, lapply(seq_len(nrow(sample_id_expanded)), function(i) {
  batch_id <- sample_id_expanded$batch_id[i]
  base_id <- sample_id_expanded$base_id[i]
  
  matched_rows <- meta_df[meta_df$sample.id == base_id, ]
  
  if (nrow(matched_rows) == 0) {
    warning(sprintf("No metadata row found for sample ID '%s'", base_id))
    return(NULL)
  }

  # Replace sample.id and sample.alias fields (optional: group_name, etc.)
  matched_rows$sample.id <- batch_id
  matched_rows$sample.alias <- batch_id
  matched_rows$sample.group_name <- batch_id
  
  return(matched_rows)
}))

# Write updated metadata
write.table(meta_updated, file = "meta_data.txt", sep = "\t", quote = FALSE, row.names = FALSE)
cat("Metadata file duplicated per batch sample and written as tab-delimited.\n")

