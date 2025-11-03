import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from sklearn.linear_model import LinearRegression
import argparse
import os
import json
from multiprocessing import Pool, cpu_count
import ast

# Parse CLI arguments
parser = argparse.ArgumentParser(description="Compare Kallisto and GSNAP gene expression data.")
#parser.add_argument("--gsnap", required=True, help="Path to GSNAP counts file")
parser.add_argument("--output",required=True, help="Output file path")
parser.add_argument("--generef", required=True, help="transcript_to_gene tab-delimited reference file")
parser.add_argument("--sample_id", required=True, help="name of column to extract")
parser.add_argument("--gsnap_counts", required=True)
parser.add_argument("--threads", type=int, default=None,
                    help="Number of worker processes (pass Nextflow task.cpus here)")

parser.add_argument("--kallisto_abundance", required=True)
args = parser.parse_args()


# File paths
sample_id = args.sample_id
#sample = sample_id.split(".")[0]
sample = sample_id  # use the full long ID that matches the GSNAP column
output_dir = args.output
output_dir = args.output.rstrip('/')
gsnap_file = args.gsnap_counts
print(f"Gsnap counts path is: {gsnap_file}")
#gsnap_file = os.path.join(output_dir,"results","raw_counts",f"simplistic_sample_level_counts.txt")
#print(f"Gsnap counts path is: {gsnap_file}")
reference_human = args.generef
transcript_to_gene_file = reference_human

# Load the transcript-to-gene mapping file
def choose_sep(path, max_lines=50):
    with open(path, "rb") as f:
        for _ in range(max_lines):
            line = f.readline()
            if not line:
                break
            s = line.decode("utf-8", errors="ignore").strip()
            if not s or s.startswith("#"):
                continue
            if "\t" in s:
                return "\t", {}
            else:
                # use regex for any whitespace; needs the Python engine
                return r"\s+", {"engine": "python"}
    return r"\s+", {"engine": "python"}

sep, extra_kwargs = choose_sep(transcript_to_gene_file)
transcript_to_gene = pd.read_csv(
    transcript_to_gene_file,
    sep=sep,
    header=None,
    names=["transcript_id", "gene_name"],
    dtype={0: str, 1: str},
    **extra_kwargs
)
label = "TAB" if sep == "\t" else sep
print(f"[INFO] Detected delimiter for generef: {label}")

#print("Loading transcript-to-gene mapping...")
#transcript_to_gene = pd.read_csv(
#    transcript_to_gene_file, sep=" ", header=None, names=["transcript_id", "gene_name"]
#)

# Load GSNAP data
print("Loading GSNAP data...")
gsnap_data = pd.read_csv(gsnap_file, sep="\t")
#gsnap_total = gsnap_data[gsnap_data["Source\tUnique/Total"].str.contains("Total")]
gsnap_total = gsnap_data[gsnap_data["Unique/Total"] == "Total"]
gsnap_total = gsnap_total.rename(columns={"GeneSymbol": "gene_name"})

#####
# Identify the sample columns (those to the right of "Total")
sample_columns = gsnap_total.columns[gsnap_total.columns.get_loc("Total") + 1:]

    # File paths for this sample

gene_results_file = os.path.join(f"{sample_id}_gene_results.tsv")
combined_results_file = os.path.join(f"{sample_id}_combined_gene_results.tsv")
output_merged = os.path.join(f"{sample_id}_kallisto_gsnap.tsv")
output_gt1 = os.path.join(f"{sample_id}_kallisto_gsnap_diff_gt1.tsv")
output_gt2 = os.path.join(f"{sample_id}_kallisto_gsnap_diff_gt2.tsv")
summary_file = os.path.join(f"{sample_id}_summary.txt")


# read into the existing variable name
kallisto_df = pd.read_csv(args.kallisto_abundance, sep="\t").rename(columns={"target_id": "transcript_id"})


#kallisto_df = pd.read_csv(kallisto_abundance, sep="\t").rename(columns={"target_id":"transcript_id"})


# Process Kallisto data
kallisto_df = kallisto_df.rename(columns={"target_id": "transcript_id"})
# Function to process a chunk of the data
def process_chunk(chunk):
    return pd.merge(chunk, transcript_to_gene, how="left", left_on="transcript_id", right_on="transcript_id")

# Split the kallisto abundance file into chunks
#num_chunks = cpu_count()
#chunks = np.array_split(kallisto_df, num_chunks)
threads = args.threads
num_workers = max(1, int(threads))
num_slices = max(num_workers, 1)

chunks = np.array_split(kallisto_df, num_slices)

print(f"[INFO] Using {num_workers} worker(s) (Nextflow task.cpus).")
if num_workers == 1:
    processed_chunks = list(map(process_chunk, chunks))
else:
    with Pool(processes=num_workers) as pool:
        # optional chunksize for better load-balance with uneven chunk sizes
        processed_chunks = pool.map(process_chunk, chunks, chunksize=1)

result = pd.concat(processed_chunks, ignore_index=True)

# Save kallisto  gene-level results
result.to_csv(gene_results_file, sep="\t", index=False)
print(f"Gene-level results saved to {gene_results_file}.")

# Combine transcripts to genes
gene_data = (
    result.groupby("gene_name", as_index=False)
    .agg({
        "est_counts": "mean",
        "tpm": "mean",
        "transcript_id": lambda x: ";".join(x)
   })
)
gene_data.to_csv(combined_results_file, sep="\t", index=False)
print(f"Combined results saved to {combined_results_file}.")


# Extract GSNAP data for the current sample
#gsnap_sample_df = gsnap_total[["gene_name", sample]].rename(columns={sample_id: "gsnap_counts"})
gsnap_sample_df = gsnap_total[["gene_name", sample_id]].rename(columns={sample_id: "gsnap_counts"})
# Merge Kallisto and GSNAP data
combined_df = gene_data.merge(gsnap_sample_df, left_on="gene_name", right_on="gene_name", how="outer").fillna(0)
combined_df.to_csv(combined_results_file, sep="\t", index=False)



#######
# Log transformation
print("Performing log transformation...")
combined_df["log_est_counts"] = np.log10(combined_df["est_counts"] + 1)
combined_df["log_sample_id_counts"] = np.log10(combined_df["gsnap_counts"] + 1)

# Calculate differences and standard deviations
print("Calculating differences and standard deviations...")
combined_df["difference"] = abs(combined_df["est_counts"] - combined_df["gsnap_counts"])
std_dev = combined_df["difference"].std()
combined_df["std_deviation"] = combined_df["difference"] / std_dev

# Save merged data
combined_df.to_csv(output_merged, sep="\t", index=False)
merged = combined_df
# Create subsets
subset_gt1 = merged[merged["std_deviation"].abs() > 1]
subset_gt2 = merged[merged["std_deviation"].abs() > 2]
subset_gt1.to_csv(output_gt1, sep="\t", index=False)
subset_gt2.to_csv(output_gt2, sep="\t", index=False)

# Summary metrics
print("Generating summary metrics...")
kallisto_nonzero = (gene_data["est_counts"] > 0).sum()
gsnap_nonzero = (gsnap_sample_df["gsnap_counts"] > 0).sum()
both_nonzero = ((merged["est_counts"] > 0) & (merged["gsnap_counts"] > 0)).sum()
positive_diff = (merged["difference"] > 0).sum()

summary = f"""
Summary Metrics:
----------------
Genes with counts > 0 in Kallisto: {kallisto_nonzero}
Genes with counts > 0 in GSNAP: {gsnap_nonzero}
Genes with counts > 0 in both: {both_nonzero}

Differences:
- Standard deviation: {std_dev:.2f}
- Genes with differences > 1 std dev: {len(subset_gt1)}
- Genes with differences > 2 std dev: {len(subset_gt2)}

Expression Comparison:
- Genes with higher expression in GSNAP: {positive_diff}
"""

with open(summary_file, "w") as f:
    f.write(summary)

# Scatterplot
print("Creating scatterplot...")
plt.figure(figsize=(10, 6))
plt.scatter(merged["log_est_counts"], merged["log_sample_id_counts"], alpha=0.6, label="Genes")

# Add line of best fit
x = merged["log_est_counts"].values.reshape(-1, 1)
y = merged["log_sample_id_counts"].values.reshape(-1, 1)
model = LinearRegression().fit(x, y)
predicted = model.predict(x)
plt.plot(merged["log_est_counts"], predicted, color="red", label=f"Best Fit (R²={model.score(x, y):.2f})")

plt.xlabel("Log10(Kallisto est_counts)")
plt.ylabel(f"Log10(GSNAP {sample_id}_counts)")
plt.title("Kallisto vs. GSNAP Gene Expression")
plt.legend()
plt.grid(True)
plt.savefig(os.path.join(f"{sample_id}_scatterplot.png"))
plt.close()

print(f"All results saved. Summary metrics in {summary_file}.")

