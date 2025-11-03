#!/usr/bin/env python3

import argparse
import os
import sys
from pathlib import Path

def extract_sample_id(filename):
    """Extract sample ID by removing _R1 or _R2 and beyond"""
    basename = os.path.basename(filename)
    for marker in ["_R1", "_R2"]:
        if marker in basename:
            return basename.split(marker)[0]
    return None

def main():
    parser = argparse.ArgumentParser(description="Create sample sheet tuples for Nextflow")
    parser.add_argument("-path", required=True, help="Input directory containing FASTQ files")
    args = parser.parse_args()

    fq_dir = Path(args.path)
    fastqs = list(fq_dir.glob("*.fq.gz"))

    # Group by sample
    sample_dict = {}
    for fq in fastqs:
        sample_id = extract_sample_id(fq.name)
        if not sample_id:
            print(f"# ⚠️ Skipping malformed filename: {fq.name}", file=sys.stderr)
            continue

        sample_entry = sample_dict.setdefault(sample_id, {})
        if "_R1" in fq.name:
            sample_entry["read1"] = fq.resolve()
        elif "_R2" in fq.name:
            sample_entry["read2"] = fq.resolve()

    # Emit lines as: sample_id \t read1 \t read2
    for sample_id, reads in sample_dict.items():
        if "read1" in reads and "read2" in reads:
            print(f"{sample_id}\t{reads['read1']}\t{reads['read2']}")
        else:
            print(f"# ⚠️ Skipping incomplete sample: {sample_id}", file=sys.stderr)

if __name__ == "__main__":
    main()

