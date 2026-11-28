#!/usr/bin/env python3
"""
Supplementary Table S2 Generator (Post-Trimming Quality Audit)
Formats FastQC trimmed sequencing quality metrics into standardized supplementary format.
"""

import json
import csv
import os
import argparse
import sys

def parse_args():
    parser = argparse.ArgumentParser(description="Generate Supplementary Table S2 from post-trimming MultiQC JSON data.")
    parser.add_argument("--input", default="./results/02_multiqc_trimmed/multiqc_trimmed_report_data/multiqc_data.json",
                        help="Path to trimmed MultiQC data.json file (default: ./results/02_multiqc_trimmed/multiqc_trimmed_report_data/multiqc_data.json)")
    parser.add_argument("--output", default="./results/summary_tables/Supplementary_Table_S2_PostTrim_QC.csv",
                        help="Output path for Supplementary Table S2 CSV (default: ./results/summary_tables/Supplementary_Table_S2_PostTrim_QC.csv)")
    return parser.parse_args()

def main():
    args = parse_args()

    if not os.path.exists(args.input):
        sys.stderr.write(f"ERROR: Input MultiQC data file not found: {args.input}\n")
        sys.exit(1)

    os.makedirs(os.path.dirname(os.path.abspath(args.output)), exist_ok=True)

    with open(args.input, "r", encoding="utf-8") as f:
        data = json.load(f)

    fastqc_data = data.get("report_saved_raw_data", {}).get("multiqc_fastqc", {})
    if not fastqc_data:
        sys.stderr.write("ERROR: No 'multiqc_fastqc' section found in MultiQC report data.\n")
        sys.exit(1)

    headers = [
        "Sample",
        "Total Sequences",
        "Sequence length",
        "%GC",
        "total_deduplicated_percentage",
        "per_base_sequence_quality",
        "adapter_content",
        "per_sequence_gc_content"
    ]

    rows = []
    for sample in sorted(fastqc_data.keys()):
        m = fastqc_data[sample]
        seq_len = str(m.get("Sequence length", ""))
        if seq_len.endswith(".0"):
            seq_len = seq_len[:-2]

        row = [
            sample,
            int(m.get("Total Sequences", 0)),
            seq_len,
            m.get("%GC", ""),
            round(m.get("total_deduplicated_percentage", 0.0), 2) if "total_deduplicated_percentage" in m else "",
            m.get("per_base_sequence_quality", ""),
            m.get("adapter_content", ""),
            m.get("per_sequence_gc_content", "")
        ]
        rows.append(row)

    with open(args.output, "w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerow(headers)
        writer.writerows(rows)

    print(f"Saved Supplementary Table S2: {args.output} ({len(rows)} samples)")

if __name__ == "__main__":
    main()
