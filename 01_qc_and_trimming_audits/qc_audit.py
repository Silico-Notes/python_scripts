#!/usr/bin/env python3
"""
Pre-Trimming Raw Sequence QC Auditor
Parses MultiQC JSON report data to extract per-sample FastQC metrics,
detect quality/adapter warnings, and export publication-ready tables.
"""

import json
import csv
import os
import argparse
import sys

def parse_args():
    parser = argparse.ArgumentParser(description="Audit pre-trimming FastQC metrics from MultiQC JSON output.")
    parser.add_argument("--input", default="./results/01_multiqc_raw/multiqc_raw_report_data/multiqc_data.json",
                        help="Path to MultiQC data.json file (default: ./results/01_multiqc_raw/multiqc_raw_report_data/multiqc_data.json)")
    parser.add_argument("--out-txt", default=None,
                        help="Optional output TSV file path for extracted metrics table")
    parser.add_argument("--table-format", choices=["markdown", "tsv", "csv"], default="markdown",
                        help="Output format to print to stdout (default: markdown)")
    return parser.parse_args()

def main():
    args = parse_args()

    if not os.path.exists(args.input):
        sys.stderr.write(f"ERROR: Input MultiQC data file not found: {args.input}\n")
        sys.exit(1)

    with open(args.input, "r", encoding="utf-8") as f:
        data = json.load(f)

    fastqc_data = data.get("report_saved_raw_data", {}).get("multiqc_fastqc", {})
    if not fastqc_data:
        sys.stderr.write("ERROR: No 'multiqc_fastqc' section found in MultiQC report data.\n")
        sys.exit(1)

    # Optional export to TSV
    if args.out_txt:
        os.makedirs(os.path.dirname(os.path.abspath(args.out_txt)), exist_ok=True)
        sample_names = sorted(fastqc_data.keys())
        first_sample = sample_names[0]
        headers = ["Sample"] + list(fastqc_data[first_sample].keys())
        with open(args.out_txt, "w", newline="", encoding="utf-8") as out_f:
            writer = csv.writer(out_f, delimiter="\t")
            writer.writerow(headers)
            for s in sample_names:
                row = [s] + [fastqc_data[s].get(h, "") for h in headers[1:]]
                writer.writerow(row)
        print(f"Exported metrics to {args.out_txt}")

    rows = []
    warn_fail_quality = []
    warn_fail_adapter = []

    for sample_name in sorted(fastqc_data.keys()):
        metrics = fastqc_data[sample_name]

        total_seq = metrics.get("Total Sequences", 0)
        total_seq_m = f"{total_seq / 1e6:.2f}M" if total_seq else "N/A"

        seq_len = str(metrics.get("Sequence length", "N/A"))
        if seq_len.endswith(".0"):
            seq_len = seq_len[:-2]

        gc_pct = f"{metrics.get('%GC', 0):.1f}%" if "%GC" in metrics else "N/A"

        dedup = metrics.get("total_deduplicated_percentage", None)
        dedup_str = f"{dedup:.1f}%" if dedup is not None else "N/A"

        pb_qual = metrics.get("per_base_sequence_quality", "unknown")
        adapter = metrics.get("adapter_content", "unknown")
        gc_status = metrics.get("per_sequence_gc_content", "unknown")

        if pb_qual in ["warn", "fail"]:
            warn_fail_quality.append((sample_name, pb_qual))
        if adapter in ["warn", "fail"]:
            warn_fail_adapter.append((sample_name, adapter))

        rows.append({
            "Sample": sample_name,
            "Total Sequences": total_seq_m,
            "Sequence length": f"{seq_len} bp",
            "%GC": gc_pct,
            "Deduplicated %": dedup_str,
            "per_base_sequence_quality": pb_qual,
            "adapter_content": adapter,
            "per_sequence_gc_content": gc_status
        })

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

    if args.table_format == "markdown":
        print("| " + " | ".join(headers) + " |")
        print("| " + " | ".join(["---"] * len(headers)) + " |")
        for r in rows:
            line = [
                f"`{r['Sample']}`",
                r["Total Sequences"],
                r["Sequence length"],
                r["%GC"],
                r["Deduplicated %"],
                f"`{r['per_base_sequence_quality']}`",
                f"`{r['adapter_content']}`",
                f"`{r['per_sequence_gc_content']}`"
            ]
            print("| " + " | ".join(line) + " |")
    elif args.table_format == "tsv":
        writer = csv.writer(sys.stdout, delimiter="\t")
        writer.writerow(headers)
        for r in rows:
            writer.writerow([r["Sample"], r["Total Sequences"], r["Sequence length"], r["%GC"], r["Deduplicated %"], r["per_base_sequence_quality"], r["adapter_content"], r["per_sequence_gc_content"]])
    elif args.table_format == "csv":
        writer = csv.writer(sys.stdout)
        writer.writerow(headers)
        for r in rows:
            writer.writerow([r["Sample"], r["Total Sequences"], r["Sequence length"], r["%GC"], r["Deduplicated %"], r["per_base_sequence_quality"], r["adapter_content"], r["per_sequence_gc_content"]])

    print("\n---")
    print(f"**Total FASTQ Files Inspected:** {len(rows)}")
    print(f"**Quality Warnings/Failures:** {len(warn_fail_quality)}")
    for s, st in warn_fail_quality:
        print(f"  - `{s}`: {st.upper()}")
    print(f"**Adapter Warnings/Failures:** {len(warn_fail_adapter)}")
    for s, st in warn_fail_adapter:
        print(f"  - `{s}`: {st.upper()}")

if __name__ == "__main__":
    main()
