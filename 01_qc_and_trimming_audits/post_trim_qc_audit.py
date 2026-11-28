#!/usr/bin/env python3
"""
Post-Trimming QC & Read Retention Auditor
Parses post-trimming MultiQC JSON data, evaluates adapter removal efficiency,
and computes read retention relative to raw inputs.
"""

import json
import csv
import os
import argparse
import sys

def parse_args():
    parser = argparse.ArgumentParser(description="Audit post-trimming FastQC metrics and read retention.")
    parser.add_argument("--input", default="./results/02_multiqc_trimmed/multiqc_trimmed_report_data/multiqc_data.json",
                        help="Path to trimmed MultiQC data.json file (default: ./results/02_multiqc_trimmed/multiqc_trimmed_report_data/multiqc_data.json)")
    parser.add_argument("--raw-json", default=None,
                        help="Optional path to raw MultiQC data.json for explicit retention computation")
    parser.add_argument("--out-txt", default=None,
                        help="Optional output TSV file path for extracted post-trim metrics")
    return parser.parse_args()

def main():
    args = parse_args()

    if not os.path.exists(args.input):
        sys.stderr.write(f"ERROR: Input trimmed MultiQC data file not found: {args.input}\n")
        sys.exit(1)

    with open(args.input, "r", encoding="utf-8") as f:
        data = json.load(f)

    fastqc_data = data.get("report_saved_raw_data", {}).get("multiqc_fastqc", {})
    if not fastqc_data:
        sys.stderr.write("ERROR: No 'multiqc_fastqc' section found in MultiQC report data.\n")
        sys.exit(1)

    raw_fastqc = {}
    if args.raw_json and os.path.exists(args.raw_json):
        with open(args.raw_json, "r", encoding="utf-8") as rf:
            raw_data = json.load(rf)
            raw_fastqc = raw_data.get("report_saved_raw_data", {}).get("multiqc_fastqc", {})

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

        retention_str = "N/A"
        if raw_fastqc and sample_name in raw_fastqc:
            raw_count = raw_fastqc[sample_name].get("Total Sequences", 0)
            if raw_count > 0:
                retention_pct = (total_seq / raw_count) * 100.0
                retention_str = f"{retention_pct:.1f}%"

        rows.append({
            "Sample": sample_name,
            "Total Sequences": total_seq_m,
            "Sequence length": f"{seq_len} bp",
            "%GC": gc_pct,
            "Deduplicated %": dedup_str,
            "per_base_sequence_quality": pb_qual,
            "adapter_content": adapter,
            "per_sequence_gc_content": gc_status,
            "Retention %": retention_str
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
    if raw_fastqc:
        headers.append("Retention %")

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
        if raw_fastqc:
            line.append(r["Retention %"])
        print("| " + " | ".join(line) + " |")

    print("\n---")
    print(f"**Total Trimmed FASTQ Files Inspected:** {len(rows)}")
    print(f"**Quality Flags (Warn/Fail):** {len(warn_fail_quality)}")
    print(f"**Adapter Flags (Warn/Fail):** {len(warn_fail_adapter)}")

if __name__ == "__main__":
    main()
