#!/usr/bin/env python3
"""
GENCODE Biotype Stratification & Count Matrix Auditor
Maps gene IDs to reference biotypes, simplifies biotype categories,
and computes library composition metrics across RNA-seq samples.
"""

import csv
import re
import os
import sys
import argparse
from collections import defaultdict

def simplify_biotype(bt):
    if bt == "protein_coding":
        return "protein_coding"
    if bt == "lncRNA":
        return "lncRNA"
    if "pseudogene" in bt:
        return "pseudogene"
    if bt in {"miRNA","snRNA","snoRNA","misc_RNA","rRNA","Mt_rRNA","Mt_tRNA","scaRNA","sRNA","vault_RNA","scRNA"}:
        return "small_ncRNA"
    if bt.startswith("IG_") or bt.startswith("TR_"):
        return "IG_TR_gene"
    return "other"

def parse_args():
    parser = argparse.ArgumentParser(description="Audit and stratify count/TPM matrices by reference biotype categories.")
    parser.add_argument("--gtf", default="./reference/annotation.gtf",
                        help="Path to GENCODE or Ensembl GTF annotation file (default: ./reference/annotation.gtf)")
    parser.add_argument("--counts", default="./results/stringtie_quant/matrices/gene_count_matrix.csv",
                        help="Path to gene count matrix CSV (default: ./results/stringtie_quant/matrices/gene_count_matrix.csv)")
    parser.add_argument("--tpm", default="./results/stringtie_quant/matrices/gene_tpm_matrix.tsv",
                        help="Path to gene TPM matrix TSV (default: ./results/stringtie_quant/matrices/gene_tpm_matrix.tsv)")
    parser.add_argument("--metadata", default="./data/samplesheet.csv",
                        help="Path to sample metadata manifest CSV/TSV (default: ./data/samplesheet.csv)")
    parser.add_argument("--outdir", default="./results/pre_de_audit/tables",
                        help="Output directory to write biotype audit tables (default: ./results/pre_de_audit/tables)")
    return parser.parse_args()

def main():
    args = parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    if not os.path.exists(args.gtf):
        sys.stderr.write(f"ERROR: GTF file not found: {args.gtf}\n")
        sys.exit(1)

    print(f"Parsing gene annotations from {args.gtf}...")
    gene_map = {}
    re_gid   = re.compile(r'gene_id "([^"]+)"')
    re_gname = re.compile(r'gene_name "([^"]+)"')
    re_gtype = re.compile(r'(?:gene_type|gene_biotype) "([^"]+)"')

    with open(args.gtf, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split("\t", 9)
            if len(parts) < 9 or parts[2] != "gene":
                continue
            attrs = parts[8]
            m_id = re_gid.search(attrs)
            if not m_id:
                continue
            gid = m_id.group(1).split(".")[0]
            m_name = re_gname.search(attrs)
            gname  = m_name.group(1) if m_name else gid
            m_type = re_gtype.search(attrs)
            gtype  = m_type.group(1) if m_type else "unknown"

            if gid not in gene_map:
                gene_map[gid] = (gname, gtype, simplify_biotype(gtype))

    print(f"Loaded {len(gene_map):,} unique genes from annotation.")

    # Export biotype dictionary
    bio_out = os.path.join(args.outdir, "gene_biotypes.tsv")
    with open(bio_out, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene_id", "gene_name", "raw_biotype", "biotype_group"])
        for gid, (gname, raw_bt, simple_bt) in sorted(gene_map.items()):
            w.writerow([gid, gname, raw_bt, simple_bt])
    print(f"Saved: {bio_out}")

    # Load metadata if present
    samples = []
    if os.path.exists(args.metadata):
        delim = "\t" if args.metadata.endswith(".tsv") else ","
        with open(args.metadata, "r", encoding="utf-8") as fh:
            reader = csv.DictReader(fh, delimiter=delim)
            for row in reader:
                sid = row.get("sample_id") or row.get("Sample")
                if sid:
                    samples.append(sid.strip())

    # Audit count matrix
    if os.path.exists(args.counts):
        print(f"Auditing count matrix: {args.counts}...")
        delim = "\t" if args.counts.endswith(".tsv") else ","
        with open(args.counts, "r", encoding="utf-8") as fh:
            reader = csv.reader(fh, delimiter=delim)
            header = next(reader)
            mat_samples = [s.strip() for s in header[1:]]
            if not samples:
                samples = mat_samples

            sample_totals = defaultdict(float)
            sample_biotype_counts = defaultdict(lambda: defaultdict(float))

            for row in reader:
                if not row: continue
                gid = row[0].split("|")[0].split(".")[0].strip()
                bt = gene_map[gid][2] if gid in gene_map else "other"
                for s, val in zip(mat_samples, row[1:]):
                    try:
                        v = float(val)
                    except ValueError:
                        v = 0.0
                    sample_totals[s] += v
                    sample_biotype_counts[s][bt] += v

        out_counts_f = os.path.join(args.outdir, "biotype_raw_counts_summary.tsv")
        biotypes_list = ["protein_coding", "lncRNA", "pseudogene", "small_ncRNA", "IG_TR_gene", "other"]
        with open(out_counts_f, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sample_id"] + [f"{b}_counts" for b in biotypes_list] + [f"{b}_pct" for b in biotypes_list] + ["total_counts"])
            for s in samples:
                tot = sample_totals[s]
                cnts = [sample_biotype_counts[s][b] for b in biotypes_list]
                pcts = [round(100.0 * c / tot, 2) if tot > 0 else 0.0 for c in cnts]
                w.writerow([s] + cnts + pcts + [tot])
        print(f"Saved: {out_counts_f}")

    print("Biotype audit completed successfully.")

if __name__ == "__main__":
    main()
