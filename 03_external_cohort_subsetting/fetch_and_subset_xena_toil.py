#!/usr/bin/env python3
"""
UCSC Xena Toil Multi-Cohort Download & Tissue Subsetting CLI Utility
Downloads, verifies, and subsets uniform TCGA + GTEx re-computations for any specified tissue/tumor pair.
"""

import os
import sys
import hashlib
import gzip
import argparse
import pandas as pd

EXPECTED_MD5 = {
    "TcgaTargetGTEX_phenotype.txt.gz": "25cc6f2bdbc56da2989df79a2ad86308",
    "TcgaTargetGtex_gene_expected_count.gz": "87b9b2c409846b412396836faedf4814"
}

def parse_args():
    parser = argparse.ArgumentParser(description="Download and subset UCSC Xena Toil re-analyzed RNA-seq data for any tissue.")
    parser.add_argument("--cache-dir", default="./external_validation/tcga_gtex_toil",
                        help="Cache directory for raw and subsetted matrices (default: ./external_validation/tcga_gtex_toil)")
    parser.add_argument("--primary-site", default="Breast",
                        help="Primary anatomical site to filter from Toil phenotype (default: Breast)")
    parser.add_argument("--cancer-code", default="BRCA",
                        help="TCGA study abbreviation (e.g. BRCA, LUAD, COAD, PRAD) (default: BRCA)")
    parser.add_argument("--phenotype-file", default=None,
                        help="Override path to TcgaTargetGTEX_phenotype.txt.gz")
    parser.add_argument("--expr-file", default=None,
                        help="Override path to TcgaTargetGtex_gene_expected_count.gz")
    parser.add_argument("--survival-file", default=None,
                        help="Override path to TCGA_survival_data file")
    parser.add_argument("--skip-md5", action="store_true",
                        help="Skip MD5 verification of downloaded archives")
    return parser.parse_args()

def compute_md5(filepath, chunk_size=1024*1024*8):
    md5 = hashlib.md5()
    file_size = os.path.getsize(filepath)
    processed = 0
    with open(filepath, "rb") as f:
        while chunk := f.read(chunk_size):
            md5.update(chunk)
            processed += len(chunk)
            if file_size > 50 * 1024 * 1024:
                pct = processed / file_size * 100
                print(f"  MD5 computing: {pct:.1f}% ({processed // (1024*1024):,} / {file_size // (1024*1024):,} MB)", end="\r")
    if file_size > 50 * 1024 * 1024:
        print()
    return md5.hexdigest()

def main():
    args = parse_args()
    os.makedirs(args.cache_dir, exist_ok=True)

    pheno_path = args.phenotype_file or os.path.join(args.cache_dir, "TcgaTargetGTEX_phenotype.txt.gz")
    expr_path  = args.expr_file or os.path.join(args.cache_dir, "TcgaTargetGtex_gene_expected_count.gz")
    surv_path  = args.survival_file or os.path.join(args.cache_dir, "TCGA_survival_data")

    print("==============================================================================")
    print("UCSC XENA TOIL MULTI-COHORT SUBSETTER")
    print(f"Target Primary Site: {args.primary_site} | Target Cancer Code: {args.cancer_code}")
    print("==============================================================================")

    if not os.path.exists(pheno_path) or not os.path.exists(expr_path):
        print("Required Toil input archives not found.")
        print("To download the required matrices from UCSC Xena Toil hub:")
        print(f"  curl -L -o {pheno_path} https://toil-xena-hub.s3.us-east-1.amazonaws.com/download/TcgaTargetGTEX_phenotype.txt.gz")
        print(f"  curl -L -o {expr_path} https://toil-xena-hub.s3.us-east-1.amazonaws.com/download/TcgaTargetGtex_gene_expected_count.gz")
        if not os.path.exists(pheno_path) or not os.path.exists(expr_path):
            sys.stderr.write("ERROR: Missing Toil inputs. Download the files above to continue.\n")
            sys.exit(1)

    if not args.skip_md5:
        for fname, path in [("TcgaTargetGTEX_phenotype.txt.gz", pheno_path),
                            ("TcgaTargetGtex_gene_expected_count.gz", expr_path)]:
            if fname in EXPECTED_MD5 and os.path.exists(path):
                print(f"Verifying MD5 checksum for {fname}...")
                actual = compute_md5(path)
                expected = EXPECTED_MD5[fname]
                if actual != expected:
                    sys.stderr.write(f"ERROR: MD5 mismatch for {fname}: got {actual}, expected {expected}\n")
                    sys.exit(1)
                print(f"  MD5 OK: {actual}")

    print("\nParsing phenotype annotations...")
    df_pheno = pd.read_csv(pheno_path, sep="\t", compression="gzip", encoding="latin1")
    print(f"Total phenotype records: {len(df_pheno):,}")

    sample_col = "sample" if "sample" in df_pheno.columns else df_pheno.columns[0]
    site_col = "_primary_site" if "_primary_site" in df_pheno.columns else "primary site"
    study_col = "_study" if "_study" in df_pheno.columns else "study"
    type_col = "_sample_type" if "_sample_type" in df_pheno.columns else "sample_type"

    is_site = df_pheno[site_col].astype(str).str.contains(args.primary_site, case=False, na=False)
    df_subset_pheno = df_pheno[is_site].copy()
    print(f"Found {len(df_subset_pheno):,} samples matching primary site '{args.primary_site}'.")

    target_samples = set(df_subset_pheno[sample_col])

    print("\nScanning expression matrix header...")
    with gzip.open(expr_path, "rt", encoding="utf-8") as f:
        header_line = f.readline().rstrip("\r\n").split("\t")

    gene_col_name = header_line[0]
    matrix_samples = header_line[1:]
    matched_ids = [s for s in matrix_samples if s in target_samples]
    print(f"Matched {len(matched_ids)} samples present in expression matrix.")

    if not matched_ids:
        sys.stderr.write("ERROR: No matched samples found between phenotype and expression matrix.\n")
        sys.exit(1)

    use_cols = [gene_col_name] + matched_ids
    print(f"Loading {len(matched_ids)} sample columns from expression matrix...")
    expr_df = pd.read_csv(expr_path, sep="\t", usecols=use_cols)
    print(f"Loaded matrix shape: {expr_df.shape[0]:,} genes x {expr_df.shape[1]:,} columns")

    tag = f"{args.primary_site.lower()}_{args.cancer_code.lower()}"
    out_pheno_file = os.path.join(args.cache_dir, f"xena_toil_{tag}_phenotype.tsv")
    out_expr_file  = os.path.join(args.cache_dir, f"xena_toil_{tag}_log2_expected_counts.tsv.gz")

    df_matched_pheno = df_subset_pheno[df_subset_pheno[sample_col].isin(matched_ids)].copy()
    df_matched_pheno.to_csv(out_pheno_file, sep="\t", index=False)
    print(f"Saved subsetted phenotype: {out_pheno_file}")

    print(f"Writing compressed matrix to {out_expr_file}...")
    expr_df.to_csv(out_expr_file, sep="\t", index=False, compression="gzip")
    print(f"Saved subsetted expression: {out_expr_file}")

    print("\nSubsetting completed successfully.")

if __name__ == "__main__":
    main()
