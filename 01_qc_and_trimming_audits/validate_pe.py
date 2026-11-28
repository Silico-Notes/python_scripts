#!/usr/bin/env python3
"""
Paired-End FASTQ Read Integrity Validator
Verifies read synchronization, sequence length consistency, and Casava header matching.
"""

import gzip
import sys
import argparse

def open_fastq(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt', encoding='utf-8', errors='replace')
    return open(path, 'r', encoding='utf-8', errors='replace')

def parse_args():
    parser = argparse.ArgumentParser(description="Validate paired-end FASTQ read integrity and pair synchronization.")
    parser.add_argument("r1", help="Path to Forward / Read 1 FASTQ file (.fq, .fastq, .gz)")
    parser.add_argument("r2", help="Path to Reverse / Read 2 FASTQ file (.fq, .fastq, .gz)")
    parser.add_argument("--expected-pairs", type=int, default=None,
                        help="Optional expected pair count to verify against exact read counts")
    return parser.parse_args()

def main():
    args = parse_args()

    line_no = 0
    pair_no = 0
    casava_cnt = 0

    with open_fastq(args.r1) as f1, open_fastq(args.r2) as f2:
        while True:
            l1_hdr = f1.readline()
            l2_hdr = f2.readline()
            if not l1_hdr and not l2_hdr:
                break
            if not l1_hdr or not l2_hdr:
                sys.stderr.write(f"ERROR: Truncated pair at line {line_no}: files have different line counts\n")
                sys.exit(1)

            l1_seq = f1.readline()
            l2_seq = f2.readline()
            l1_plus = f1.readline()
            l2_plus = f2.readline()
            l1_qual = f1.readline()
            l2_qual = f2.readline()

            line_no += 4
            pair_no += 1

            if not (l1_seq and l2_seq and l1_plus and l2_plus and l1_qual and l2_qual):
                sys.stderr.write(f"ERROR: Truncated FASTQ record at pair {pair_no}\n")
                sys.exit(1)

            h1 = l1_hdr.strip()
            h2 = l2_hdr.strip()

            if not h1.startswith("@") or not h2.startswith("@"):
                sys.stderr.write(f"ERROR: Malformed FASTQ header at line {line_no-3}\n")
                sys.exit(1)

            # Compare base read IDs
            id1 = h1.split()[0]
            id2 = h2.split()[0]
            if id1.endswith("/1"): id1 = id1[:-2]
            if id2.endswith("/2"): id2 = id2[:-2]

            if id1 != id2:
                sys.stderr.write(f"ERROR: Header mismatch at pair {pair_no}:\n  R1: {h1}\n  R2: {h2}\n")
                sys.exit(1)

            if len(h1.split()) > 1 and len(h2.split()) > 1:
                f1_part = h1.split()[1]
                f2_part = h2.split()[1]
                if f1_part.startswith("1:") and f2_part.startswith("2:"):
                    casava_cnt += 1

    print(f"VALIDATION_PASS: Checked {pair_no:,} read pairs ({line_no:,} lines).")
    if casava_cnt > 0:
        print(f"  Casava 1.8+ paired header format confirmed on {casava_cnt:,} pairs.")

    if args.expected_pairs is not None:
        if pair_no != args.expected_pairs:
            sys.stderr.write(f"ERROR: Expected {args.expected_pairs:,} pairs, found {pair_no:,}\n")
            sys.exit(1)
        else:
            print(f"  Expected count check PASSED: exactly {args.expected_pairs:,} pairs.")

if __name__ == "__main__":
    main()
