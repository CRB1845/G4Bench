#!/usr/bin/env python3
import re
import os
import argparse

def read_fasta_ranges(fasta_file):
    ranges = []
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                match = re.match(r">(\d+)-(\d+)", line.strip())
                if match:
                    start = int(match.group(1))
                    end = int(match.group(2))
                    ranges.append((start, end))
    return ranges

def is_within_original(start, end, fasta_ranges):
    for orig_start, orig_end in fasta_ranges:
        if start >= orig_start and end <= orig_end:
            return True
    return False

def filter_quadron_results(quadron_file, fasta_file, output_file, removed_file):
    fasta_ranges = read_fasta_ranges(fasta_file)

    kept_count = 0
    removed_count = 0

    with open(quadron_file) as infile, \
         open(output_file, 'w') as out_f, \
         open(removed_file, 'w') as out_removed:

        for line in infile:
            if line.startswith("DATA:"):
                parts = line.strip().split()
                start = int(parts[1])
                length = int(parts[3])
                end = start + length - 1

                if is_within_original(start, end, fasta_ranges):
                    out_f.write(line)
                    kept_count += 1
                else:
                    out_removed.write(line)
                    removed_count += 1
            else:
                continue

    print(f"Kept {kept_count} records and removed {removed_count}")

def main():
    parser = argparse.ArgumentParser(description='Remove Quadron predictions that cross the original sequence boundaries')
    
    # Use positional arguments
    parser.add_argument('pos_quadron', help='Quadron results for positive samples')
    parser.add_argument('pos_fasta', help='Indexed FASTA for positive samples')
    parser.add_argument('pos_output', help='Filtered output for positive samples')
    parser.add_argument('pos_removed', help='Discarded positive records')
    parser.add_argument('neg_quadron', help='Quadron results for negative samples')
    parser.add_argument('neg_fasta', help='Indexed FASTA for negative samples')
    parser.add_argument('neg_output', help='Filtered output for negative samples')
    parser.add_argument('neg_removed', help='Discarded negative records')
    
    args = parser.parse_args()
    
    # Process positive samples
    print("Processing positive samples...")
    filter_quadron_results(
        args.pos_quadron, args.pos_fasta, args.pos_output, args.pos_removed
    )
    
    # Process negative samples
    print("Processing negative samples...")
    filter_quadron_results(
        args.neg_quadron, args.neg_fasta, args.neg_output, args.neg_removed
    )
    
    print("Processing complete.")

if __name__ == "__main__":
    main()
