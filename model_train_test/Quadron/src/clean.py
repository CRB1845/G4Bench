#!/usr/bin/env python3
import re
import argparse

def clean_quadron_output(input_file, output_file):
    'Extract the relevant fields from Quadron output.'
    with open(input_file) as infile, open(output_file, 'w') as outfile:
        # Write the header
        outfile.write("Start\tEnd\tSequence\tScore\n")

        count = 0
        for line in infile:
            if line.startswith("DATA:"):
                parts = line.strip().split()
                start = int(parts[1])
                length = int(parts[3])
                score = parts[4]
                seq = parts[5]
                end = start + length - 1
                outfile.write(f"{start}\t{end}\t{seq}\t{score}\n")
                count += 1
        
        return count

def main():
    parser = argparse.ArgumentParser(description='Extract key fields from Quadron results')
    
    # Use positional arguments
    parser.add_argument('pos_input', help='Quadron input for positive samples')
    parser.add_argument('pos_output', help='Cleaned output for positive samples')
    parser.add_argument('neg_input', help='Quadron input for negative samples')
    parser.add_argument('neg_output', help='Cleaned output for negative samples')
    
    args = parser.parse_args()
    
    # Process negative samples
    print("Cleaning Quadron results for negative samples...")
    neg_count = clean_quadron_output(args.neg_input, args.neg_output)
    print(f"Negative output: {args.neg_output} ({neg_count} records)")
    
    # Process positive samples
    print("Cleaning Quadron results for positive samples...")
    pos_count = clean_quadron_output(args.pos_input, args.pos_output)
    print(f"Positive output: {args.pos_output} ({pos_count} records)")
    
    print(f"Cleaned {pos_count} positive and {neg_count} negative records")

if __name__ == "__main__":
    main()
