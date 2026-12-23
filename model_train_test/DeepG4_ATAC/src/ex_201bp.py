#!/usr/bin/env python3
import pandas as pd
import argparse

# Define command-line arguments
parser = argparse.ArgumentParser(description='Resize each BED interval around its midpoint')
parser.add_argument('--input', '-i', required=True, help='Input BED path')
parser.add_argument('--output', '-o', required=True, help='Output BED path')
parser.add_argument('--length', '-l', type=int, default=201, help='Target length in bp (default 201)')
args = parser.parse_args()

input_file = args.input
output_file = args.output
desired_length = args.length

# Read the input file
df = pd.read_csv(input_file, sep='\t', header=None)

# Resize each interval around its midpoint
def center_and_resize(row):
    chrom = row[0]
    start = int(row[1])
    end = int(row[2])
    label = row[3]

    center = (start + end) // 2
    new_start = center - desired_length // 2
    new_end = new_start + desired_length

    return [chrom, new_start, new_end, label]

# Process all rows
new_rows = df.apply(center_and_resize, axis=1, result_type='expand')

# Write the output without a header
new_rows.to_csv(output_file, sep='\t', header=False, index=False)

print(f"Converted {input_file} to {desired_length} bp intervals in {output_file}")
