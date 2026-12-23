#!/usr/bin/env python3
import pandas as pd
from pybedtools import BedTool
import argparse

# Define command-line arguments
parser = argparse.ArgumentParser(description='Resize BED intervals to 1,000 bp')
parser.add_argument('--input', '-i', required=True, help='Input BED path')
parser.add_argument('--output', '-o', required=True, help='Output BED path')
args = parser.parse_args()

bed_file_path = args.input
output_bed_file_path = args.output

# Read the BED file
bed = BedTool(bed_file_path)
bed_df = bed.to_dataframe()

# Calculate the new interval boundaries
extended_intervals = []
for _, row in bed_df.iterrows():
    chrom = row['chrom']
    start = int(row['start'])
    end = int(row['end'])
    label = row.iloc[3] if len(row) >= 4 else '.'  # Use iloc for positional indexing

    # Center a 1,000 bp window on the interval midpoint
    region_center = (start + end) // 2
    extended_start = max(0, region_center - 500)
    extended_end = region_center + 500

    extended_intervals.append([chrom, extended_start, extended_end, label])

# Create and save the output DataFrame
extended_bed_df = pd.DataFrame(extended_intervals, columns=['chrom', 'start', 'end', 'label'])
extended_bed_df.to_csv(output_bed_file_path, sep='\t', index=False, header=False)

print("Resized intervals saved to:", output_bed_file_path)
