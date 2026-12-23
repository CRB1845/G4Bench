#!/usr/bin/env python3

import pandas as pd
import argparse
import os

def load_chrom_sizes(chrom_size_file):
    '\n    Map chromosome names to lengths from a chrom.sizes file.\n    '
    chrom_sizes = {}
    with open(chrom_size_file, 'r') as f:
        for line in f:
            parts = line.strip().split('\t')
            chrom = parts[0]
            size = int(parts[1])
            chrom_sizes[chrom] = size
    return chrom_sizes

def extend_bed_to_215bp(input_bed, output_bed, chrom_sizes):
    # Read the BED file
    df = pd.read_csv(input_bed, sep='\t', header=None, 
                    names=['chrom', 'start', 'end', 'label'])
    
    # Calculate the resized coordinates
    extended_regions = []
    skipped_count = 0
    discarded_count = 0  # Count discarded sequences
    
    for idx, row in df.iterrows():
        chrom = row['chrom']
        start = row['start']
        end = row['end']
        score = row['label']
        
        # Calculate the original length and midpoint
        original_length = end - start
        center = start + original_length // 2
        
        # Calculate the new interval boundaries
        new_start = center - 107  # Round 215 / 2 down to 107
        new_end = center + 108    # Keep the total length at 215 bp
        
        # Check for a nonnegative start
        if new_start < 0:
            skipped_count += 1
            continue
        
        # Verify that the window spans 215 bp
        if new_end - new_start != 215:
            discarded_count += 1
            continue
        
        # Check whether the window crosses a chromosome boundary
        if chrom not in chrom_sizes:
            print(f"Warning: {chrom} not found in chrom sizes.")
            discarded_count += 1
            continue
        
        chrom_size = chrom_sizes[chrom]
        if new_start >= chrom_size or new_end > chrom_size:
            discarded_count += 1
            continue
        
        extended_regions.append([chrom, new_start, new_end, score])
    
    # Create a DataFrame
    extended_df = pd.DataFrame(extended_regions, 
                              columns=['chrom', 'start', 'end', 'label'])
    
    # Write the file
    extended_df.to_csv(output_bed, sep='\t', header=False, index=False)
    
    print(f"Output file: {output_bed}")
    print(f"Skipped {skipped_count} sequences with negative start coordinates")
    print(f"Discarded {discarded_count} intervals outside chromosome bounds or with lengths other than 215 bp")

def main():
    parser = argparse.ArgumentParser(description='Resize BED intervals to 215 bp')
    parser.add_argument('-i', '--input', required=True, help='Input BED path')
    parser.add_argument('-o', '--output', required=True, help='Output BED path')
    parser.add_argument('-c', '--chrom_sizes', required=True, help='Path to the chromosome sizes file')
    
    args = parser.parse_args()
    
    # Create the output directory if needed
    output_dir = os.path.dirname(args.output)
    if output_dir:
        os.makedirs(output_dir, exist_ok=True)

    # Load chromosome sizes
    chrom_sizes = load_chrom_sizes(args.chrom_sizes)
    
    # Process the BED file
    extend_bed_to_215bp(args.input, args.output, chrom_sizes)

if __name__ == "__main__":
    main()




# #!/usr/bin/env python3

# import pandas as pd
# import argparse
# import os

# def extend_bed_to_215bp(input_bed, output_bed):
    
    
#     # Read the BED file
#     df = pd.read_csv(input_bed, sep='\t', header=None, 
#                     names=['chrom', 'start', 'end', 'score'])
    
#     # print(f"Input file: {input_bed}")
#     # print(f"Original sequence count: {len(df)}")
    
#     # Calculate the resized coordinates
#     extended_regions = []
#     skipped_count = 0
    
#     for idx, row in df.iterrows():
#         chrom = row['chrom']
#         start = row['start']
#         end = row['end']
#         score = row['score']
        
#         # Calculate the original length and midpoint
#         original_length = end - start
#         center = start + original_length // 2
        
#         # Calculate the new interval boundaries
#         new_start = center - 107  # Round 215 / 2 down to 107
#         new_end = center + 108    # Keep the total length at 215 bp
        
#         # Check for a nonnegative start
#         if new_start < 0:
#             skipped_count += 1
#             continue
            
#         extended_regions.append([chrom, new_start, new_end, score])
    
#     # Create a DataFrame
#     extended_df = pd.DataFrame(extended_regions, 
#                               columns=['chrom', 'start', 'end', 'score'])
    
#     # Write the file
#     extended_df.to_csv(output_bed, sep='\t', header=False, index=False)
    
#     print(f"Output file: {output_bed}")
#     # print(f"Resized sequences: {len(extended_df)}")
#     print(f"Skipped sequences with negative starts: {skipped_count}")
#     # print(f"Window length: 215bp")
    
#     # # Show examples
#     # if len(extended_df) > 0:
#     #     print("\nExamples of resized sequences:")
#     #     for i in range(min(3, len(extended_df))):
#     #         row = extended_df.iloc[i]
#     #         length = row['end'] - row['start']
#     #         print(f"  {row['chrom']}:{row['start']}-{row['end']} (length: {length}bp)")

# def main():
#     parser = argparse.ArgumentParser(description='Resize BED intervals to 215 bp')
#     parser.add_argument('-i', '--input', required=True, help='Input BED path')
#     parser.add_argument('-o', '--output', required=True, help='Output BED path')
    
#     args = parser.parse_args()
    
#     # Create the output directory if needed
#     output_dir = os.path.dirname(args.output)
#     if output_dir:
#         os.makedirs(output_dir, exist_ok=True)
    
#     extend_bed_to_215bp(args.input, args.output)

# if __name__ == "__main__":
#     main()
