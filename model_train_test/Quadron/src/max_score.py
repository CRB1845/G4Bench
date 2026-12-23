#!/usr/bin/env python3
import pandas as pd
import re
import argparse

def parse_fasta_regions(fasta_file):
    'Parse >start-end FASTA headers into (start, end) pairs.'
    regions = []
    with open(fasta_file) as f:
        for line in f:
            if line.startswith(">"):
                match = re.match(r">(\d+)-(\d+)", line.strip())
                if match:
                    start, end = int(match.group(1)), int(match.group(2))
                    regions.append((start, end))
    return regions

def assign_region(row, regions):
    'Match the row coordinates to a FASTA interval.'
    for i, (f_start, f_end) in enumerate(regions):
        if row["Start"] >= f_start and row["End"] <= f_end:
            return i
    return None

def process_quadron_file(quadron_file, fasta_file, output_file):
    'Keep the highest-scoring Quadron record for each region.'
    # Read intervals from FASTA headers
    regions = parse_fasta_regions(fasta_file)
    print(f"Read {len(regions)} FASTA regions")

    # Read Quadron output
    df = pd.read_csv(quadron_file, sep="\t")
    df["Score"] = pd.to_numeric(df["Score"], errors="coerce")
    print(f"Read {len(df)} Quadron records")

    # Assign each row to a region ID
    df["RegionID"] = df.apply(assign_region, axis=1, args=(regions,))

    # Keep the highest-scoring record per region
    filtered_df = (
        df.dropna(subset=["RegionID", "Score"])
        .sort_values(by="Score", ascending=False)
        .groupby("RegionID", as_index=False)
        .first()
    )

    # Write results
    filtered_df.drop(columns=["RegionID"]).to_csv(output_file, sep="\t", index=False)
    print(f"Wrote {len(filtered_df)} top-scoring records")

def main():
    parser = argparse.ArgumentParser(description='Keep the highest-scoring Quadron record per region')
    
    # Use positional arguments
    parser.add_argument('pos_quadron', help='Cleaned Quadron results for positive samples')
    parser.add_argument('pos_fasta', help='Indexed FASTA for positive samples')
    parser.add_argument('pos_output', help='Output for positive samples')
    parser.add_argument('neg_quadron', help='Cleaned Quadron results for negative samples')
    parser.add_argument('neg_fasta', help='Indexed FASTA for negative samples')
    parser.add_argument('neg_output', help='Output for negative samples')
    
    args = parser.parse_args()
    
    # Process positive samples
    print("Processing positive samples...")
    process_quadron_file(args.pos_quadron, args.pos_fasta, args.pos_output)
    print(f"Positive results saved to {args.pos_output}")
    
    # Process negative samples
    print("Processing negative samples...")
    process_quadron_file(args.neg_quadron, args.neg_fasta, args.neg_output)
    print(f"Negative results saved to {args.neg_output}")
    
    print("Processing complete.")

if __name__ == "__main__":
    main()
