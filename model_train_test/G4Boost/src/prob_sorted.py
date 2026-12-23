import pandas as pd
import re

def process_g4boost_scores(input_file, output_file=None):
    '\n    Keep the maximum G4Boost score per sequence and sort by genomic position.\n    '
    # Derive a default output filename if needed
    if output_file is None:
        output_file = input_file.replace('.csv', '.prob.sorted.csv')
    
    # Read the data
    df = pd.read_csv(input_file, sep='\t')
    print(f"Read {len(df)} rows")
    
    # Keep the maximum value per group
    summary = df.groupby('seq').agg(
        g4_prob_max=('g4_prob', 'max')
    ).reset_index()
    
    print(f"Sequences after aggregation: {len(summary)}")
    
    # Define chromosome sort order
    chrom_order = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY", "chrM"]
    chrom_index = {chrom: i for i, chrom in enumerate(chrom_order)}
    
    # Parse the chromosome and start coordinate
    def parse_seq_id(seq):
        match = re.match(r"(chr[\dXYM]+)_(\d+)-(\d+)", seq)
        if match:
            chrom, start, end = match.groups()
            return chrom, int(start)
        return "chrZ", 0  # fallback
    
    # Parse sequence IDs
    summary[['chrom', 'start']] = summary['seq'].apply(lambda x: pd.Series(parse_seq_id(x)))
    
    # Sort records
    summary['chrom_rank'] = summary['chrom'].map(chrom_index).fillna(len(chrom_order))
    df_sorted = summary.sort_values(by=['chrom_rank', 'start'])
    
    # Remove temporary columns and save
    result = df_sorted[['seq', 'g4_prob_max']]
    result.to_csv(output_file, sep="\t", index=False)
    
    print(f"Results saved to {output_file}")
    print(f"Sorted sequences: {len(result)}")
    
    return result

# Example usage
if __name__ == "__main__":
    import argparse
    
    parser = argparse.ArgumentParser(description='Sort G4Boost results by genomic position after selecting the maximum probability per sequence')
    parser.add_argument('input_file', help='Input file path')
    parser.add_argument('--output_file', help='Optional output file path')
    
    args = parser.parse_args()
    
    process_g4boost_scores(args.input_file, args.output_file)
