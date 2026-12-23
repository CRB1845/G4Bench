#!/usr/bin/env python3
import pandas as pd
import argparse
import os
import sys
import pyBigWig

def main():
    parser = argparse.ArgumentParser(description='Assign the maximum overlapping bigWig signal to each PQS peak')
    parser.add_argument('-t', '--pqs', required=True, help='Path to the PQS peak file')
    parser.add_argument('-i', '--input', required=True, help='Input bigWig path') 
    parser.add_argument('-o', '--output', required=True, help='Output file path')
    
    args = parser.parse_args()
    
    # Read the PQS file
    df_pqs = pd.read_csv(args.pqs, sep='\t', header=None, names=['chr', 'start', 'end', 'label'])
    
    # Open the bigWig file
    try:
        bw = pyBigWig.open(args.input)
    except Exception as e:
        print(f"Could not open the bigWig file: {e}")
        sys.exit(1)
    
    results = []
    
    # Process each PQS peak
    for _, row in df_pqs.iterrows():
        chr_p, start_p, end_p, label = row
        
        # Standardize chromosome names
        chrom = str(chr_p)
        if not chrom.startswith('chr'):
            chrom = f"chr{chrom}"
        
        try:
            # Find all bigWig intervals overlapping the PQS and take the maximum
            intervals = bw.intervals(chrom, start_p, end_p)
            
            if intervals:
                # Extract the maximum signal across overlaps
                signals = [value for start, end, value in intervals]
                signal = max(signals) if signals else 0.0
            else:
                signal = 0.0
                
        except Exception as e:
            # Use zero for regions without bigWig coverage
            signal = 0.0
        
        results.append({
            'chr': chr_p, 'start': start_p, 'end': end_p, 'bg4_signal': signal
        })
    
    # Close the bigWig file
    bw.close()
    
    # Save results
    result_df = pd.DataFrame(results)
    os.makedirs(os.path.dirname(args.output) or ".", exist_ok=True)
    result_df.to_csv(args.output, sep='\t', header=False, index=False, 
                     columns=['chr', 'start', 'end', 'bg4_signal'])
    
    print(f"Processed {len(df_pqs)} peaks and saved results to {args.output}")
if __name__ == "__main__":
    main()
