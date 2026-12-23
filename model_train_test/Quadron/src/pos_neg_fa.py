#!/usr/bin/env python3
import sys
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def extract_sequences_with_extension(bed_file, genome_fasta, positive_output, negative_output, extension=100):
    '\n    Center windows of the requested length on BED intervals and write positive and negative sequences to separate FASTA files.\n    '
    # Read genome sequences
    genome = SeqIO.to_dict(SeqIO.parse(genome_fasta, "fasta"))
    
    # Open the output file
    positive_records = []
    negative_records = []
    
    # Read the BED file
    print("Processing BED intervals...")
    with open(bed_file, 'r') as f:
        for i, line in enumerate(f):
            parts = line.strip().split('\t')
            if len(parts) >= 4:
                chrom, start, end, label = parts[0], int(parts[1]), int(parts[2]), parts[3]
                
                # Check that the chromosome exists
                if chrom not in genome:
                    print(f"Warning: skipping {chrom} because it is absent from the reference genome")
                    continue
                
                # Center the resized window on the original interval midpoint
                center = (start + end) // 2
                extended_start = max(0, center - extension // 2)
                extended_end = center + extension // 2
                
                # Check chromosome boundaries
                chrom_length = len(genome[chrom].seq)
                if extended_start < 0:
                    extended_start = 0
                if extended_end > chrom_length:
                    extended_end = chrom_length
                
                # Extract the sequence
                try:
                    sequence = genome[chrom].seq[extended_start:extended_end]
                    
                    # Convert to uppercase
                    sequence_upper = sequence.upper()
                    
                    # Create a sequence record
                    record = SeqRecord(
                        sequence_upper,
                        id=f"region_{i+1}_{chrom}:{extended_start}-{extended_end}",
                        description=f"original={start}-{end}_label={label}_extended={extension}bp"
                    )
                    
                    # Group sequences by label
                    if label == '1':
                        positive_records.append(record)
                    elif label == '0':
                        negative_records.append(record)
                        
                except Exception as e:
                    print(f"Error extracting sequence at {chrom}:{extended_start}-{extended_end}: {e}")
    
    # Save sequences
    print(f"Saving {len(positive_records)} positive sequences to {positive_output}")
    SeqIO.write(positive_records, positive_output, "fasta")
    
    print(f"Saving {len(negative_records)} negative sequences to {negative_output}")
    SeqIO.write(negative_records, negative_output, "fasta")
    
    print("Done.")

def main():
    parser = argparse.ArgumentParser(description='Extract sequences from centered BED windows and split them by label')
    parser.add_argument('bed_file', help='Input BED path')
    parser.add_argument('genome_fasta', help='Genome FASTA path')
    parser.add_argument('positive_output', help='Output file for positive sequences')
    parser.add_argument('negative_output', help='Output file for negative sequences')
    parser.add_argument('--extension', type=int, default=100, 
                       help='Window length in bp centered on each interval midpoint (default 100)')
    
    args = parser.parse_args()
    
    extract_sequences_with_extension(
        args.bed_file, 
        args.genome_fasta, 
        args.positive_output, 
        args.negative_output,
        extension=args.extension
    )

if __name__ == "__main__":
    main()
