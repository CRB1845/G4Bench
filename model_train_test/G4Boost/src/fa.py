#!/usr/bin/env python3
import sys
import argparse
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

def extract_sequences_original_length(bed_file, genome_fasta, output_fasta):
    '\n    Extract sequences at their original BED interval lengths.\n    '
    # Read genome sequences
    genome = SeqIO.to_dict(SeqIO.parse(genome_fasta, "fasta"))
    
    # Extract sequences for BED intervals
    print("Processing BED intervals...")
    with open(output_fasta, 'w') as out_f:
        with open(bed_file, 'r') as f:
            for i, line in enumerate(f):
                parts = line.strip().split('\t')
                if len(parts) >= 4:
                    chrom, start, end, label = parts[0], int(parts[1]), int(parts[2]), parts[3]
                    
                    # Check that the chromosome exists
                    if chrom not in genome:
                        print(f"Warning: skipping {chrom} because it is absent from the reference genome")
                        continue
                    
                    # Check chromosome boundaries
                    chrom_length = len(genome[chrom].seq)
                    if start < 0:
                        start = 0
                    if end > chrom_length:
                        end = chrom_length
                    
                    # Preserve the original interval length
                    try:
                        sequence = genome[chrom].seq[start:end]
                        
                        # Convert to uppercase
                        sequence_upper = str(sequence).upper()
                        
                        # Write a FASTA header and a single sequence line per record
                        out_f.write(f">{chrom}:{start}-{end}\n")
                        out_f.write(f"{sequence_upper}\n")
                            
                    except Exception as e:
                        print(f"Error extracting sequence at {chrom}:{start}-{end}: {e}")
    
    print(f"Sequences saved to {output_fasta}")

def main():
    parser = argparse.ArgumentParser(description='Extract sequences at their original BED interval lengths')
    parser.add_argument('bed_file', help='Input BED path')
    parser.add_argument('genome_fasta', help='Genome FASTA path')
    parser.add_argument('output_fasta', help='Output FASTA path')
    
    args = parser.parse_args()
    
    extract_sequences_original_length(
        args.bed_file, 
        args.genome_fasta, 
        args.output_fasta
    )

if __name__ == "__main__":
    main()
