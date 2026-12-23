import pandas as pd
import numpy as np
import argparse
import os
from tqdm import tqdm
from Bio import SeqIO
from sklearn.preprocessing import MinMaxScaler


def complementary(base):
    return {'A': 'T', 'T': 'A', 'C': 'G', 'G': 'C'}.get(base.upper(), 'N')


def hot_encode_seq(base):
    return {
        'A': np.array([1, 0, 0, 0]),
        'T': np.array([0, 1, 0, 0]),
        'C': np.array([0, 0, 1, 0]),
        'G': np.array([0, 0, 0, 1])
    }.get(base.upper(), np.array([0, 0, 0, 0]))


def transform_input(sequences):
    inputs = []
    for seq in tqdm(sequences, desc="One-hot encoding"):
        x = np.array([hot_encode_seq(base) for base in seq]).T
        if x.shape[1] == 1000:
            inputs.append(x)
    return np.array(inputs)


def adjust_bed_to_1000bp(bed_df):
    center = ((bed_df[1] + bed_df[2]) // 2).astype(int)
    bed_df[1] = (center - 500).clip(lower=0)
    bed_df[2] = bed_df[1] + 1000
    return bed_df


def parse_args():
    parser = argparse.ArgumentParser()
    parser.add_argument('--hg38', required=True, help="Path to hg38 reference fasta")
    parser.add_argument('--bed', required=True, help="Input BED file: chr, start, end, label")
    parser.add_argument('--outdir', required=True, help="Output directory for .npy files")
    return parser.parse_args()


def main():
    args = parse_args()
    bed_path = args.bed
    fasta_path = args.hg38
    output_dir = args.outdir

    os.makedirs(output_dir, exist_ok=True)

    print("Loading BED file")
    bed_df = pd.read_csv(bed_path, sep='\t', header=None)
    bed_df = adjust_bed_to_1000bp(bed_df)
    bed_df.columns = ['chr', 'start', 'end', 'label']

    print("Loading hg38 reference genome")
    genome = {}
    with open(fasta_path, 'r') as handle:
        for record in SeqIO.parse(handle, 'fasta'):
            genome[record.id] = str(record.seq)

    chrom_list = bed_df['chr'].unique()

    for chrn in chrom_list:
        print(f"Processing {chrn}")
        chr_bed = bed_df[bed_df['chr'] == chrn]

        sequences = []
        labels = []

        for _, row in tqdm(chr_bed.iterrows(), total=len(chr_bed), desc=f"{chrn}"):
            start, end = int(row['start']), int(row['end'])
            label = float(row['label'])

            if chrn not in genome:
                continue
            if end > len(genome[chrn]) or end - start != 1000:
                continue

            seq = genome[chrn][start:end].upper()
            sequences.append(seq)
            labels.append(label)

        if not sequences:
            continue

        X = transform_input(sequences)
        y = np.array(labels)

        scaler = MinMaxScaler()
        y_scaled = scaler.fit_transform(y.reshape(-1, 1)).flatten()

        out_subdir =output_dir
        os.makedirs(out_subdir, exist_ok=True)

        np.save(os.path.join(out_subdir, f"{chrn}_seqs.npy"), X)
        np.save(os.path.join(out_subdir, f"{chrn}_labels.npy"), y_scaled)

        print(f"Saved: {X.shape[0]} sequences for {chrn}")


if __name__ == '__main__':
    main()
