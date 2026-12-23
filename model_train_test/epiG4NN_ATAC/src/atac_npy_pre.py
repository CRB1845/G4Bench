import pandas as pd
import numpy as np
import argparse
import os
from tqdm import tqdm
from Bio import SeqIO
from sklearn.preprocessing import MinMaxScaler


def hot_encode_seq(let):
    if let == 'A':
        return np.array([1, 0, 0, 0])
    elif let == 'T':
        return np.array([0, 1, 0, 0])
    elif let == 'C':
        return np.array([0, 0, 1, 0])
    elif let == 'G':
        return np.array([0, 0, 0, 1])
    elif let == 'N':
        return np.array([0, 0, 0, 0])

def transform_input(inputs_):
    inputs = []
    for i in tqdm(range(len(inputs_)), desc="One-hot encoding"):
        x = np.array([hot_encode_seq(let) for let in inputs_[i]]).T
        inputs.append(x)
    return np.array(inputs)

def check_argv():
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--hg38", default="hg38.fa", required=True, type=str, help="path to hg38.fa"
    )
    parser.add_argument(
        "--bed", required=True, type=str, help="1000bp BED with labels (0/1)"
    )
    parser.add_argument(
        "--bedgraph_dir", required=True, type=str, help="Dir containing per-chromosome bedGraph files"
    )
    parser.add_argument(
        "--output_dir", default="data/inputs_numpy", type=str
    )
    return parser.parse_args()

args = check_argv()



# === Load the reference FASTA ===
print("Loading genome FASTA...")
region = ['chr' + str(i) for i in range(1, 23)] + ['chrX', 'chrY']
seq_dict = {}
with open(args.hg38, mode='r') as handle:
    for record in SeqIO.parse(handle, 'fasta'):
        if record.id in region:
            seq_dict[record.id] = str(record.seq)

# === Read BED intervals ===
print("Loading BED regions...")
bed = pd.read_csv(args.bed, sep='\t', header=None, names=['chr', 'start', 'end', 'label'])

# === Process each chromosome ===
for chrn in region:
    bed_chr = bed[bed['chr'] == chrn].copy()
    if len(bed_chr) == 0:
        continue

    print(f"\n=== Processing {chrn}: {len(bed_chr)} samples ===")

    # === Index ATAC signal by position ===
    atac_path = os.path.join(args.bedgraph_dir, f"{chrn}.bedGraph")
    atac_dict = {}
    if os.path.exists(atac_path):
        print(f"  Reading ATAC bedGraph for {chrn}...")
        atac = pd.read_csv(atac_path, sep='\t', header=None, names=['chr', 'start', 'end', 'signal'])
        for _, row in tqdm(atac.iterrows(), total=len(atac), desc=f"{chrn} indexing ATAC"):
            for pos in range(row['start'], row['end']):
                atac_dict[pos] = row['signal']
    else:
        print(f"   No ATAC file for {chrn}, all zeros will be used.")

    # === Extract sequences and ATAC signals ===
    sequences = []
    atac_signals = []
    labels = []

    for _, row in tqdm(bed_chr.iterrows(), total=len(bed_chr), desc=f"{chrn} extracting"):
        start, end = row['start'], row['end']
        length = end - start

        # Recenter intervals of other lengths in a 1,000 bp window
        if length != 1000:
            center = (start + end) // 2
            start = max(0, center - 500)
            end = start + 1000

            # Keep the window within the chromosome
            chr_len = len(seq_dict[chrn])
            if end > chr_len:
                end = chr_len
                start = max(0, end - 1000)

        # Extract the sequence
        seq = seq_dict[chrn][start:end].upper()

        # Pad short sequences to 1,000 bp, including those from shorter chromosomes
        if len(seq) < 1000:
            seq = seq + 'N' * (1000 - len(seq))

        sequences.append(seq)

        signal = [atac_dict.get(pos, 0.0) for pos in range(start, end)]
        atac_signals.append(signal)

        labels.append(float(row['label']))

    # === Encode sequences and normalize signals ===
    input_seqs = transform_input(sequences)
    input_atac = MinMaxScaler().fit_transform(np.array(atac_signals))
    labels = np.array(labels)

    print("Saving numpy files...")

    subdir = 'train_atac_1000nt'
    writedir = os.path.join(args.output_dir, subdir)
    os.makedirs(writedir, exist_ok=True)


    np.save(os.path.join(writedir, f"{chrn}_seqs.npy"), input_seqs)
    np.save(os.path.join(writedir, f"{chrn}_epi.npy"), input_atac)
    np.save(os.path.join(writedir, f"{chrn}_labels.npy"), labels)

    print(f" Saved {chrn}: {len(labels)} samples to {writedir}")
