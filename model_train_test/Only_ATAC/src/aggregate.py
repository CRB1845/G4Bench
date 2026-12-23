#!/usr/bin/env python3
import argparse
import pandas as pd
import subprocess
import os
from concurrent.futures import ProcessPoolExecutor

def aggregate_chr_bdg(infile, chrom, bin_size=50, chunksize=5_000_000):
    '\n    Aggregate bedGraph values for one chromosome and return a DataFrame.\n    '
    chunks = []
    for chunk in pd.read_csv(
        infile, sep="\t", header=None, names=["Chr","start","end","value"],
        dtype={"Chr":"string","start":"int32","end":"int32","value":"float32"},
        chunksize=chunksize
    ):
        chunk = chunk[chunk["Chr"] == chrom]
        if chunk.empty:
            continue
        # Align the start to a bin boundary
        chunk["bin_start"] = (chunk["start"] // bin_size) * bin_size
        chunk["bin_end"] = chunk["bin_start"] + bin_size
        agg = (
            chunk.groupby(["Chr","bin_start","bin_end"], as_index=False)["value"]
            .mean()
            .rename(columns={"bin_start":"start","bin_end":"end"})
        )
        chunks.append(agg)
    if not chunks:
        return None
    df = pd.concat(chunks, ignore_index=True)
    # Sort by start coordinate
    df = df.sort_values("start")
    # Merge duplicate or overlapping bins
    df = df.groupby(["Chr","start","end"], as_index=False)["value"].mean()
    return df

def write_chr_bdg(df, outfile):
    df.to_csv(outfile, sep="\t", index=False, header=False, float_format="%.6f")

def bdg_to_bigwig(bdg_file, chrom_sizes, bw_file):
    cmd = ["bedGraphToBigWig", bdg_file, chrom_sizes, bw_file]
    subprocess.run(cmd, check=True)
    print(f"Created bigWig file: {bw_file}")

def aggregate_bdg_parallel(infile, outfile, bin_size=50, n_jobs=4):
    '\n    Aggregate bedGraph values in parallel across chromosomes.\n    '
    chroms = [f"chr{i}" for i in range(1,23)] + ["chrX","chrY","chrM"]
    tmpdir = "tmp_chr_bdg"
    os.makedirs(tmpdir, exist_ok=True)

    outfiles = []

    with ProcessPoolExecutor(max_workers=n_jobs) as ex:
        futures = {
            ex.submit(aggregate_chr_bdg, infile, chrom, bin_size): chrom for chrom in chroms
        }
        for f in futures:
            chrom = futures[f]
            df = f.result()
            if df is None:
                continue
            tmp_out = os.path.join(tmpdir, f"{chrom}.bdg")
            write_chr_bdg(df, tmp_out)
            outfiles.append(tmp_out)

    # Combine all chromosomes
    with open(outfile, "w") as fout:
        for f in outfiles:
            with open(f) as fin:
                for line in fin:
                    fout.write(line)
            os.remove(f)
    print(f"Merged output: {outfile}")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Aggregate bedGraph data by chromosome in parallel and optionally generate a bigWig file")
    parser.add_argument("input", help="Input bedGraph path")
    parser.add_argument("output", help="Output path for aggregated bedGraph data")
    parser.add_argument("--bin", type=int, default=50, help="Bin size in bp (default 50)")
    parser.add_argument("--n_jobs", type=int, default=4, help="Number of parallel workers")
    parser.add_argument("--chrom-sizes", help="Path to chrom.sizes (required for bigWig output)")
    parser.add_argument("--bigwig", action="store_true", help="Generate a bigWig file")
    args = parser.parse_args()

    aggregate_bdg_parallel(args.input, args.output, bin_size=args.bin, n_jobs=args.n_jobs)

    if args.bigwig:
        if not args.chrom_sizes:
            raise ValueError("Specify --chrom-sizes to generate a bigWig file")
        bw_file = args.output.replace(".bdg", ".bw")
        bdg_to_bigwig(args.output, args.chrom_sizes, bw_file)
