#!/usr/bin/env python3
import argparse
import pandas as pd
import subprocess
import os
from concurrent.futures import ProcessPoolExecutor

# ------------------ Blacklist handling ------------------

def load_blacklist(blacklist_file):
    'Group blacklisted intervals by chromosome as (start, end) pairs.'
    bl = {}
    if blacklist_file is None:
        return bl
    df = pd.read_csv(
        blacklist_file, sep="\t", header=None,
        names=["Chr","start","end"], usecols=[0,1,2],
        dtype={0:"string",1:"int32",2:"int32"}
    )
    for chrom, group in df.groupby("Chr"):
        bl[chrom] = list(zip(group["start"], group["end"]))
    return bl

def remove_blacklist(df, bl_dict):
    'Exclude blacklisted intervals only when estimating quantiles.'
    if df.empty or not bl_dict:
        return df
    if df["Chr"].iloc[0] not in bl_dict:
        return df
    bad_intervals = bl_dict[df["Chr"].iloc[0]]
    mask = pd.Series(True, index=df.index)
    for start, end in bad_intervals:
        mask &= ~((df["start"] < end) & (df["end"] > start))
    return df[mask]



def find_min_max_ci(infile, chunksize=5_000_000, ci=0.99, blacklist=None):
    values = []
    for chunk in pd.read_csv(
        infile,
        sep="\t",
        header=None,
        names=["Chr", "start", "end", "value"],
        dtype={0:"string",1:"int32",2:"int32",3:"float32"},
        chunksize=chunksize
    ):
        chunk = remove_blacklist(chunk, blacklist)
        if chunk.empty:
            continue
        values.append(chunk["value"])
    if not values:
        raise ValueError("Cannot estimate the interval because the blacklist excluded all values")
    all_values = pd.concat(values)
    lower = all_values.quantile((1-ci)/2)
    upper = all_values.quantile(1-(1-ci)/2)
    return lower, upper



def clean_chr(df):
    keep = [f"chr{i}" for i in range(1,23)] + ["chrX","chrY","chrM"]
    return df[df["Chr"].isin(keep)]

def process_chr(infile, chrom, vmin, vmax, lower, upper, chunksize, outdir):
    outfile = os.path.join(outdir, f"{chrom}.bdg")
    with open(outfile, "w") as f:
        for chunk in pd.read_csv(
            infile,
            sep="\t",
            header=None,
            names=["Chr","start","end","value"],
            dtype={0:"string",1:"int32",2:"int32",3:"float32"},
            chunksize=chunksize
        ):
            chunk = chunk[chunk["Chr"] == chrom]
            if chunk.empty:
                continue
            chunk = clean_chr(chunk)
            if chunk.empty:
                continue
            # Clip values to the CI bounds and retain every bin
            chunk.loc[:, "value_clipped"] = chunk["value"].clip(lower, upper)
            # Min-max scaling
            chunk.loc[:, "scaled"] = (chunk["value_clipped"] - vmin) / (vmax - vmin)
            chunk[["Chr","start","end","scaled"]].to_csv(
                f, sep="\t", index=False, header=False, float_format="%.6f"
            )
    return outfile



def scale_bdg_by_chr_ci(infile, outfile, chrom_sizes=None, to_bigwig=False,
                        chunksize=1_000_000, n_jobs=4, tmpdir="tmp_chr_bdg",
                        ci=0.99, blacklist_file=None):
    os.makedirs(tmpdir, exist_ok=True)

    # Load the blacklist
    blacklist = load_blacklist(blacklist_file)

    # 1. Estimate the CI bounds
    lower, upper = find_min_max_ci(infile, chunksize, ci, blacklist)
    print(f"{int(ci*100)}% CI: lower={lower:.4f}, upper={upper:.4f}")

    # 2. Use the lower and upper bounds for scaling
    vmin, vmax = lower, upper
    if vmin == vmax:
        raise ValueError("Cannot scale the data because all values are identical after clipping")

    chroms = [f"chr{i}" for i in range(1,23)] + ["chrX","chrY","chrM"]


    with ProcessPoolExecutor(max_workers=n_jobs) as ex:
        futures = [
            ex.submit(process_chr, infile, chrom, vmin, vmax, lower, upper, chunksize, tmpdir)
            for chrom in chroms
        ]
        outfiles = [f.result() for f in futures if f.result()]

    with open(outfile, "w") as fout:
        for f in outfiles:
            with open(f) as fin:
                for line in fin:
                    fout.write(line)
            os.remove(f)  # Remove temporary files

    print(f"Merged output: {outfile}")

    if to_bigwig:
        if chrom_sizes is None:
            raise ValueError("Specify --chrom-sizes to generate a bigWig file")
        bigwig_out = outfile.replace(".bdg", ".bw")
        cmd = ["bedGraphToBigWig", outfile, chrom_sizes, bigwig_out]
        subprocess.run(cmd, check=True)
        print(f"Saved bigWig file: {bigwig_out}")

# ------------------ Command-line interface ------------------

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("input", help="Input bedGraph path")
    parser.add_argument("output", help="Output bedGraph path")
    parser.add_argument("--chrom-sizes", help="Path to chrom.sizes (required for bigWig output)")
    parser.add_argument("--bigwig", action="store_true", help="Write a bigWig file")
    parser.add_argument("--chunksize", type=int, default=5_000_000, help="Number of rows to read per chunk")
    parser.add_argument("--n_jobs", type=int, default=8, help="Number of parallel processes")
    parser.add_argument("--tmpdir", default="tmp_chr_bdg", help="Temporary directory for per-chromosome results")
    parser.add_argument("--ci", type=float, default=0.99, help="Central fraction of values used to set clipping bounds (default 0.99)")
    parser.add_argument("--blacklist", help="Path to the hg38 blacklist BED file")
    args = parser.parse_args()

    scale_bdg_by_chr_ci(
        args.input, args.output,
        chrom_sizes=args.chrom_sizes,
        to_bigwig=args.bigwig,
        chunksize=args.chunksize,
        n_jobs=args.n_jobs,
        tmpdir=args.tmpdir,
        ci=args.ci,
        blacklist_file=args.blacklist
    )
