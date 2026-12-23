#!/usr/bin/env python3
import argparse
import pybedtools
import pandas as pd
import numpy as np
from collections import defaultdict

def aggregate_bdg_to_peaks(bdg_file, peak_file, output_file, method="mean"):
    # Intersect intervals with pybedtools
    bdg = pybedtools.BedTool(bdg_file)
    peaks = pybedtools.BedTool(peak_file)

    intersected = peaks.intersect(bdg, wa=True, wb=True)

    peak_values = defaultdict(list)

    for interval in intersected:
        try:
            bdg_value = float(interval[-1])  # Last bedGraph column
        except (ValueError, IndexError):
            continue
        peak_key = (interval[0], int(interval[1]), int(interval[2]))
        peak_values[peak_key].append(bdg_value)

    rows = []
    for (chr_, start, end), values in peak_values.items():
        if not values:
            continue
        if method == "mean":
            agg_value = float(np.mean(values))
        elif method == "max":
            agg_value = float(np.max(values))
        elif method == "median":
            agg_value = float(np.median(values))
        else:
            raise ValueError(f"Unknown aggregation method: {method}")
        rows.append([chr_, start, end, agg_value])

    # Save results
    df = pd.DataFrame(rows, columns=["Chr", "start", "end", "value"])
    df.to_csv(output_file, sep="\t", index=False, header=False, float_format="%.6f")
    print(f"Aggregated signals using {method} and saved results to {output_file}")
    return df

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Calculate the mean, maximum or median bedGraph signal per peak")
    parser.add_argument("bdg", help="Input bedGraph file with four columns")
    parser.add_argument("peak", help="Input peak file with at least three columns")
    parser.add_argument("output", help="Output bedGraph file with four columns")
    parser.add_argument("--method", choices=["mean", "max", "median"], default="mean",
                        help="Aggregation method (default mean)")
    args = parser.parse_args()

    aggregate_bdg_to_peaks(args.bdg, args.peak, args.output, args.method)
    globals().update(locals())
