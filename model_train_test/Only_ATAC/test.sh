#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed ATAC/atac.bedGraph reference/hg38.sizes reference/blacklist.bed; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/bigwigscaled_CI.py" "$D/ATAC/atac.bedGraph" scaled.bdg \
    --chrom-sizes "$D/reference/hg38.sizes" \
    --blacklist "$D/reference/blacklist.bed"
python "$S/aggregate.py" scaled.bdg bins.bdg --bin 50
python "$S/bdg_intersect.py" bins.bdg "$D/test.bed" only_atac_prediction.bdg --method mean
