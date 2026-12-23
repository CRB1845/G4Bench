#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed reference/hg38.fa ATAC/atac.bw; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/ex_201bp.py" -i "$D/test.bed" -o test.201.bed
python "$S/clean_atac.py" -i test.201.bed -o test.clean.bed -g "$D/reference/hg38.fa" -b "$D/ATAC/atac.bw"
Rscript "$S/test_epi.R" test.clean.bed "$PWD/model.hdf5" deepg4_atac_prediction.csv "$D/ATAC/atac.bw"
