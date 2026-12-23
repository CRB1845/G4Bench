#!/usr/bin/env bash
set -euo pipefail

# Resolve example paths relative to this script.
ROOT="$(cd "$(dirname "$0")" && pwd)"
S="$ROOT/src"
D="$ROOT/../example_data"
for input in test.bed reference/hg38.fa; do
    if [[ ! -s "$D/$input" ]]; then
        echo "Missing or empty input: $D/$input. See $D/README.md" >&2
        exit 1
    fi
done
results="$ROOT/results"
if [[ $# == 1 && "$1" == --geo-demo ]]; then
    results="$ROOT/results_geo_demo"
elif [[ $# != 0 ]]; then
    echo "Usage: bash test.sh [--geo-demo]" >&2
    exit 2
fi
mkdir -p "$results"
cd "$results"

python "$S/test_215bp.py" -b "$D/test.bed" -o test.fasta
python "$S/G4mismatch_scan.py" -dp test.fasta -of "$PWD" -obg g4mismatch_prediction -mp model/model.h5 -m 1 -c 0 -bs 128 -a 1
