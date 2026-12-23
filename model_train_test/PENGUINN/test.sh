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
mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/test_pre.py" --bed "$D/test.bed" --fasta "$D/reference/hg38.fa" --output test.fasta
python "$S/penguinn.py" --input test.fasta --output penguinn_prediction.txt --model model.h5
