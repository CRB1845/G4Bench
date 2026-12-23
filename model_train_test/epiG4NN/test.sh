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

python "$S/ex_1000.py" -i "$D/test.bed" -o test.1000.bed
python "$S/save_inputs.py" --hg38 "$D/reference/hg38.fa" --bed test.1000.bed --outdir test
python "$S/test_seq.py" --model model/checkpoint --test test --output "$PWD/epig4nn_prediction.csv"
