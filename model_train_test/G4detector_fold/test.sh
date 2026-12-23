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

python "$S/train_215.py" "$D/test.bed" "$D/reference/hg38.fa" test.fa 215
mkdir -p test_lunp
(cd test_lunp && RNAplfold -u 1 < ../test.fa)
python "$S/g4_inference_fold.py" -f test.fa -m models/benchmark -l test_lunp -o g4detector_fold_prediction.csv
