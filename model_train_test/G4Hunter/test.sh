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
: "${G4HUNTER_R:?Set G4HUNTER_R as described in G4Hunter/README.md}"
[[ -s "$G4HUNTER_R" ]] || { echo "Missing $G4HUNTER_R" >&2; exit 1; }

mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/data_pre.py" --bed "$D/test.bed" --fasta "$D/reference/hg38.fa" --output sequences.txt
Rscript "$S/g4hunter_2.R" sequences.txt g4hunter_prediction.txt
