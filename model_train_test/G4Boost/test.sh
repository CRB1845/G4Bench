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
: "${G4BOOST_DIR:?Set G4BOOST_DIR as described in G4Boost/README.md}"
[[ -s "$G4BOOST_DIR/G4Boost.py" ]] || { echo "Missing $G4BOOST_DIR/G4Boost.py" >&2; exit 1; }
[[ -s "$G4BOOST_DIR/G4Boost_classifier.json" ]] || { echo "Missing $G4BOOST_DIR/G4Boost_classifier.json" >&2; exit 1; }
[[ -s "$G4BOOST_DIR/G4Boost_regressor.json" ]] || { echo "Missing $G4BOOST_DIR/G4Boost_regressor.json" >&2; exit 1; }

mkdir -p "$ROOT/results"
cd "$ROOT/results"

python "$S/fa.py" "$D/test.bed" "$D/reference/hg38.fa" test.fasta
(cd "$G4BOOST_DIR" && python G4Boost.py --fasta "$ROOT/results/test.fasta" -q)
python "$S/prob_sorted.py" test.fasta.g4scores.csv --output_file g4boost_prediction.tsv
