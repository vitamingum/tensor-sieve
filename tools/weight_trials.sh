#!/bin/sh
# Run after tools/build_cpu.sh. Overwrites the round 12 results.
set -eu
cd "$(dirname "$0")/.."
sh tools/find_weights.sh
for task in check full dense record prefix hybrid; do
    result=$task
    if [ "$task" = check ]; then result=checks; fi
    build/weight_run results/weight_fields.csv "$task" > "results/weight_$result.csv"
done
python3 weight_cold.py > results/weight_cold.csv
build/weight_float results/weight_fields.csv > results/weight_float.csv
build/weight_search --compact 136279843 23 > results/weight_compact_search.csv
python3 weight_fields.py --compact
build/weight_run results/weight_compact_fields.csv stress > results/weight_stress.csv
build/weight_run results/weight_compact_fields.csv record > results/weight_compact.csv
python3 weight_summary.py
