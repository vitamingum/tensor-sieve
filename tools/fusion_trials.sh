#!/bin/sh
# Rebuild round 13 results. Run after sh tools/build_cpu.sh in a working copy.
set -eu
cd "$(dirname "$0")/.."
build/weight_search --pair 136279843 23 343 4 5893 8 23647 11 35647 11 35653 11 83413 12 83415 12 262147 14 1048573 16 4194301 18 16777213 20 > results/weight_pair_search.csv
python3 fusion_study.py pairs
python3 fusion_study.py energy
build/weight_search --many 343 3 1200 > results/deep_small_search.csv
python3 fusion_study.py small
build/weight_search --many 136279843 22 1024 > results/deep_search.csv
python3 fusion_study.py deep
python3 fusion_bounds.py
python3 fusion_study.py
