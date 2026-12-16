#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
build/weight_search 136279843 23 343 4 5893 8 23647 11 35647 11 35653 11 83413 12 83415 12 262147 14 1048573 16 4194301 18 16777213 20 > results/weight_search.csv
python3 weight_fields.py
