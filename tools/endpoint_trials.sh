#!/bin/sh
# Rebuild round 14 data in a copy of the project, after sh tools/build_cpu.sh.
set -eu
cd "$(dirname "$0")/.."
python3 -c 'from weight_fields import verify; verify(); verify("weight_pair")'
build/endpoint results/weight_fields.csv bench > results/cut_bench.csv
build/endpoint results/weight_fields.csv full > results/cut_full.csv
build/endpoint results/weight_fields.csv stress > results/cut_stress.csv
build/cut_fourth results/weight_pair_fields.csv > results/cut_fourth.csv
python3 endpoint_study.py
