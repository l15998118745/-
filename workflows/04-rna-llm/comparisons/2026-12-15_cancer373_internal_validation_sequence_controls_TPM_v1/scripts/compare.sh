#!/bin/bash
set -eu
bash scripts/analyze.sh scripts/compare.py --output-dir "$PWD/results/comparisons" "$@"
