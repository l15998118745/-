#!/bin/bash
set -eu
bash scripts/analyze.sh scripts/features.py "$1" --output-dir "$PWD/results"
