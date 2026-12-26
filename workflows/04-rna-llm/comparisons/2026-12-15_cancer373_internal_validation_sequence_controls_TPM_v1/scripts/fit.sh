#!/bin/bash
set -eu
if [[ "$1" == base ]]; then
 methods=(C1 C3 C7 C6_k{1..6} C2_{11,23,37,53,71} C4_{11,23,37,53,71})
 name=${methods[SLURM_ARRAY_TASK_ID]}
else
 name=C5a_$1
 bash scripts/features.sh "$1"
fi
bash scripts/analyze.sh scripts/fit.py "$name" --output-dir "$PWD/results"
