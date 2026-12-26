#!/bin/bash
set -euo pipefail
common=(--parsable -p "${SLURM_PARTITIONS:?Set SLURM_PARTITIONS before submitting}" -c 1 --mem=1700M -t 03:00:00 -J fit373 -o "$PWD/logs/slurm/fit_%A_%a.out" -e "$PWD/logs/slurm/fit_%A_%a.err")
if [[ ! -s provenance/fit.id ]]; then
 sbatch "${common[@]}" --array=0-18%6 scripts/fit.sh base > provenance/fit.id
fi
n=0
for s in 11 23 37 53 71; do
 dep=afterok
 for part in {0..7}; do dep="$dep:$(cat provenance/infer.id)_$n"; n=$((n+1)); done
 if [[ ! -s "provenance/fit_$s.id" ]]; then
  sbatch "${common[@]}" --dependency="$dep" scripts/fit.sh "$s" > "provenance/fit_$s.id"
 fi
done
