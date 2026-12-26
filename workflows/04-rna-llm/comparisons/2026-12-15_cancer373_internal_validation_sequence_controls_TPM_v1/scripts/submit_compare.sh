#!/bin/bash
set -eu
dep=afterok
for f in provenance/fit*.id; do dep="$dep:$(cat "$f")"; done
test ! -s provenance/compare.id
sbatch --parsable --dependency="$dep" -p "${SLURM_PARTITIONS:?Set SLURM_PARTITIONS before submitting}" -c 1 --mem=2G -t 00:30:00 -J eval373 -o "$PWD/logs/slurm/eval_%j.out" -e "$PWD/logs/slurm/eval_%j.err" scripts/compare.sh --final > provenance/compare.id
