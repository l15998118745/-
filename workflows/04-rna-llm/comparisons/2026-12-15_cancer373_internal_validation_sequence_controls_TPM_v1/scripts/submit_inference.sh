#!/bin/bash
set -eu
test ! -e provenance/infer.id
sbatch --parsable --partition="${SLURM_PARTITIONS:?Set SLURM_PARTITIONS before submitting}" --cpus-per-task=2 --mem=4G --time=03:00:00 --array=0-39%10 --job-name=cds373 --output="$PWD/logs/slurm/infer_%A_%a.out" --error="$PWD/logs/slurm/infer_%A_%a.err" scripts/infer.sh > provenance/infer.id
