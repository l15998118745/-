#!/bin/bash
set -eu
test ! -s provenance/base.id
sbatch --parsable -p "${SLURM_PARTITIONS:?Set SLURM_PARTITIONS before submitting}" -c 1 --mem=2G -t 00:30:00 -J feat373 -o "$PWD/logs/slurm/base_%j.out" -e "$PWD/logs/slurm/base_%j.err" scripts/features.sh base > provenance/base.id
