#!/bin/bash
set -euo pipefail
root=$(realpath ../../..)
v="$root/analyses/shared_sequence/runs/v27_expanded/results"
src="$root/analyses/shared_sequence/scripts/inference_v27"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1 TOKENIZERS_PARALLELISM=false
unset PYTHONPATH
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 TMPDIR="$PWD/logs/tmp" HF_HOME="$PWD/logs/hf" XDG_CACHE_HOME="$PWD/logs/cache"
mkdir -p "$TMPDIR" "$HF_HOME" "$XDG_CACHE_HOME"
seeds=(11 23 37 53 71)
id=$SLURM_ARRAY_TASK_ID
seed=${seeds[id/8]}
out="$PWD/results/gene_features/C5a_$seed"
emb="$out/codonbert_embeddings"
test -s "$out/inputs/passed.tsv"
part=$(printf '%02d' "$((id%8))")
if [[ ! -f "$emb/parts/part_$part/summary.json" ]]; then
 "$root/env/bin/python" -B -u "$src/extract_codonbert_embeddings.py" --input-dir "$out/inputs" --repository "$root/source" --model-dir "$root/models/codonbert" --output-dir "$emb/parts/part_$part" --threads 2 --batch-size 4 --parts 8 --part-index "$((id%8))"
fi
(
flock 9
for n in {0..7}; do test -s "$emb/parts/part_0$n/summary.json" || exit 0; done
if [[ ! -s "$out/pooled/summary.json" ]]; then
 "$root/env/bin/python" -B "$src/merge_parts.py" --input-dir "$out/inputs" --embedding-dir "$emb" --smoke-dir "$v/inference_smoke" --parts 8
 "$root/env/bin/python" -B "$src/pool_codonbert_embeddings.py" --embedding-dir "$emb" --mapping "$v/gene_cds_mapping.tsv" --expression "$root/shared/inputs/cancer373_exp.tsv" --output-dir "$out/pooled" --acceptance-column sequence_input_checks_pass
fi
) 9>"$out/pool.lock"
