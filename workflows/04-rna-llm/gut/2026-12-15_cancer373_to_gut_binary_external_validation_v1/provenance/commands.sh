#!/bin/bash
# 在新任务副本中运行，保留 inputs 相对链接。原任务创建命令如下
# python tools/new_task.py --category gut --task cancer373_to_gut_binary_external_validation
set -eu
cd "$(dirname "$0")/.."
test ! -e results/thresholds.tsv
bash scripts/analyze.sh scripts/train.py >logs/train.log 2>&1
sha256sum provenance/protocol.md results/{thresholds,cancer_oof}.tsv results/models/C1.joblib inputs/binary_L2/models/*full* scripts/{train,evaluate}.py >provenance/lock.sha256
bash scripts/analyze.sh scripts/evaluate.py >logs/evaluate.log 2>&1
bash scripts/analyze.sh scripts/qc.py >logs/qc.log 2>&1
bash scripts/analyze.sh scripts/check.py --centers >logs/verify.log 2>&1
sha256sum -c provenance/lock.sha256 >>logs/verify.log
