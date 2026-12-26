# 运行记录。已提交的作业请勿重复提交。
bash scripts/analyze.sh scripts/check.py --output-dir "$PWD/results/input_qc"
bash scripts/analyze.sh scripts/shuffle.py --output-dir "$PWD/results/gene_features"
bash scripts/submit_inference.sh
bash scripts/submit_base.sh
# base 成功后做 C4_11 入口检查，保存的第一折模型由后续作业续用
bash scripts/analyze.sh scripts/fit.py C4_11 --output-dir "$PWD/results" 2>&1 | head -10
bash scripts/submit_fit.sh
bash scripts/compare.sh
bash scripts/submit_compare.sh
