# Local paths for this task; import in every task script.
from pathlib import Path
TASK = Path(__file__).resolve().parents[1]
PROJECT = next(p for p in TASK.parents if (p / 'project_config.json').is_file())
INPUTS = TASK / 'inputs'
RESULTS = TASK / 'results'
FIGURES = TASK / 'figures'
LOGS = TASK / 'logs'
PROVENANCE = TASK / 'provenance'
V=PROJECT/'analyses/shared_sequence/runs/v27_expanded/results'
E=V/'expression_weighted_samples'
T=PROJECT/'analyses/TPM'
B=T/'analyses/binary_L2'
F=T/'runs/2026-12-08_embedding_fiveclass/results'
L=T/'analyses/baseline_log2_TPM_fiveclass'
R=T/'comparisons/same_TPM_fiveclass'
TPM=PROJECT/'shared/inputs/cancer373_exp.tsv'
INF=PROJECT/'analyses/shared_sequence/scripts/inference_v27'
seeds=[11,23,37,53,71]
def shuffled(seed):return RESULTS/'gene_features'/f'C5a_{seed}'
