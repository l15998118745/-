# Local paths for this task; import in every task script.
from pathlib import Path
TASK = Path(__file__).resolve().parents[1]
PROJECT = next(p for p in TASK.parents if (p / 'project_config.json').is_file())
INPUTS = TASK / 'inputs'
RESULTS = TASK / 'results'
FIGURES = TASK / 'figures'
LOGS = TASK / 'logs'
PROVENANCE = TASK / 'provenance'
