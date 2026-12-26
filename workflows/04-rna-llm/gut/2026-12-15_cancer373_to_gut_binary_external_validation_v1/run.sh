#!/usr/bin/env bash
set -euo pipefail
task_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)"
cd "$task_dir"
export PYTHONDONTWRITEBYTECODE=1
export TMPDIR="$task_dir/logs/tmp"
export MPLCONFIGDIR="$task_dir/logs/matplotlib_cache"
export XDG_CACHE_HOME="$task_dir/logs/cache"
export HF_HOME="$task_dir/logs/huggingface"
mkdir -p "$TMPDIR" "$MPLCONFIGDIR" "$XDG_CACHE_HOME" "$HF_HOME"
entry="${1:?Usage: bash run.sh scripts/entry.py [arguments]}"
shift
resolved_entry="$(realpath -e -- "$entry")"
case "$resolved_entry" in
  "$task_dir"/scripts/*.py) ;;
  *) echo "Choose a Python entry inside this task's scripts/ directory" >&2; exit 2 ;;
esac
check_output() {
  local dest
  dest="$(realpath -m -- "$1")"
  case "$dest" in
    "$task_dir"/results|"$task_dir"/results/*|"$task_dir"/figures|"$task_dir"/figures/*|"$task_dir"/logs|"$task_dir"/logs/*|"$task_dir"/provenance|"$task_dir"/provenance/*) ;;
    *) echo "Output must be inside this task's results, figures, logs or provenance directory" >&2; exit 2 ;;
  esac
}
expect_output=false
for arg in "$@"; do
  if "$expect_output"; then
    check_output "$arg"
    expect_output=false
    continue
  fi
  case "$arg" in
    --output-dir|--output) expect_output=true ;;
    --output-dir=*|--output=*) check_output "${arg#*=}" ;;
  esac
done
if "$expect_output"; then
  echo "Missing output path" >&2
  exit 2
fi
export RNA_LLM_TASK_DIR="$task_dir"
exec "${TASK_PYTHON:-python}" -B -u "$resolved_entry" "$@"
