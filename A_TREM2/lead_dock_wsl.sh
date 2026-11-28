#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
state=${A_DOCK_STATE:-$HOME/.cache/cyclic-peptide-a-docking-v1}
bash "$root/run_docking_linux.sh" prepare
task=dock-linux
if [[ ${1:-} == --pose-repeat ]]; then
    task=pose-repeat-linux
    shift
fi
exec "$state/env/bin/python" -B -X utf8 -u "$root/run_lead.py" "$task" "$@"
