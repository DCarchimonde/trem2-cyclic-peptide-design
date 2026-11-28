#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
state="${A_DOCK_STATE:-$HOME/.cache/cyclic-peptide-a-docking-v1}"
mkdir -p "$state"
exec 9>"$state/setup.lock"
flock 9
if ! command -v uv >/dev/null; then
  if [[ ! -x "$state/tools/bin/python" ]]; then
    python3 -m venv "$state/tools"
  fi
  if [[ ! -x "$state/tools/bin/uv" ]]; then
    "$state/tools/bin/python" -m pip install uv==0.13.9
  fi
  export PATH="$state/tools/bin:$PATH"
fi
export UV_PYTHON_INSTALL_DIR="$state/py" UV_CACHE_DIR="$state/uv_cache"
if [[ ! -x "$state/env/bin/python" ]]; then
  uv python install 3.12 --no-bin
  uv venv "$state/env" --python 3.12
fi
uv pip install --python "$state/env/bin/python" -r "$root/source/requirements.txt"
flock -u 9
if [[ "${1:-dock}" == prepare ]]; then
  "$state/env/bin/python" -c 'from openbabel import openbabel; import rdkit; print("A_DOCK_ENV_OK", rdkit.__version__)'
else
  exec "$state/env/bin/python" -X utf8 "$root/run_a.py" dock
fi
