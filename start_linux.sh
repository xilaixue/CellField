#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
if [ ! -f .venv/.cellfield_ready ]; then
  "${PYTHON:-python3}" setup_cellfield.py --offline
  touch .venv/.cellfield_ready
fi
exec .venv/bin/python cf.py serve "$@"
