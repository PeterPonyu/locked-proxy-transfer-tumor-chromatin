#!/usr/bin/env bash
# Thin runtime wrapper. The caller supplies an interpreter.
set -euo pipefail
PY="${ANALYSIS_PYTHON:-python3}"
if ! command -v "$PY" >/dev/null 2>&1; then
  echo "missing python interpreter: $PY (set ANALYSIS_PYTHON)" >&2
  exit 1
fi
exec "$PY" "$@"
