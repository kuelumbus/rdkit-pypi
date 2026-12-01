#!/usr/bin/env bash
# Prepare test_full/ and run the upstream Python UnitTest suite against the installed wheel.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"

bash "$SCRIPT_DIR/prepare_test_full.sh"

export RDBASE="$ROOT/.rdkit-src"
python -I -m pytest --verbose --failed-first \
  --import-mode=importlib --override-ini=addopts= \
  "$ROOT/test_full"
