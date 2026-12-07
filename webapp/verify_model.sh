#!/usr/bin/env bash
# Check the app's frozen model artifacts and run a genuine inference smoke test (no research data needed).
# Report: backend/verification/model_report.json
set -euo pipefail
source "$(dirname "$0")/_common.sh"
require_venv
cd "$BACKEND_DIR" && exec "$PY" scripts/verify_pipeline.py --model-only
