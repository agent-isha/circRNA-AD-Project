#!/usr/bin/env bash
# Verify the whole chain: cleaned data -> preprocessing -> selected features -> model -> inference -> evaluation.
# Read-only; nothing is retrained. Report: backend/verification/pipeline_report.json (shown on ML Pipeline Status).
set -euo pipefail
source "$(dirname "$0")/_common.sh"
require_venv
cd "$BACKEND_DIR" && exec "$PY" scripts/verify_pipeline.py
