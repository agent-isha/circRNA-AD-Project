#!/usr/bin/env bash
# Run the backend test suite verbosely (each test and its PASSED/FAILED status), then the frontend tests.
# Results also stream to backend/test_results/ and appear on the System Diagnostics & Test Monitor page.
#   ./run_tests.sh              backend + frontend
#   ./run_tests.sh --backend    backend only (extra args go to pytest, e.g. ./run_tests.sh --backend -k report)
set -uo pipefail
source "$(dirname "$0")/_common.sh"
require_venv
ONLY_BACKEND=0
if [ "${1:-}" = "--backend" ]; then ONLY_BACKEND=1; shift; fi
echo "== Backend tests (pytest) =="
(cd "$BACKEND_DIR" && "$PY" -m pytest -v -rA --durations=5 "$@")
backend=$?
frontend=0
if [ "$ONLY_BACKEND" = 0 ]; then
  echo; echo "== Frontend tests (Vitest) =="
  (cd "$FRONTEND_DIR" && npx vitest run --reporter=verbose)
  frontend=$?
fi
echo; echo "Backend exit code: $backend   Frontend exit code: $frontend"
[ "$backend" = 0 ] && [ "$frontend" = 0 ]
