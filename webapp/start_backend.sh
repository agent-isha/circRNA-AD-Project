#!/usr/bin/env bash
# Start FastAPI on BACKEND_HOST:BACKEND_PORT (webapp/dev.env, default 127.0.0.1:8002) with dev tools enabled.
set -euo pipefail
source "$(dirname "$0")/_common.sh"
require_venv
if lsof -nP -iTCP:"$BACKEND_PORT" -sTCP:LISTEN >/dev/null 2>&1; then
  echo "Port $BACKEND_PORT is already in use (another backend may already be running):" >&2
  lsof -nP -iTCP:"$BACKEND_PORT" -sTCP:LISTEN >&2 || true
  echo "Stop it, or run with another port: BACKEND_PORT=8003 ./start_backend.sh (and the same for start_frontend.sh)." >&2
  exit 1
fi
export CIRCRNA_DEV_TOOLS="${CIRCRNA_DEV_TOOLS:-1}"  # local test runner + report links; never set this in production
echo "Backend: http://$BACKEND_HOST:$BACKEND_PORT   (API docs: /docs, dev tools: $CIRCRNA_DEV_TOOLS)"
cd "$BACKEND_DIR"
# --reload-dir app: test results and verification reports written under backend/ must not restart the server.
exec .venv/bin/uvicorn app.main:app --reload --reload-dir app --host "$BACKEND_HOST" --port "$BACKEND_PORT"
