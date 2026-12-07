#!/usr/bin/env bash
# Start Vite. /api is proxied to BACKEND_HOST:BACKEND_PORT from webapp/dev.env (same values as start_backend.sh).
set -euo pipefail
source "$(dirname "$0")/_common.sh"
if [ ! -d "$FRONTEND_DIR/node_modules" ]; then
  echo "Missing frontend/node_modules. Run once: npm --prefix \"$FRONTEND_DIR\" install" >&2
  exit 1
fi
echo "Frontend proxies /api -> http://$BACKEND_HOST:$BACKEND_PORT (Vite uses port $FRONTEND_PORT, or the next free one)"
cd "$FRONTEND_DIR"
exec npm run dev
