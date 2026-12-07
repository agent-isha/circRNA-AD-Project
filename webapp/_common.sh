# Shared by the start/test/verify scripts: load webapp/dev.env without overriding variables already set.
WEBAPP_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
if [ -f "$WEBAPP_DIR/dev.env" ]; then
  while IFS='=' read -r key value; do
    case "$key" in ''|\#*) continue ;; esac
    if [ -z "${!key:-}" ]; then export "$key=$value"; fi
  done < "$WEBAPP_DIR/dev.env"
fi
BACKEND_DIR="$WEBAPP_DIR/backend"
FRONTEND_DIR="$WEBAPP_DIR/frontend"
PY="$BACKEND_DIR/.venv/bin/python"
require_venv() {
  if [ ! -x "$PY" ]; then
    echo "Missing $BACKEND_DIR/.venv. Create it once (see README: Setup); this script never recreates it." >&2
    exit 1
  fi
}
