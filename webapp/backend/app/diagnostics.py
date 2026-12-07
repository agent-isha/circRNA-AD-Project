"""In-process counters for the diagnostics page. Reset when the backend restarts; nothing is persisted."""

from __future__ import annotations

import threading
import time

APP_VERSION = "1.1.0"


class Stats:
    def __init__(self) -> None:
        self._lock = threading.Lock()
        self.started_at = time.time()
        self.predictions_ok = 0
        self.samples_refused = 0
        self.last_prediction_at: float | None = None
        self.reports_ok = 0
        self.request_errors = 0
        self.last_error: dict | None = None
        self.last_health_at: float | None = None

    def prediction(self, n_ok: int, n_refused: int) -> None:
        with self._lock:
            self.predictions_ok += n_ok
            self.samples_refused += n_refused
            if n_ok:
                self.last_prediction_at = time.time()

    def report(self) -> None:
        with self._lock:
            self.reports_ok += 1

    def error(self, method: str, path: str, status: int, message: str) -> None:
        with self._lock:
            self.request_errors += 1
            self.last_error = {"at": time.time(), "method": method, "path": path, "status": status, "message": message[:300]}

    def health(self) -> None:
        with self._lock:
            self.last_health_at = time.time()

    def snapshot(self) -> dict:
        with self._lock:
            return {"started_at": self.started_at, "uptime_s": round(time.time() - self.started_at, 1),
                    "predictions_ok": self.predictions_ok, "samples_refused": self.samples_refused,
                    "last_prediction_at": self.last_prediction_at, "reports_ok": self.reports_ok,
                    "request_errors": self.request_errors, "last_error": self.last_error,
                    "last_health_at": self.last_health_at}
