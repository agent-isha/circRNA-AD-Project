"""Development-only endpoints: run the fixed pytest command, run pipeline verification, open report files.

Enabled only when the backend is started with CIRCRNA_DEV_TOOLS=1 (start_backend.sh does this), and only for
requests from this machine that carry the X-Dev-Tools header (a cross-site page cannot add it: CORS preflight
fails for non-localhost origins). The browser never supplies a command, path or argument.
"""

from __future__ import annotations

import json
import logging
import os
import subprocess
import sys
import threading
import time

from fastapi import APIRouter, Depends, HTTPException, Request
from fastapi.responses import FileResponse

from app.paths import (ARTIFACTS, BACKEND, PIPELINE_REPORT, SERVABLE, TEST_RESULTS, artifact_path)

log = logging.getLogger("circrna")
LOCAL_HOSTS = {"127.0.0.1", "::1", "localhost"}
TEST_COMMAND = [sys.executable, "-m", "pytest", "-v", "-p", "no:cacheprovider"]
VERIFY_COMMAND = [sys.executable, "scripts/verify_pipeline.py"]
_procs: dict[str, subprocess.Popen] = {}
_lock = threading.Lock()


def dev_tools_enabled() -> bool:
    return os.getenv("CIRCRNA_DEV_TOOLS") == "1"


def require_dev(request: Request) -> None:
    if not dev_tools_enabled():
        raise HTTPException(403, detail={"message": "Development tools are disabled. Start the backend with "
                                                    "./start_backend.sh (sets CIRCRNA_DEV_TOOLS=1) on your own machine."})
    host = request.client.host if request.client else ""
    if host not in LOCAL_HOSTS:
        raise HTTPException(403, detail={"message": "Development tools are only available from this computer."})


def require_dev_post(request: Request) -> None:
    require_dev(request)
    if request.headers.get("x-dev-tools") != "1":
        raise HTTPException(403, detail={"message": "Missing X-Dev-Tools header."})


router = APIRouter(prefix="/api/dev")


def _running(name: str) -> bool:
    p = _procs.get(name)
    return p is not None and p.poll() is None


def _start(name: str, cmd: list[str], env_extra: dict, log_name: str) -> dict:
    with _lock:
        if _running(name):
            raise HTTPException(409, detail={"message": f"A {name} run is already in progress."})
        TEST_RESULTS.mkdir(exist_ok=True)
        out = open(TEST_RESULTS / log_name, "w")  # noqa: SIM115 - closed when the process ends
        env = {**os.environ, **env_extra}
        env.pop("CIRCRNA_DEV_TOOLS", None)  # the child never gets dev tools itself
        _procs[name] = subprocess.Popen(cmd, cwd=BACKEND, stdout=out, stderr=subprocess.STDOUT, env=env)
        threading.Thread(target=lambda p=_procs[name], f=out: (p.wait(), f.close()), daemon=True).start()
    log.info("[DEV] %s started (pid %d): %s", name, _procs[name].pid, " ".join(cmd[1:]))
    return {"started": True, "pid": _procs[name].pid, "started_at": time.time()}


def _read(path) -> dict | None:
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def _alive(pid: int | None) -> bool:
    if not pid:
        return False
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


@router.get("/tests", dependencies=[Depends(require_dev)])
def test_results() -> dict:
    """Current run (if any) and the last completed run, exactly as written by tests/conftest.py."""
    live, last = _read(TEST_RESULTS / "live.json"), _read(TEST_RESULTS / "last_completed.json")
    current = None
    if live and live.get("status") in ("collecting", "running"):
        if _alive(live.get("pid")):
            current = live
        else:  # pytest was killed: say so rather than showing it as running forever
            live["status"], live["overall"] = "interrupted", "INTERRUPTED"
            current = live
    return {"current": current, "last_completed": last, "runner_busy": _running("tests"),
            "command": "pytest -v (webapp/backend)"}


@router.post("/tests/run", dependencies=[Depends(require_dev_post)])
def run_tests() -> dict:
    return _start("tests", TEST_COMMAND, {"CIRCRNA_TEST_SOURCE": "dashboard"}, "pytest_output.log")


@router.post("/pipeline/run", dependencies=[Depends(require_dev_post)])
def run_pipeline_verification() -> dict:
    return _start("pipeline verification", VERIFY_COMMAND, {}, "verify_pipeline_output.log")


@router.get("/artifacts/{key}", dependencies=[Depends(require_dev)])
def artifact(key: str):
    if key not in SERVABLE:  # allow-list by key; no client path ever reaches the filesystem
        raise HTTPException(404, detail={"message": "Unknown artifact."})
    path = artifact_path(key)
    if not path.is_file():
        raise HTTPException(404, detail={"message": f"Artifact missing: {ARTIFACTS[key]}"})
    media = {".md": "text/plain; charset=utf-8", ".csv": "text/plain; charset=utf-8",
             ".json": "application/json", ".png": "image/png"}[path.suffix]
    return FileResponse(path, media_type=media)


def pipeline_status() -> dict:
    report = _read(PIPELINE_REPORT)
    running = _running("pipeline verification")
    if report is None:
        return {"status": "Running" if running else "Not Run", "report": None, "running": running}
    return {"status": "Running" if running else report.get("overall"), "report": report, "running": running}
