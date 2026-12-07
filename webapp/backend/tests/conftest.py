"""Writes live, machine-readable test results so the diagnostics page can show real pytest progress.

Every pytest run (terminal, VS Code, or the dev-only button) updates test_results/live.json after each test;
when the run ends the file is copied to test_results/last_completed.json. Nothing here changes test outcomes.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

RESULTS = Path(__file__).resolve().parents[1] / "test_results"
LIVE, LAST = RESULTS / "live.json", RESULTS / "last_completed.json"
_run: dict = {}


def _write() -> None:
    RESULTS.mkdir(exist_ok=True)
    tmp = LIVE.with_suffix(".tmp")
    tmp.write_text(json.dumps(_run, indent=1))
    os.replace(tmp, LIVE)  # atomic: readers never see a half-written file


def _totals() -> dict:
    t = {"passed": 0, "failed": 0, "skipped": 0, "errors": 0, "queued": 0, "running": 0}
    for test in _run["tests"].values():
        t[{"error": "errors"}.get(test["status"], test["status"])] += 1
    return t


def pytest_sessionstart(session) -> None:
    _run.clear()
    _run.update(status="collecting", pid=os.getpid(), started_at=time.time(), finished_at=None, exit_code=None,
                source=os.environ.get("CIRCRNA_TEST_SOURCE", "terminal"), tests={}, warnings=[], totals={})
    _write()


def pytest_collection_finish(session) -> None:
    for item in session.items:
        _run["tests"][item.nodeid] = {"name": item.name, "file": item.location[0], "status": "queued",
                                      "duration_s": None, "message": None}
    _run["status"] = "running"
    _run["totals"] = _totals()
    _write()


def pytest_runtest_logstart(nodeid, location) -> None:
    if nodeid in _run.get("tests", {}):
        _run["tests"][nodeid]["status"] = "running"
        _write()


def pytest_runtest_logreport(report) -> None:
    test = _run.get("tests", {}).get(report.nodeid)
    if test is None:
        return
    if report.when == "setup" and report.passed:
        test["duration_s"] = round(report.duration, 4)  # call time is added below
    elif report.when == "call" or not report.passed:  # a call, or a failed/skipped setup or teardown
        if report.skipped:
            test["status"] = "skipped"
            if isinstance(report.longrepr, tuple):
                test["message"] = str(report.longrepr[2])
        elif report.failed:
            test["status"] = "failed" if report.when == "call" else "error"
            crash = getattr(report.longrepr, "reprcrash", None)
            test["message"] = crash.message if crash else str(report.longrepr)[-1500:]
        else:
            test["status"] = "passed"
        test["duration_s"] = round((test["duration_s"] or 0) + report.duration, 4)
    _run["totals"] = _totals()
    _write()


def pytest_warning_recorded(warning_message, when, nodeid, location) -> None:
    if _run:
        _run["warnings"].append({"nodeid": nodeid, "category": warning_message.category.__name__,
                                 "message": str(warning_message.message)[:300]})


def pytest_sessionfinish(session, exitstatus) -> None:
    if not _run:
        return
    _run.update(status="completed", finished_at=time.time(), exit_code=int(exitstatus), totals=_totals())
    _run["overall"] = "PASSED" if int(exitstatus) == 0 else "FAILED"
    _write()
    shutil.copyfile(LIVE, LAST)
