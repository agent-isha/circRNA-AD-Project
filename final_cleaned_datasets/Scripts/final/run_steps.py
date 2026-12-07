"""Run earlier, already-verified pipeline step scripts in their own folder (used by 04, 05 and 06)."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from final_common import ROOT

GSE218203_STEPS = ROOT / "scripts" / "GSE218203"


def run(script: str, folder: Path = GSE218203_STEPS) -> None:
    print(f"--- running {folder.name}/{script}", flush=True)
    subprocess.run([sys.executable, script], cwd=folder, check=True, stdout=subprocess.DEVNULL)
