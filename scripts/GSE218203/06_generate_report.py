"""Step 6: collect the facts the preprocessing report relies on (no new processing).

Writes:
  results/quality_control/GSE218203/06_report_facts.json   key numbers from steps 1-5
  results/quality_control/GSE218203/06_file_inventory.csv  every generated file with shape and SHA-256
The narrative report (reports/GSE218203_preprocessing_report.md) cites these numbers.
"""

from __future__ import annotations

import hashlib
import json

import pandas as pd

from common import INTER, PROCESSED, QC, RAW, ROOT


def sha256(path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def shape_of(path) -> str:
    if path.suffix != ".csv":
        return ""
    df = pd.read_csv(path, nrows=None, low_memory=False)
    return f"{df.shape[0]} rows x {df.shape[1]} columns"


def main() -> None:
    rows = []
    for folder, role in [(RAW, "raw (read-only)"), (PROCESSED, "processed"), (INTER, "intermediate")]:
        for p in sorted(folder.glob("*")):
            if p.is_file() and not p.name.startswith("log_"):
                rows.append({"role": role, "path": str(p.relative_to(ROOT)), "bytes": p.stat().st_size,
                             "shape": shape_of(p), "sha256": sha256(p)})
    inv = pd.DataFrame(rows)
    inv.to_csv(QC / "06_file_inventory.csv", index=False)

    facts = {
        "inspection": json.loads((QC / "01_inspection" / "inspection_summary.json").read_text()),
        "reconciliation": json.loads((QC / "02_reconciliation" / "reconciliation_checks.json").read_text()),
        "annotation": json.loads((QC / "03_annotation" / "build_and_convention_test.json").read_text()),
        "qc": json.loads((QC / "04_qc" / "qc_summary.json").read_text()),
        "cleaning": json.loads((QC / "05_cleaning_summary.json").read_text()),
    }
    facts["inspection"]["matrix"].pop("ids_not_matching", None)
    (QC / "06_report_facts.json").write_text(json.dumps(facts, indent=2, default=str))
    print(inv[["role", "path", "shape"]].to_string(index=False))


if __name__ == "__main__":
    main()
