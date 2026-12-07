"""01: inventory the project and verify that every raw input exists, opens, and is unchanged.

Writes final_cleaned_datasets/Reports/dataset_inventory.csv (one row per data/annotation/metadata file).
Stops with an error if a required raw file is missing, unreadable, or its checksum changed.
"""

from __future__ import annotations

import gzip
import json

import openpyxl
import pandas as pd

from final_common import (ANNOT, META, RAW_218, RAW_339, RECORDED_SHA256, RECORDED_SHA256_PREFIX, REPORTS, ROOT,
                          ensure_dirs, sha256)

REQUIRED = {
    "GSE339279": ["GSE339279_totalRiboM_circrnaFPB_128samples.csv", "GSE339279_series_matrix.txt"],
    "GSE218203": ["GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz",
                  "GSE218203_series_matrix.txt.gz", "41467_2023_40348_MOESM4_ESM.xlsx"],
}


def open_check(path) -> str:
    """Open the file the way later scripts do and report its shape or contents."""
    name = path.name
    try:
        if name.endswith(".xlsx"):
            wb = openpyxl.load_workbook(path, read_only=True)
            return f"xlsx, {len(wb.sheetnames)} sheets"
        if name.endswith(".tab.gz"):
            df = pd.read_csv(path, sep="\t", index_col=0)
            return f"{df.shape[0]} rows x {df.shape[1]} columns"
        if name.endswith((".csv", ".csv.gz")):
            df = pd.read_csv(path, nrows=None, low_memory=False)
            return f"{df.shape[0]} rows x {df.shape[1]} columns"
        if name.endswith(".tsv"):
            df = pd.read_csv(path, sep="\t")
            return f"{df.shape[0]} rows x {df.shape[1]} columns"
        if name.endswith(".gz"):
            with gzip.open(path, "rt", errors="replace") as fh:
                n = sum(1 for _ in fh)
            return f"gzip text, {n} lines"
        if name.endswith((".txt", ".md", ".json", ".xml")):
            return f"text, {len(path.read_text(errors='replace').splitlines())} lines"
        return "not opened (binary/other)"
    except Exception as e:  # report, don't hide
        return f"ERROR: {e}"


def main() -> None:
    ensure_dirs()
    rows = []
    for folder, role in [(RAW_339, "raw (read-only)"), (RAW_218, "raw (read-only)"), (META, "metadata"),
                         (ANNOT, "annotation")]:
        for p in sorted(folder.rglob("*")):
            if not p.is_file() or "sex_markers" in p.parts:
                continue
            digest = sha256(p)
            recorded = RECORDED_SHA256.get(p.name) or RECORDED_SHA256_PREFIX.get(p.name, "")
            rows.append({
                "dataset": "GSE339279" if "GSE339279" in str(p) else "GSE218203" if "GSE218203" in str(p) else "shared",
                "role": role, "path": str(p.relative_to(ROOT)), "bytes": p.stat().st_size,
                "opens": open_check(p), "sha256": digest,
                "checksum_vs_recorded": ("no record" if not recorded else
                                         "match" if digest.startswith(recorded) else "CHANGED"),
            })
    inv = pd.DataFrame(rows)
    sex_markers = sorted((ANNOT / "sex_markers").glob("*.txt"))
    inv = pd.concat([inv, pd.DataFrame([{"dataset": "GSE339279", "role": "annotation",
                                         "path": "data/annotation/sex_markers/ (15 gene sequences)",
                                         "bytes": sum(p.stat().st_size for p in sex_markers),
                                         "opens": f"{len(sex_markers)} text files", "sha256": "",
                                         "checksum_vs_recorded": "no record"}])], ignore_index=True)
    inv.to_csv(REPORTS / "dataset_inventory.csv", index=False)

    problems = []
    for ds, files in REQUIRED.items():
        for f in files:
            hit = inv[inv["path"].str.endswith(f)]
            if hit.empty:
                problems.append(f"{ds}: missing {f}")
            elif hit["opens"].iloc[0].startswith("ERROR"):
                problems.append(f"{ds}: cannot open {f}: {hit['opens'].iloc[0]}")
    changed = inv[inv["checksum_vs_recorded"] == "CHANGED"]["path"].tolist()
    problems += [f"checksum changed: {p}" for p in changed]
    summary = {"files": len(inv), "required_raw_files_ok": not problems, "problems": problems,
               "raw_files_without_recorded_checksum": inv[(inv["role"] == "raw (read-only)")
                                                          & (inv["checksum_vs_recorded"] == "no record")]["path"].tolist()}
    (REPORTS / "inventory_summary.json").write_text(json.dumps(summary, indent=2))
    print(inv[["role", "path", "opens", "checksum_vs_recorded"]].to_string(index=False))
    print(json.dumps(summary, indent=2))
    if problems:
        raise SystemExit("Inventory failed: " + "; ".join(problems))


if __name__ == "__main__":
    main()
