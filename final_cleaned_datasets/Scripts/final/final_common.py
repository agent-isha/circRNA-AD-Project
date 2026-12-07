"""Shared paths and helpers for the final cleaning package (scripts 01-08).

Raw files are only read. Every output goes to final_cleaned_datasets/ (or data/intermediate/).
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW_339 = ROOT / "data" / "raw" / "GSE339279"
RAW_218 = ROOT / "data" / "raw" / "GSE218203"
META = ROOT / "data" / "metadata"
ANNOT = ROOT / "data" / "annotation"
INTER = ROOT / "data" / "intermediate"
PROCESSED_218 = ROOT / "data" / "processed" / "GSE218203"
QC_STAGE4 = ROOT / "results" / "quality_control" / "stage4_cleaning"

FINAL = ROOT / "final_cleaned_datasets"
OUT_339 = FINAL / "GSE339279"
OUT_218 = FINAL / "GSE218203"
REPORTS = FINAL / "Reports"
SCRIPTS_OUT = FINAL / "Scripts"
ZIP_PATH = ROOT / "final_cleaned_datasets.zip"

FPB_FILE_339 = RAW_339 / "GSE339279_totalRiboM_circrnaFPB_128samples.csv"
LABELS_339 = META / "GSE339279_labels_corrected_142_total_RNA.csv"
ANNOT_339 = ANNOT / "circRNA_annotation_5296.csv"
APPROVED_FEATURE_EXCLUSIONS_339 = QC_STAGE4 / "excluded_features_report_qc.csv"

AD_SUBTYPES = {"AD", "AD_VaD", "AD_LBD"}
ROBUST_Z_CUT = 3.5
SEED = 0
LOG_COLUMNS = ["Object_ID", "Dataset", "Operation", "Reason", "Original_Value", "Final_Value"]

# Raw-file checksums recorded when the files were first downloaded (see each MANIFEST.md).
RECORDED_SHA256 = {
    "GSE339279_series_matrix.txt": "40413d5a639afef92e4236f4206beefeb3e58e0cbcd3232d2bf3ea2bdc4e08f7",
    "GSE339279_totalRiboM_circrnaFPB_128samples.csv": "91dc0ffe0f9f38bfe3e50c04bb8f432d539f7ea7e0dd5ac69c9c5cab6e7eb923",
}
RECORDED_SHA256_PREFIX = {  # GSE218203 MANIFEST lists full hashes; the first 8 hex digits are enough to compare
    "GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz": "542392d9",
    "GSE218203_series_matrix.txt.gz": "db7e04a0",
    "41467_2023_40348_MOESM4_ESM.xlsx": "82afcffd",
}


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def ensure_dirs() -> None:
    for d in (OUT_339, OUT_218, REPORTS, SCRIPTS_OUT, OUT_339 / "additional", OUT_218 / "additional",
              OUT_339 / "qc_figures_and_tables", OUT_218 / "qc_figures_and_tables"):
        d.mkdir(parents=True, exist_ok=True)


def log_rows(object_ids, dataset: str, operation: str, reason: str, original, final) -> pd.DataFrame:
    """Cleaning-log rows in the required format; scalar or per-object values are both accepted."""
    ids = list(object_ids)
    n = len(ids)
    expand = lambda v: list(v) if isinstance(v, (list, tuple, pd.Series, np.ndarray)) else [v] * n
    return pd.DataFrame({"Object_ID": ids, "Dataset": dataset, "Operation": operation, "Reason": reason,
                         "Original_Value": expand(original), "Final_Value": expand(final)})[LOG_COLUMNS]


def robust_z(x: pd.Series) -> pd.Series:
    mad = (x - x.median()).abs().median() * 1.4826
    return (x - x.median()) / mad if mad > 0 else x * 0.0


def diagnosis_group(status: str) -> str:
    """AD subtypes pooled as AD; Control kept; anything else returned unchanged for exclusion."""
    if status in AD_SUBTYPES:
        return "AD"
    return "Control" if status == "Control" else status


# GSE339279 IDs: chrom:start-end:strand:transcript (transcript may carry a _N multi-locus suffix)
ID_339 = re.compile(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+):(?P<strand>[+-]):(?P<tx>.+)$")


def load_fpb_339() -> pd.DataFrame:
    """GSE339279 total-RNA circRNA FPB matrix exactly as published (circRNAs x libraries)."""
    df = pd.read_csv(FPB_FILE_339, index_col=0)
    df.columns = df.columns.astype(str)
    df.index.name = "circRNA_id"
    return df


def recover_counts(values: pd.DataFrame) -> tuple[pd.DataFrame, pd.Series, float]:
    """Integer back-splice counts from a depth-normalised matrix: value / smallest nonzero value per sample.

    Valid only if every value is a whole-number multiple of the sample's smallest nonzero value
    (checked; the largest deviation from an integer is returned so callers can assert on it).
    """
    unit = values.where(values > 0).min()
    ratio = values / unit
    counts = ratio.round()
    max_dev = float((ratio - counts).abs().max().max())
    return counts.astype(int), unit, max_dev
