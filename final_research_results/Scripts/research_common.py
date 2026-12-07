"""Shared paths, loaders and helpers for the research pipeline (scripts/research/01-11).

Inputs are the verified cleaned files in final_cleaned_datasets/ (read only).
Outputs go to final_research_results/.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
CLEAN = ROOT / "final_cleaned_datasets"
C218 = CLEAN / "GSE218203"
C339 = CLEAN / "GSE339279"

OUT = ROOT / "final_research_results"
BIO = OUT / "Biomarker_Discovery"
XVAL = OUT / "Cross_Dataset_Validation"
FSEL = OUT / "Feature_Selection"
ML = OUT / "Machine_Learning"
FIG = ML / "figures"
REPORTS = OUT / "Reports"
WORK = ROOT / "data" / "intermediate" / "research"

SEED = 0
CV_SEEDS = [0, 1, 2, 3, 4]  # repeats of the outer 5-fold split
OUTER_FOLDS, INNER_FOLDS = 5, 4
THRESHOLD = 0.5  # fixed in advance; classes are near balanced (43/40)

FILES = {
    "GSE218203": {"expr": C218 / "GSE218203_expression_log2_RPM.csv",
                  "counts": C218 / "additional" / "GSE218203_backsplice_counts_cleaned.csv",
                  "meta": C218 / "GSE218203_sample_metadata.csv",
                  "annot": C218 / "GSE218203_circRNA_annotations.csv"},
    "GSE339279_A": {"expr": C339 / "additional" / "GSE339279_expression_log2_FPB_original_labels.csv",
                    "counts": C339 / "additional" / "GSE339279_backsplice_counts_original_labels.csv",
                    "meta": C339 / "GSE339279_metadata_original_labels.csv",
                    "annot": C339 / "GSE339279_circRNA_annotations.csv"},
    "GSE339279_B": {"expr": C339 / "additional" / "GSE339279_expression_log2_FPB_proposed_corrected_labels.csv",
                    "counts": C339 / "additional" / "GSE339279_backsplice_counts_proposed_corrected_labels.csv",
                    "meta": C339 / "GSE339279_metadata_proposed_corrected_labels.csv",
                    "annot": C339 / "GSE339279_circRNA_annotations.csv"},
}


def ensure_dirs() -> None:
    for d in (BIO, XVAL, FSEL, ML, FIG, REPORTS, WORK, ML / "final_model", BIO / "figures", XVAL / "figures",
              FSEL / "figures"):
        d.mkdir(parents=True, exist_ok=True)


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_218() -> tuple[pd.DataFrame, pd.Series, pd.DataFrame]:
    """Samples x circRNAs log2 matrix, target (AD = 1, HC = 0) and metadata, matched by sample ID."""
    expr = pd.read_csv(FILES["GSE218203"]["expr"], index_col=0)
    meta = pd.read_csv(FILES["GSE218203"]["meta"], index_col="Sample_ID", dtype={"Batch": str})
    X = expr.T.loc[meta.index]  # match by ID, never by position
    y = meta["Diagnosis"].map({"AD": 1, "HC": 0})
    assert y.notna().all() and X.index.equals(y.index)
    return X, y.astype(int), meta


def load_339(version: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Samples x circRNAs log2 matrix and the cohort metadata for version 'A' or 'B'."""
    f = FILES[f"GSE339279_{version}"]
    expr = pd.read_csv(f["expr"], index_col=0)
    meta = pd.read_csv(f["meta"], index_col="Sample_ID", keep_default_na=False, dtype={"Sample_ID": str})
    meta.index = meta.index.astype(str)
    meta = meta[meta["Included_in_AD_vs_Control"].astype(str) == "True"]
    return expr.T.loc[meta.index], meta


def write_json(path: Path, obj) -> None:
    path.write_text(json.dumps(obj, indent=2, default=lambda o: o.item() if isinstance(o, np.generic) else str(o)))
