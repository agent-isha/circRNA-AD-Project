"""Shared paths and readers for the GSE218203 preprocessing scripts.

Raw files are only ever read, never written. Every script writes to its own outputs.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw" / "GSE218203"
INTER = ROOT / "data" / "intermediate" / "GSE218203"
PROCESSED = ROOT / "data" / "processed" / "GSE218203"
QC = ROOT / "results" / "quality_control" / "GSE218203"
ANNOTATION = ROOT / "data" / "annotation"

MATRIX_FILE = RAW / "GSE218203_Merge_circexplorer_BC197.filtered.enriched.normRPM.tab.gz"
SERIES_FILE = RAW / "GSE218203_series_matrix.txt.gz"
SUPP_FILE = RAW / "41467_2023_40348_MOESM4_ESM.xlsx"
S1_SHEET = "S1. RNA sequencing summary"
GTF_FILE = ANNOTATION / "Homo_sapiens.GRCh38.108.gtf.gz"
REFSEQ_FILE = ANNOTATION / "ncbiRefSeq.txt.gz"  # UCSC hg38
REFSEQ_HG19_FILE = ANNOTATION / "hg19" / "ncbiRefSeq.txt.gz"  # UCSC hg19, added to test the matrix's genome build

CELL_TYPE_FOR_AD_COMPARISON = "TCPY"
MAPPED_READS_COL = "total_mapped_reads (-CF -x100)"
SEED = 0


def ensure_dirs() -> None:
    for d in (INTER, PROCESSED, QC):
        d.mkdir(parents=True, exist_ok=True)


def load_matrix() -> pd.DataFrame:
    """circRNA x sample RPM matrix exactly as published (rows = circRNAs, columns = samples)."""
    df = pd.read_csv(MATRIX_FILE, sep="\t", index_col=0)
    df.index.name = "Original_ID"
    return df


def load_s1() -> pd.DataFrame:
    """Supplementary Data S1 with whitespace in column names collapsed. 'NA' strings kept as text."""
    s1 = pd.read_excel(SUPP_FILE, sheet_name=S1_SHEET, keep_default_na=False, na_values=[])
    s1.columns = [" ".join(str(c).split()) for c in s1.columns]
    return s1


def load_series_samples() -> pd.DataFrame:
    """One row per GSM from the GEO series matrix; characteristics split into named columns."""
    fields: dict[str, list[list[str]]] = {}
    with gzip.open(SERIES_FILE, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("!Sample_"):
                continue
            parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
            fields.setdefault(parts[0][len("!Sample_"):], []).append(parts[1:])
    columns: dict[str, list[str]] = {}
    for name, rows in fields.items():
        for i, values in enumerate(rows):
            if name == "characteristics_ch1":
                key = values[0].split(": ", 1)[0].strip().lower().replace(" ", "_")
                columns["geo_" + key] = [v.split(": ", 1)[1] if ": " in v else v for v in values]
            else:
                columns[name if i == 0 else f"{name}_{i + 1}"] = values
    return pd.DataFrame(columns)


def write_log(script: str, entries: list[dict]) -> None:
    """Each script writes its own log part; 05_clean_expression.py merges them."""
    pd.DataFrame(entries).assign(script=script).to_csv(INTER / f"log_{script}.csv", index=False)


ID_PATTERN = re.compile(r"^(?P<chrom>chr[^_]+)_(?P<start>\d+)_(?P<end>\d+)$")
