"""Step 1: inspect the three raw GSE218203 files without changing anything.

Outputs (results/quality_control/GSE218203/01_inspection/):
  inspection_summary.json   dimensions, IDs, missingness, duplicates, value checks
  s1_field_dictionary.csv   every Sheet S1 column with fill rate and example values
  rpm_definition_check.csv  per-sample test that RPM = BSJ reads x 1e6 / total mapped reads
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from common import (ID_PATTERN, MAPPED_READS_COL, MATRIX_FILE, QC, S1_SHEET, SERIES_FILE, SUPP_FILE,
                    ensure_dirs, load_matrix, load_s1, load_series_samples, write_log)

OUT = QC / "01_inspection"


def matrix_summary(m: pd.DataFrame) -> dict:
    values = m.to_numpy(dtype=float)
    ids = m.index.to_series()
    parsed = ids.str.match(ID_PATTERN)
    return {
        "file": MATRIX_FILE.name,
        "rows_circRNAs": int(m.shape[0]),
        "columns_samples": int(m.shape[1]),
        "first_column_header": m.index.name if m.index.name != "Original_ID" else "transcript",
        "dtypes": sorted({str(t) for t in m.dtypes}),
        "missing_values": int(np.isnan(values).sum()),
        "negative_values": int((values < 0).sum()),
        "zero_fraction": round(float((values == 0).mean()), 4),
        "duplicate_row_ids": int(ids.duplicated().sum()),
        "duplicate_column_ids": int(m.columns.duplicated().sum()),
        "identical_duplicate_columns": int(m.T.duplicated().sum()),
        "ids_matching_chr_start_end": int(parsed.sum()),
        "ids_not_matching": ids[~parsed].tolist()[:20],
        "value_max": float(values.max()),
        "nonzero_value_quantiles": {q: float(np.quantile(values[values > 0], q)) for q in (0.01, 0.5, 0.99)},
    }


def rpm_definition_check(m: pd.DataFrame, s1: pd.DataFrame) -> pd.DataFrame:
    """If RPM = reads*1e6/mapped, the smallest nonzero value equals 1e6/mapped (one read)
    and every value is an integer multiple of it."""
    mapped = pd.to_numeric(s1.set_index("SOURCE_SAMPLE_ID")[MAPPED_READS_COL]).reindex(m.columns)
    unit = m.where(m > 0).min()
    implied_reads = m / unit
    nz = m > 0
    off_integer = (implied_reads - implied_reads.round()).abs().where(nz)
    return pd.DataFrame({
        "min_nonzero_RPM": unit,
        "total_mapped_reads": mapped,
        "min_nonzero_RPM_x_mapped_over_1e6": unit * mapped / 1e6,
        "fraction_values_integer_multiples": (off_integer < 1e-3).sum() / nz.sum(),
        "max_deviation_from_integer": off_integer.max(),
        "implied_total_bsj_reads": (m * mapped / 1e6).sum(),
    })


def s1_dictionary(s1: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for col in s1.columns:
        v = s1[col].astype(str).str.strip()
        empty = v.isin(["", "nan", "None"])
        rows.append({"column": col, "n_rows": len(v), "n_empty": int(empty.sum()),
                     "n_text_NA": int((v == "NA").sum()), "n_unique": int(v[~empty].nunique()),
                     "examples": "; ".join(v[~empty].unique()[:6])})
    return pd.DataFrame(rows)


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    m = load_matrix()
    s1 = load_s1()
    geo = load_series_samples()

    rpm = rpm_definition_check(m, s1)
    rpm.index.name = "SOURCE_SAMPLE_ID"
    rpm.to_csv(OUT / "rpm_definition_check.csv")
    dictionary = s1_dictionary(s1)
    dictionary.to_csv(OUT / "s1_field_dictionary.csv", index=False)

    summary = {
        "matrix": matrix_summary(m),
        "rpm_definition": {
            "samples_tested": int(len(rpm)),
            "samples_with_min_value_equal_to_one_read": int(np.isclose(rpm["min_nonzero_RPM_x_mapped_over_1e6"], 1.0, atol=1e-3).sum()),
            "samples_all_values_integer_multiples": int((rpm["fraction_values_integer_multiples"] > 0.9999).sum()),
            "max_deviation_from_integer_overall": float(rpm["max_deviation_from_integer"].max()),
            "conclusion": "RPM = back-spliced reads x 1e6 / total_mapped_reads (S1); integer BSJ counts are recoverable"
                          if np.isclose(rpm["min_nonzero_RPM_x_mapped_over_1e6"], 1.0, atol=1e-3).all() else "not confirmed",
        },
        "series_matrix": {
            "file": SERIES_FILE.name,
            "n_samples": int(len(geo)),
            "fields": sorted(geo.columns),
            "characteristics": {c: geo[c].value_counts().head(8).to_dict() for c in geo.columns
                                if c.startswith("geo_") and geo[c].nunique() <= 12},
        },
        "supplementary_s1": {
            "file": SUPP_FILE.name,
            "sheet": S1_SHEET,
            "n_rows": int(len(s1)),
            "columns": list(s1.columns),
            "duplicate_SOURCE_SAMPLE_ID": int(s1["SOURCE_SAMPLE_ID"].duplicated().sum()),
            "fields_requested_but_absent": [f for f in ["race/ethnicity", "APOE", "CERAD", "cause of death", "brain bank"]
                                            if not any(f.split("/")[0].lower() in c.lower() for c in s1.columns)],
        },
    }
    (OUT / "inspection_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    write_log("01_inspect_files", [{
        "step": "inspect", "operation": "read raw files; no changes", "input": "3 raw files",
        "output": str(OUT.relative_to(QC.parents[1])), "samples_before": m.shape[1], "samples_after": m.shape[1],
        "features_before": m.shape[0], "features_after": m.shape[0],
        "details": summary["rpm_definition"]["conclusion"]}])
    print(json.dumps({k: summary[k] for k in ("matrix", "rpm_definition")}, indent=2, default=str))
    print(dictionary.to_string())


if __name__ == "__main__":
    main()
