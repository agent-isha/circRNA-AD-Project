"""01: verify every input before analysis (files, dimensions, IDs, labels, values, transposition).

Stops if anything differs from the verified cleaned dataset. Writes
final_research_results/Reports/input_verification.json and input_summary_table.csv.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from research_common import FILES, REPORTS, ensure_dirs, load_218, load_339, sha256, write_json

EXPECTED = {"GSE218203": (83, 43, 40), "GSE339279_A": (123, 109, 14), "GSE339279_B": (112, 101, 11)}


def check_matrix(name: str, X: pd.DataFrame, meta: pd.DataFrame, positive: str, negative: str, dx_col: str,
                 annot_ids: pd.Index) -> dict:
    expr_raw = pd.read_csv(FILES[name]["expr"], index_col=0, nrows=0)
    counts = pd.read_csv(FILES[name]["counts"], index_col=0)
    problems = []
    if list(expr_raw.columns.astype(str)) != list(meta.index):
        problems.append("expression columns differ from metadata cohort rows (order or IDs)")
    if X.index.duplicated().any() or X.columns.duplicated().any():
        problems.append("duplicate sample or feature IDs")
    if X.isna().any().any() or not all(np.issubdtype(t, np.number) for t in X.dtypes):
        problems.append("missing or non-numeric expression values")
    if X.shape[0] != len(meta) or X.shape[1] != counts.shape[0]:
        problems.append("transposed matrix has unexpected shape")
    if set(meta.columns) & set(X.columns):
        problems.append("metadata column names present among features")
    if not X.columns.isin(annot_ids).all():
        problems.append("features missing from annotation")
    dx = meta[dx_col]
    n, n_ad, n_hc = len(meta), int((dx == positive).sum()), int((dx == negative).sum())
    if (n, n_ad, n_hc) != EXPECTED[name]:
        problems.append(f"class counts {n, n_ad, n_hc} != expected {EXPECTED[name]}")
    return {"samples": n, "AD": n_ad, "HC_or_Control": n_hc, "circRNA_features": X.shape[1],
            "orientation": "rows = samples, columns = circRNAs", "problems": problems,
            "sha256_expr": sha256(FILES[name]["expr"]), "sha256_meta": sha256(FILES[name]["meta"])}


def main() -> None:
    ensure_dirs()
    missing = [str(p) for f in FILES.values() for p in f.values() if not p.exists()]
    if missing:
        raise SystemExit(f"Missing inputs: {missing}")
    res = {}
    X, y, meta = load_218()
    ann = pd.read_csv(FILES["GSE218203"]["annot"], usecols=["Original_ID"])["Original_ID"]
    res["GSE218203"] = check_matrix("GSE218203", X, meta, "AD", "HC", "Diagnosis", pd.Index(ann))
    res["GSE218203"]["target_mapping"] = {"AD": 1, "HC": 0, "counts": y.value_counts().to_dict()}
    res["GSE218203"]["one_sample_per_donor"] = bool(meta["Donor_ID"].is_unique)
    ann339 = pd.Index(pd.read_csv(FILES["GSE339279_A"]["annot"], usecols=["Original_ID"])["Original_ID"])
    for v in ("A", "B"):
        X3, m3 = load_339(v)
        res[f"GSE339279_{v}"] = check_matrix(f"GSE339279_{v}", X3, m3, "AD", "Control", "Diagnosis_group", ann339)
        res[f"GSE339279_{v}"]["one_sample_per_donor"] = bool(m3["Donor_ID"].is_unique)
    table = pd.DataFrame([{"Dataset": k, "Samples": r["samples"], "AD": r["AD"], "HC": r["HC_or_Control"],
                           "circRNA features": r["circRNA_features"], "Problems": "; ".join(r["problems"]) or "none"}
                          for k, r in res.items()])
    table.to_csv(REPORTS / "input_summary_table.csv", index=False)
    write_json(REPORTS / "input_verification.json", res)
    print(table.to_string(index=False))
    if any(r["problems"] for r in res.values()):
        raise SystemExit("Input verification failed")


if __name__ == "__main__":
    main()
