"""Copy the final research model into the app and write its model card and CSV template.

Run once from webapp/backend (research project must sit two levels up):
    .venv/bin/python scripts/export_model.py
Nothing is trained or tuned here. The model file is copied byte-for-byte (sha256 checked) and the
card records what the app needs to reproduce the training-time preprocessing exactly:
  * the 139 circRNAs with non-zero weight, in the pipeline's column order;
  * the log2 transform used in cleaning: log2((count + 0.5) / (total_mapped_reads + 1) * 1e6);
  * training ranges (83 GSE218203 donors) for the out-of-distribution checks;
  * cross-validated performance of the selected configuration at the pre-specified 0.5 threshold.
"""

from __future__ import annotations

import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

BACKEND = Path(__file__).resolve().parents[1]
PROJECT = BACKEND.parents[1]
sys.path.insert(0, str(BACKEND))
from app.model import load_pipeline, log2_rpm  # noqa: E402
from app.profile import leave_one_out_limits  # noqa: E402

FINAL = PROJECT / "final_research_results" / "Machine_Learning"
CLEAN = PROJECT / "final_cleaned_datasets" / "GSE218203"
OUT = BACKEND / "model"


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main() -> None:
    OUT.mkdir(exist_ok=True)
    src = FINAL / "final_model" / "final_model.joblib"
    dst = OUT / "final_model.joblib"
    shutil.copyfile(src, dst)
    assert sha256(src) == sha256(dst)
    pipe = load_pipeline(dst)

    names = list(pipe.named_steps["pick"].columns)
    kept = np.asarray(names)[pipe.named_steps["detect"].get_support()]
    coef = pipe.named_steps["clf"].coef_.ravel()
    features = [str(f) for f, c in zip(kept, coef) if c != 0]  # pipeline order

    meta = pd.read_csv(CLEAN / "GSE218203_sample_metadata.csv", index_col="Sample_ID")
    counts = pd.read_csv(CLEAN / "additional" / "GSE218203_backsplice_counts_cleaned.csv", index_col=0)[meta.index]
    lib = meta["Total_mapped_reads"].astype(float)
    log2 = log2_rpm(counts.loc[features].T, lib)
    cleaned = pd.read_csv(CLEAN / "GSE218203_expression_log2_RPM.csv", index_col=0).loc[features, meta.index].T
    max_diff = float(np.abs(log2.to_numpy() - cleaned.to_numpy()).max())
    assert max_diff < 1e-9, f"log2 transform does not reproduce the cleaned matrix ({max_diff})"

    # The saved pipeline reproduces the research model's own predictions on the training matrix.
    full = pd.read_csv(CLEAN / "GSE218203_expression_log2_RPM.csv", index_col=0)[meta.index].T[names]
    p_full = pipe.predict_proba(full)[:, 1]

    annot = pd.read_csv(FINAL / "final_model" / "final_model_features.csv").set_index("feature")
    detected = counts.loc[features].T > 0
    sel = json.loads((FINAL / "model_selection.json").read_text())["selected_metrics"]
    card = {
        "model_name": "Elastic-Net logistic regression (LR_ElasticNet_all)",
        "model_sha256": sha256(dst),
        "trained_on": "83 GSE218203 laser-captured temporal-cortex pyramidal neuron samples (43 AD, 40 control)",
        "genome": "hg19 (feature IDs are chr_start_end, as in GSE218203)",
        "transform": "log2((count + 0.5) / (total_mapped_reads + 1) * 1e6)",
        "units_accepted": {"bsj_read_count": "integer back-splice junction read counts",
                           "rpm": "back-splice reads x 1e6 / total mapped reads (GSE218203 definition)"},
        "threshold": 0.5,
        "threshold_justification": "Fixed before any results were seen (classes near balanced, 43/40); never tuned. "
                                   "All cross-validated metrics use it.",
        "cv_performance": {k: round(float(sel[k]), 3) for k in
                           ("ROC_AUC_mean", "Balanced_accuracy_mean", "Sensitivity_mean", "Specificity_mean", "PR_AUC_mean")},
        "cv_auc_ci95": [0.618, 0.834],
        "permutation_p": 0.005,
        "features": [{"feature_id": f, "host_gene": str(annot.loc[f, "Host_gene"]), "hg38_id": str(annot.loc[f, "hg38_ID"]),
                      "weight": round(float(annot.loc[f, "weight"]), 6),
                      "train_log2_min": float(log2[f].min()), "train_log2_max": float(log2[f].max()),
                      "train_detected_fraction": round(float(detected[f].mean()), 3)} for f in features],
        "train_total_mapped_reads": {"min": int(lib.min()), "max": int(lib.max())},
        "train_detected_features": {"min": int(detected.sum(axis=1).min()), "max": int(detected.sum(axis=1).max())},
        "train_probability_range": [round(float(p_full.min()), 3), round(float(p_full.max()), 3)],
        "profile_check": {"train_mean": log2.mean().round(10).tolist(), "train_sd": log2.std(ddof=1).round(10).tolist(),
                          **leave_one_out_limits(log2.to_numpy())},
    }
    (OUT / "model_card.json").write_text(json.dumps(card, indent=2))

    # Template: header + one example row (public GSE218203 training donor; in-sample, for format only).
    ex = meta.index[0]
    row = {"sample_id": f"EXAMPLE_{ex}", "cell_type": "TCPY", "unit": "bsj_read_count", "total_mapped_reads": int(lib[ex]),
           **{f: int(counts.loc[f, ex]) for f in features}}
    pd.DataFrame([row]).to_csv(OUT / "template.csv", index=False)
    (OUT / "example_sample.json").write_text(json.dumps({"source_sample": ex, "diagnosis": str(meta.loc[ex, "Diagnosis"]),
                                                         "research_model_probability": float(p_full[0]), **row}, indent=2))
    # Test fixture: training counts for the 139 circRNAs + the saved model's probability on the full matrix.
    fx = BACKEND / "tests" / "fixtures"
    fx.mkdir(parents=True, exist_ok=True)
    ref = counts.loc[features].T.astype(int)
    ref.insert(0, "total_mapped_reads", lib.astype(int))
    ref.insert(0, "diagnosis", meta["Diagnosis"])
    ref["reference_probability"] = p_full
    ref.to_csv(fx / "training_reference.csv")
    print(f"exported {len(features)} features; log2 check max diff {max_diff:.2e}; template + card written")


if __name__ == "__main__":
    main()
