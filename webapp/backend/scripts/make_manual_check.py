"""Build a blinded 20-donor CSV for checking the app by hand, plus an answer key.

Run from webapp/backend:  .venv/bin/python scripts/make_manual_check.py
Real GSE218203 temporal-cortex neuron (TCPY) donors, 10 AD and 10 control, none of them in
A_training_donors.csv. Read counts = published RPM x total mapped reads / 1e6 (exact).

The answer key gives, per donor:
  * true_diagnosis;
  * app_probability_expected: what the app should show. The final model was trained on all 83 donors,
    so this is IN-SAMPLE and much more confident than the model really is;
  * cv_probability: the honest estimate, the cross-validated out-of-fold probability for the same
    model (mean of 5 repeats), from a model that never saw that donor.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

BACKEND = Path(__file__).resolve().parents[1]
PROJECT = BACKEND.parents[1]
OUT = BACKEND.parent / "test_data"
SEED = 11


def main() -> None:
    card = json.loads((BACKEND / "model" / "model_card.json").read_text())
    feats = [f["feature_id"] for f in card["features"]]
    ref = pd.read_csv(BACKEND / "tests" / "fixtures" / "training_reference.csv", index_col=0)
    meta = pd.read_csv(PROJECT / "data" / "intermediate" / "GSE218203" / "sample_reconciliation_all_197.csv",
                       index_col="Sample_ID")
    used = set(pd.read_csv(OUT / "answer_key.csv")["GSM"])
    pool = ref[~ref.index.map(lambda s: meta.loc[s, "GSM"]).isin(used)]

    rng = np.random.default_rng(SEED)
    pick = [s for dx in ("AD", "HC") for s in rng.choice(pool.index[pool["diagnosis"] == dx].to_numpy(), 10, replace=False)]
    pick = list(rng.permutation(pick))  # shuffle so order reveals nothing

    oof = pd.read_csv(PROJECT / "final_research_results" / "Machine_Learning" / "out_of_fold_predictions.csv")
    cv = oof[oof["config"] == "LR_ElasticNet_all"].groupby("Sample_ID")["score"].mean()

    rows, key = [], []
    for n, s in enumerate(pick, start=1):
        tid = f"check_{n:02d}"
        rows.append({"sample_id": tid, "cell_type": "TCPY", "unit": "bsj_read_count",
                     "total_mapped_reads": int(ref.loc[s, "total_mapped_reads"]),
                     **{f: int(ref.loc[s, f]) for f in feats}})
        p_app, p_cv = float(ref.loc[s, "reference_probability"]), float(cv[s])
        key.append({"sample_id": tid, "true_diagnosis": ref.loc[s, "diagnosis"], "GSM": meta.loc[s, "GSM"],
                    "donor_id": meta.loc[s, "Donor_ID"],
                    "app_probability_expected": round(p_app, 3),
                    "app_class_expected": "AD-class" if p_app > 0.5 else "Control-class",
                    "cv_probability": round(p_cv, 3), "cv_class": "AD-class" if p_cv > 0.5 else "Control-class"})
    pd.DataFrame(rows).to_csv(OUT / "manual_check_20_donors.csv", index=False)
    k = pd.DataFrame(key)
    k.to_csv(OUT / "manual_check_answer_key.csv", index=False)
    print(k.to_string(index=False))
    truth = k["true_diagnosis"].map({"AD": "AD-class", "HC": "Control-class"})
    print("app correct:", (k["app_class_expected"] == truth).sum(), "/ 20;  cross-validated correct:",
          (k["cv_class"] == truth).sum(), "/ 20")


if __name__ == "__main__":
    main()
