"""Build blinded CSV test files for the app from real public GSE218203 samples (no invented values).

Run from webapp/backend:  .venv/bin/python scripts/make_test_data.py
Read counts = published RPM x total mapped reads / 1e6 (exact whole numbers for this dataset).
Sample IDs are neutral (test_01, ...) so the diagnosis is not visible; the truth is in answer_key.csv.
The cell_type column holds each sample's real cell type, so non-TCPY samples are refused by the scope rule.

  A_training_donors.csv       10 TCPY donors (5 AD, 5 control) chosen at random. The model was TRAINED on
                              these, so results are in-sample and optimistic: a format/sanity check only.
  B_unseen_motor_neurons.csv  3 control motor-cortex pyramidal neurons (MCPY). Never used in training, but a
                              different cell type and region, and no AD samples exist for it.
  C_other_cell_types.csv      2 PBMC (blood), 2 fibroblast, 2 substantia-nigra dopamine neurons (controls).
                              Outside what the model was built for: expect warnings or refusals.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

BACKEND = Path(__file__).resolve().parents[1]
PROJECT = BACKEND.parents[1]
OUT = BACKEND.parent / "test_data"
SEED = 7


def main() -> None:
    card = json.loads((BACKEND / "model" / "model_card.json").read_text())
    feats = [f["feature_id"] for f in card["features"]]
    meta = pd.read_csv(PROJECT / "data" / "intermediate" / "GSE218203" / "sample_reconciliation_all_197.csv",
                       index_col="Sample_ID")
    rpm = pd.read_csv(PROJECT / "final_cleaned_datasets" / "GSE218203" / "additional" /
                      "GSE218203_expression_original_RPM_all197.csv", index_col=0)
    rpm = rpm.reindex(feats).fillna(0.0)  # a circRNA absent from the published table had no reads

    rng = np.random.default_rng(SEED)
    tcpy = meta[meta["Cell_Type"] == "TCPY"]
    pick = lambda df, n: list(rng.choice(df.index.to_numpy(), n, replace=False))  # noqa: E731
    sets = {
        "A_training_donors": pick(tcpy[tcpy["Diagnosis"] == "AD"], 5) + pick(tcpy[tcpy["Diagnosis"] == "HC"], 5),
        "B_unseen_motor_neurons": list(meta.index[meta["Cell_Type"] == "MCPY"]),
        "C_other_cell_types": pick(meta[meta["Cell_Type"] == "PBMC"], 2) + pick(meta[meta["Cell_Type"] == "FB"], 2)
                              + pick(meta[(meta["Cell_Type"] == "SNDA") & (meta["Diagnosis"] == "HC")], 2),
    }

    OUT.mkdir(exist_ok=True)
    key, n = [], 0
    for name, samples in sets.items():
        rows = []
        for s in sorted(samples, key=lambda _: rng.random()):  # shuffle so order reveals nothing
            n += 1
            lib = int(meta.loc[s, "Total_mapped_reads"])
            counts = rpm[s].to_numpy() * lib / 1e6
            assert np.abs(counts - np.round(counts)).max() < 0.01, f"{s}: RPM does not give whole read counts"
            tid = f"test_{n:02d}"
            rows.append({"sample_id": tid, "cell_type": meta.loc[s, "Cell_Type"], "unit": "bsj_read_count", "total_mapped_reads": lib,
                         **dict(zip(feats, np.round(counts).astype(int)))})
            key.append({"sample_id": tid, "file": f"{name}.csv", "true_diagnosis": meta.loc[s, "Diagnosis"],
                        "cell_type": meta.loc[s, "Cell_Type"], "GSM": meta.loc[s, "GSM"],
                        "donor_id": meta.loc[s, "Donor_ID"], "used_in_model_training": s in tcpy.index})
        pd.DataFrame(rows).to_csv(OUT / f"{name}.csv", index=False)
    pd.DataFrame(key).to_csv(OUT / "answer_key.csv", index=False)
    print(pd.DataFrame(key).to_string(index=False))


if __name__ == "__main__":
    main()
