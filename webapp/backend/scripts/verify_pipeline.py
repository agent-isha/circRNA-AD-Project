"""Verify that the app's frozen model and inference preprocessing match the finalized research pipeline.

    .venv/bin/python scripts/verify_pipeline.py              # full check (research data + model + inference)
    .venv/bin/python scripts/verify_pipeline.py --model-only # app model artifacts + inference smoke test only

Read-only: no model is trained, tuned or changed, and no research file is modified. Each stage verifies
contents (checksums, shapes, labels, feature identity/order, numerical agreement), not just file existence.
Writes a machine-readable report to verification/pipeline_report.json (or model_report.json with --model-only)
and exits 1 if any stage fails.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import json
import sys
import time
import traceback
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

BACKEND = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(BACKEND))
from app.model import MODEL_DIR, load_model, log2_rpm  # noqa: E402
from app.paths import ARTIFACTS, MODEL_REPORT, PIPELINE_REPORT, PROJECT, artifact_path  # noqa: E402

warnings.filterwarnings("ignore", message="X has feature names")
SELECTED = "LR_ElasticNet_all"
STAGES = [
    ("dataset_availability", "Dataset availability"),
    ("dataset_validation", "Dataset validation"),
    ("preprocessing_artifacts", "Preprocessing artifacts"),
    ("feature_selection_artifacts", "Feature selection artifacts"),
    ("model_artifact", "Model artifact availability"),
    ("model_loading", "Model loading"),
    ("inference_readiness", "Inference readiness"),
    ("evaluation_reports", "Evaluation report availability"),
]
MODEL_ONLY = {"model_artifact", "model_loading", "inference_readiness"}


class MissingArtifact(Exception):
    pass


def need(key: str) -> Path:
    path = artifact_path(key)
    if not path.is_file():
        raise MissingArtifact(f"missing: {ARTIFACTS[key]}")
    return path


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise AssertionError(msg)


class Verifier:
    def __init__(self, model_only: bool) -> None:
        self.model_only = model_only
        self.out = MODEL_REPORT if model_only else PIPELINE_REPORT
        self.ctx: dict = {}
        self.report = {"kind": "model-only" if model_only else "full", "started_at": time.time(), "finished_at": None,
                       "overall": "Running", "project_root": "circRNA_AD_Project",
                       "stages": [{"key": k, "name": n, "status": "Not Run", "artifacts": [], "details": [],
                                   "warnings": [], "error": None, "checked_at": None, "duration_s": None}
                                  for k, n in STAGES if not model_only or k in MODEL_ONLY],
                       "summary": {}}

    def save(self) -> None:
        self.out.parent.mkdir(exist_ok=True)
        tmp = self.out.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.report, indent=1, default=float))
        tmp.replace(self.out)

    def run(self) -> int:
        self.save()
        for stage in self.report["stages"]:
            stage["status"] = "Running"
            self.save()
            t0 = time.time()
            try:
                getattr(self, stage["key"])(stage)
                stage["status"] = "Completed"
            except MissingArtifact as e:
                stage["status"], stage["error"] = "Missing Artifact", str(e)
            except Exception as e:  # noqa: BLE001 - every failure is recorded with its reason
                stage["status"], stage["error"] = "Failed", f"{type(e).__name__}: {e}"
                stage["traceback_tail"] = traceback.format_exc().splitlines()[-3:]
            stage["checked_at"], stage["duration_s"] = time.time(), round(time.time() - t0, 2)
            mark = {"Completed": "OK  ", "Failed": "FAIL", "Missing Artifact": "MISS"}[stage["status"]]
            print(f"[{mark}] {stage['name']}" + (f" -- {stage['error']}" if stage["error"] else ""))
            for d in stage["details"]:
                print(f"         {d}")
            for w in stage["warnings"]:
                print(f"         warning: {w}")
            self.save()
        bad = [s for s in self.report["stages"] if s["status"] != "Completed"]
        self.report["overall"] = "Completed" if not bad else (
            "Missing Artifact" if all(s["status"] == "Missing Artifact" for s in bad) else "Failed")
        self.report["finished_at"] = time.time()
        self.save()
        shown = self.out.relative_to(PROJECT) if self.out.is_relative_to(PROJECT) else self.out
        print(f"\nOverall: {self.report['overall']}  (report: {shown})")
        return 0 if not bad else 1

    # --- stages --------------------------------------------------------------------------------------------

    def dataset_availability(self, st: dict) -> None:
        manifest = need("clean_manifest")
        rows = {r["file"]: r for r in csv.DictReader(manifest.open())}
        for key in ("clean_metadata", "clean_log2_matrix", "clean_counts"):
            path = need(key)
            rel = ARTIFACTS[key].split("final_cleaned_datasets/")[1]
            check(rel in rows, f"{rel} is not listed in MANIFEST.csv")
            check(sha256(path) == rows[rel]["sha256"], f"{rel} sha256 differs from MANIFEST.csv (file changed)")
            st["artifacts"].append(ARTIFACTS[key])
            st["details"].append(f"{rel}: sha256 matches MANIFEST.csv")

    def dataset_validation(self, st: dict) -> None:
        meta = pd.read_csv(need("clean_metadata"), index_col="Sample_ID")
        log2 = pd.read_csv(need("clean_log2_matrix"), index_col=0)
        st["artifacts"] += [ARTIFACTS["clean_metadata"], ARTIFACTS["clean_log2_matrix"], ARTIFACTS["data_validation"]]
        check(meta.index.is_unique and len(meta) == 83, f"expected 83 unique samples, found {len(meta)}")
        check(set(meta["Cell_Type"]) == {"TCPY"}, f"cell types {sorted(set(meta['Cell_Type']))}, expected TCPY only")
        dx = meta["Diagnosis"].value_counts().to_dict()
        check(dx == {"AD": 43, "HC": 40}, f"diagnosis counts {dx}, expected AD 43 / HC 40")
        check(meta["Donor_ID"].is_unique, "a donor appears more than once")
        check(log2.shape == (8381, 83), f"log2 matrix shape {log2.shape}, expected (8381, 83)")
        check(list(log2.columns) == list(meta.index), "matrix columns are not the metadata samples in the same order")
        check(np.isfinite(log2.to_numpy()).all(), "log2 matrix has missing or non-finite values")
        check(meta["Total_mapped_reads"].gt(0).all(), "non-positive Total_mapped_reads")
        val = json.loads(need("data_validation").read_text())
        check(val.get("passed") is True, "final_cleaned_datasets validation_results.json reports failures")
        self.ctx.update(meta=meta, log2=log2)
        st["details"] += [f"83 TCPY samples, AD 43 / HC 40, one sample per donor",
                          f"log2 matrix 8,381 circRNAs x 83 samples, no missing values",
                          "cleaning validation_results.json: passed"]

    def preprocessing_artifacts(self, st: dict) -> None:
        meta, log2 = self.ctx["meta"], self.ctx["log2"]
        counts = pd.read_csv(need("clean_counts"), index_col=0)
        st["artifacts"].append(ARTIFACTS["clean_counts"])
        check(list(counts.index) == list(log2.index), "count matrix rows differ from the log2 matrix rows")
        counts = counts[meta.index]
        check(np.allclose(counts, np.round(counts)) and (counts.to_numpy() >= 0).all(), "counts are not whole numbers >= 0")
        recomputed = log2_rpm(counts.T, meta["Total_mapped_reads"].astype(float)).T
        diff = float(np.abs(recomputed.to_numpy() - log2.to_numpy()).max())
        check(diff < 1e-9, f"app transform does not reproduce the cleaned log2 matrix (max diff {diff:.2e})")
        self.ctx["counts"] = counts
        st["details"] += ["transform log2((count + 0.5) / (total_mapped_reads + 1) * 1e6)",
                          f"app transform reproduces all 8,381 x 83 training values (max abs diff {diff:.1e})",
                          "zeros: 0 reads -> log2(0.5 / (library + 1) * 1e6); no imputation, no batch correction"]

    def feature_selection_artifacts(self, st: dict) -> None:
        sel = json.loads(need("model_selection").read_text())
        meta_json = json.loads(need("final_model_metadata").read_text())
        feats = pd.read_csv(need("final_model_features"))
        st["artifacts"] += [ARTIFACTS["model_selection"], ARTIFACTS["final_model_metadata"], ARTIFACTS["final_model_features"]]
        check(sel["selected"] == SELECTED == meta_json["selected_configuration"],
              f"selected configuration {sel['selected']} / {meta_json['selected_configuration']}, expected {SELECTED}")
        card = json.loads((MODEL_DIR / "model_card.json").read_text())
        card_feats = [f["feature_id"] for f in card["features"]]
        check(len(feats) == meta_json["n_features_used"] == len(card_feats) == 139,
              f"feature counts disagree: features.csv {len(feats)}, metadata {meta_json['n_features_used']}, card {len(card_feats)}")
        check(set(feats["feature"]) == set(card_feats), "final_model_features.csv and the app model card list different circRNAs")
        w_card = {f["feature_id"]: f["weight"] for f in card["features"]}
        w_diff = max(abs(w_card[f] - w) for f, w in zip(feats["feature"], feats["weight"]))
        check(w_diff < 1e-5, f"weights differ between research features file and model card ({w_diff:.2e})")
        hp = meta_json["tuned_hyperparameters_full_data"]
        st["details"] += [f"selected configuration {SELECTED} (rule-based selection in model_selection.json)",
                          f"139 circRNAs with non-zero weight; same set and weights as the app (max diff {w_diff:.1e})",
                          f"detection filter min_frac {meta_json['pipeline_steps']['detect']['min_frac']} keeps "
                          f"{meta_json['pipeline_steps']['detect']['n_kept']} of 8,381; C = {hp['clf__C']}, l1_ratio = {hp['clf__l1_ratio']}"]
        self.ctx["meta_json"] = meta_json

    def model_artifact(self, st: dict) -> None:
        app_model = MODEL_DIR / "final_model.joblib"
        card_path = MODEL_DIR / "model_card.json"
        if not app_model.is_file() or not card_path.is_file():
            raise MissingArtifact("missing: webapp/backend/model/final_model.joblib or model_card.json")
        card = json.loads(card_path.read_text())
        digest = sha256(app_model)
        st["artifacts"] += [ARTIFACTS["app_model"], ARTIFACTS["app_model_card"]]
        check(digest == card["model_sha256"], "app model sha256 differs from model_card.json")
        st["details"].append(f"app model sha256 {digest[:16]}... matches model_card.json")
        research = artifact_path("research_model")
        if research.is_file():
            check(sha256(research) == digest, "app model is not byte-identical to the research final_model.joblib")
            st["artifacts"].append(ARTIFACTS["research_model"])
            st["details"].append("byte-identical to final_research_results/.../final_model.joblib")
        elif not self.model_only:
            raise MissingArtifact(f"missing: {ARTIFACTS['research_model']}")
        else:
            st["warnings"].append("research model file not found; compared with model_card.json only")

    def model_loading(self, st: dict) -> None:
        state = load_model(MODEL_DIR)
        st["details"] += [f"{c['name']}: {c['detail']}" for c in state.checks]
        check(state.loaded, f"model did not load: {state.error}")
        p = state.predictor
        pipe = p.pipeline
        st["details"].append("pipeline: " + " -> ".join(type(s).__name__ for _, s in pipe.steps))
        clf = pipe.named_steps["clf"]
        check(clf.penalty == "elasticnet" and clf.C == 1.0 and clf.l1_ratio == 0.2,
              f"classifier hyperparameters {clf.penalty}, C={clf.C}, l1_ratio={clf.l1_ratio}")
        check(not hasattr(pipe, "calibrated_classifiers_"), "unexpected calibration wrapper")
        if "log2" in self.ctx:
            check(list(p.all_inputs) == list(self.ctx["log2"].index), "model input columns differ from the cleaned matrix rows")
            st["details"].append("model's 8,381 input columns = cleaned matrix rows, same order")
        st["details"].append("no calibration step: probability = logistic(intercept + sum(weight x standardized value))")
        self.ctx["predictor"] = p

    def inference_readiness(self, st: dict) -> None:
        from app.validation import SampleInput, validate
        p = self.ctx.get("predictor")
        check(p is not None, "model not loaded (see Model loading)")
        if "counts" in self.ctx:  # full mode: all 83 training donors through the app path vs the research pipeline
            counts, meta, log2 = self.ctx["counts"], self.ctx["meta"], self.ctx["log2"]
            expected = p.pipeline.predict_proba(log2.T)[:, 1]
            got = np.array([p.predict(counts.loc[p.features, s].to_numpy(float), float(meta.loc[s, "Total_mapped_reads"]))["probability"]
                            for s in meta.index])
            source = "83 training donors from the cleaned research data"
        else:  # model-only: the reference fixture saved at export time
            ref = pd.read_csv(BACKEND / "tests" / "fixtures" / "training_reference.csv", index_col=0)
            expected = ref["reference_probability"].to_numpy()
            got = np.array([p.predict(r[p.features].to_numpy(float), float(r["total_mapped_reads"]))["probability"]
                            for _, r in ref.iterrows()])
            source = f"{len(ref)} reference samples (tests/fixtures/training_reference.csv)"
            counts = None
        diff = float(np.abs(got - expected).max())
        check(diff < 1e-9, f"app inference differs from the saved pipeline (max diff {diff:.2e})")
        check(((got >= 0) & (got <= 1)).all(), "probability outside [0, 1]")
        st["details"] += [f"smoke test on {source}: app = saved pipeline (max diff {diff:.1e})",
                          f"probabilities in [{got.min():.3f}, {got.max():.3f}]; threshold {p.card['threshold']} (P > threshold -> AD-class)"]
        # one sample end-to-end through validation as a user would send it
        sid = meta.index[0] if counts is not None else ref.index[0]
        vals = (counts.loc[p.features, sid] if counts is not None else ref.loc[sid, p.features]).astype(int).to_dict()
        lib = int(meta.loc[sid, "Total_mapped_reads"] if counts is not None else ref.loc[sid, "total_mapped_reads"])
        v = validate(SampleInput(sid, "bsj_read_count", lib, vals, "TCPY"), p.card, p.input_set)
        check(v.ok, f"a training sample fails input validation: {[i.message for i in v.issues]}")
        st["details"].append("end-to-end: a training sample passes input validation and is predicted")
        self.report["summary"]["inference_max_abs_diff"] = diff

    def evaluation_reports(self, st: dict) -> None:
        comp = pd.read_csv(need("model_comparison"), index_col="config")
        perm = json.loads(need("permutation").read_text())
        oof = pd.read_csv(need("out_of_fold"))
        per_seed = pd.read_csv(need("nested_cv_per_seed"))
        need("roc_figure")
        st["artifacts"] += [ARTIFACTS[k] for k in ("model_comparison", "nested_cv_per_seed", "out_of_fold", "permutation", "roc_figure")]
        card = json.loads((MODEL_DIR / "model_card.json").read_text())
        row = comp.loc[SELECTED]
        for metric in ("ROC_AUC_mean", "Balanced_accuracy_mean", "Sensitivity_mean", "Specificity_mean", "PR_AUC_mean"):
            check(abs(round(row[metric], 3) - card["cv_performance"][metric]) < 1e-9,
                  f"{metric}: model_comparison {row[metric]:.4f} vs app card {card['cv_performance'][metric]}")
        seeds = per_seed[per_seed["config"] == SELECTED]
        check(len(seeds) == 5 and abs(seeds["ROC_AUC"].mean() - row["ROC_AUC_mean"]) < 1e-9, "per-seed AUCs do not average to the reported mean")
        o = oof[oof["config"] == SELECTED]
        check(len(o) == 83 * 5 and o.groupby("seed")["Sample_ID"].nunique().eq(83).all(),
              "out-of-fold predictions do not cover every donor once per seed")
        check(perm["config"] == SELECTED and round(perm["p_value"], 3) == card["permutation_p"], "permutation p-value disagrees with the app card")
        st["details"] += [f"nested CV (5 outer folds x 5 seeds, inner 4-fold): ROC-AUC {row['ROC_AUC_mean']:.3f}, "
                          f"balanced accuracy {row['Balanced_accuracy_mean']:.3f}, PR-AUC {row['PR_AUC_mean']:.3f}",
                          "app model card metrics equal model_comparison.csv",
                          "out-of-fold predictions: 83 donors x 5 seeds",
                          f"permutation test: {perm['n_permutations']} permutations, P = {perm['p_value']:.3f}"]
        self.report["summary"].update(cv_roc_auc=round(float(row["ROC_AUC_mean"]), 4), permutation_p=perm["p_value"])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--model-only", action="store_true", help="check only the app model artifacts and inference")
    return Verifier(ap.parse_args().model_only).run()


if __name__ == "__main__":
    sys.exit(main())
