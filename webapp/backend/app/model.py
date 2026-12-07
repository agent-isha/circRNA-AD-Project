"""Loads the final research model and reproduces its training-time preprocessing exactly.

Pipeline saved by the research project (scripts/research/10_final_model.py):
  ColumnPicker(8,381 circRNAs) -> DetectionFilter (254 kept) -> StandardScaler -> Elastic-Net LR.
Only 139 of the 254 scaled circRNAs have a non-zero weight, so only those 139 change the output.
The other 8,242 inputs are filled with the sample's zero-read value; this cannot change the
prediction (they are dropped by the filter or multiplied by a zero weight), which the tests check.
"""

from __future__ import annotations

import hashlib
import json
import logging
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

import joblib
import numpy as np
import pandas as pd

from app import ml_components

MODEL_DIR = Path(__file__).resolve().parents[1] / "model"
PSEUDOCOUNT = 0.5
EXPECTED_STEPS = ["pick", "detect", "scale", "clf"]
log = logging.getLogger("circrna")


def load_pipeline(path: Path):
    # The pickle refers to the research module by its top-level name "ml_components".
    sys.modules.setdefault("ml_components", ml_components)
    return joblib.load(path)


def log2_rpm(counts, total_mapped_reads):
    """Training transform: log2((count + 0.5) / (total_mapped_reads + 1) * 1e6), row-wise per sample."""
    counts = np.asarray(counts, dtype=float) if not isinstance(counts, pd.DataFrame) else counts
    lib = np.asarray(total_mapped_reads, dtype=float)
    if isinstance(counts, pd.DataFrame):
        return np.log2((counts + PSEUDOCOUNT).div(lib + 1, axis=0) * 1e6)
    return np.log2((counts + PSEUDOCOUNT) / (lib + 1) * 1e6)


@dataclass
class Contribution:
    feature_id: str
    host_gene: str
    read_count: float
    log2_value: float
    standardized_value: float
    weight: float
    contribution: float  # weight x standardized value, in log-odds


class Predictor:
    def __init__(self, model_dir: Path = MODEL_DIR):
        self.card = json.loads((model_dir / "model_card.json").read_text())
        self.pipeline = load_pipeline(model_dir / "final_model.joblib")
        self.all_inputs = list(self.pipeline.named_steps["pick"].columns)
        self.input_set = set(self.all_inputs)
        self.features = [f["feature_id"] for f in self.card["features"]]
        self.feature_info = {f["feature_id"]: f for f in self.card["features"]}

        kept = list(np.asarray(self.all_inputs)[self.pipeline.named_steps["detect"].get_support()])
        scaler, clf = self.pipeline.named_steps["scale"], self.pipeline.named_steps["clf"]
        pos = [kept.index(f) for f in self.features]
        self._mean, self._scale = scaler.mean_[pos], scaler.scale_[pos]
        self._coef, self.intercept = clf.coef_.ravel()[pos], float(clf.intercept_[0])
        if not np.allclose(np.delete(clf.coef_.ravel(), pos), 0):
            raise RuntimeError("model card features do not cover every non-zero weight")

    def model_input(self, counts: np.ndarray, total_mapped_reads: float) -> pd.DataFrame:
        """One-row DataFrame in the pipeline's exact column order and units."""
        floor = log2_rpm(0.0, total_mapped_reads)
        row = pd.DataFrame([np.full(len(self.all_inputs), floor)], columns=self.all_inputs)
        row.loc[0, self.features] = log2_rpm(counts, total_mapped_reads)
        return row

    def predict(self, counts: np.ndarray, total_mapped_reads: float) -> dict:
        x = self.model_input(counts, total_mapped_reads)
        probability = float(self.pipeline.predict_proba(x)[0, 1])  # the saved model itself
        log2 = log2_rpm(counts, total_mapped_reads)
        z = (log2 - self._mean) / self._scale
        contrib = self._coef * z
        contributions = [Contribution(f, self.feature_info[f]["host_gene"], float(c), float(v), float(s), float(w), float(k))
                         for f, c, v, s, w, k in zip(self.features, counts, log2, z, self._coef, contrib)]
        contributions.sort(key=lambda c: -abs(c.contribution))
        return {"probability": probability, "logit": self.intercept + float(contrib.sum()),
                "contributions": contributions}


# --- startup loading and artifact checks --------------------------------------------------------------

def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


@dataclass
class ModelState:
    """Result of loading the frozen model once at startup. Never raises: a failure is recorded, not hidden."""
    predictor: Predictor | None = None
    error: str | None = None
    checks: list = field(default_factory=list)  # [{"name", "ok", "detail"}]
    artifact: dict = field(default_factory=dict)
    loaded_at: float | None = None

    @property
    def loaded(self) -> bool:
        return self.predictor is not None

    @property
    def preprocessing_verified(self) -> bool:
        return self.loaded and all(c["ok"] for c in self.checks)


def _check(state: ModelState, name: str, ok: bool, detail: str) -> None:
    state.checks.append({"name": name, "ok": bool(ok), "detail": detail})
    if not ok:
        raise RuntimeError(f"{name}: {detail}")


def load_model(model_dir: Path = MODEL_DIR) -> ModelState:
    """Load final_model.joblib + model_card.json and verify they agree. Logs each step."""
    state = ModelState()
    log.info("[MODEL] Loading final model from %s/", model_dir.name)
    try:
        for name in ("model_card.json", "final_model.joblib", "template.csv"):
            _check(state, f"file {name}", (model_dir / name).is_file(), "present" if (model_dir / name).is_file()
                   else f"missing from the model directory ({model_dir.name}/{name}); run scripts/export_model.py")
        card = json.loads((model_dir / "model_card.json").read_text())
        digest = sha256_file(model_dir / "final_model.joblib")
        state.artifact = {"file": "final_model.joblib", "sha256": digest, "sha256_short": digest[:12],
                          "bytes": (model_dir / "final_model.joblib").stat().st_size, "model_name": card.get("model_name")}
        _check(state, "artifact checksum", digest == card.get("model_sha256"),
               "matches model_card.json" if digest == card.get("model_sha256") else
               f"final_model.joblib sha256 {digest[:12]} does not match model_card.json {str(card.get('model_sha256'))[:12]}")

        predictor = Predictor(model_dir)  # also checks that the card covers every non-zero weight
        pipe = predictor.pipeline
        steps = list(pipe.named_steps)
        _check(state, "pipeline steps", steps == EXPECTED_STEPS, " -> ".join(steps))
        log.info("[MODEL] Model loaded successfully: %s (%s)", card.get("model_name"), type(pipe.named_steps["clf"]).__name__)

        kept = list(np.asarray(predictor.all_inputs)[pipe.named_steps["detect"].get_support()])
        coef = pipe.named_steps["clf"].coef_.ravel()
        nonzero = [f for f, c in zip(kept, coef) if c != 0]
        _check(state, "feature count", len(nonzero) == len(predictor.features) == len(card["features"]),
               f"{len(predictor.features)} model circRNAs (non-zero weights) of {len(kept)} kept, {len(predictor.all_inputs)} inputs")
        _check(state, "feature order", nonzero == predictor.features,
               "model card order equals pipeline column order" if nonzero == predictor.features
               else "model card features are not in the pipeline's column order")
        log.info("[MODEL] Feature count verified: %d features, order matches the pipeline", len(predictor.features))

        scaler = pipe.named_steps["scale"]
        ok_scaler = scaler.n_features_in_ == len(kept) and np.isfinite(scaler.mean_).all() and (scaler.scale_ > 0).all()
        _check(state, "scaler", ok_scaler, f"StandardScaler over {scaler.n_features_in_} filtered circRNAs, finite mean/scale")
        header = (model_dir / "template.csv").read_text().splitlines()[0].split(",")
        from app.validation import RESERVED  # local import avoids a cycle
        _check(state, "input template", header == list(RESERVED) + predictor.features,
               "template.csv columns = reserved columns + model circRNAs in model order")
        floor = float(log2_rpm(0.0, card["train_total_mapped_reads"]["min"]))
        _check(state, "transform", np.isfinite(floor) and card.get("transform", "").startswith("log2((count + 0.5)"),
               card.get("transform", "missing transform"))
        log.info("[PREPROCESSING] Artifacts verified: detection filter, scaler, transform, template")
        state.predictor, state.loaded_at = predictor, time.time()
    except Exception as exc:  # recorded and reported by /api/health and /api/model
        state.error = f"{type(exc).__name__}: {exc}"
        log.error("[MODEL] Model could not be loaded: %s", state.error)
    return state
