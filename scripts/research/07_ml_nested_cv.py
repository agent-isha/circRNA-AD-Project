"""07: nested cross-validation of every model / feature-selection configuration on GSE218203.

Design (fixed before running):
  * Target AD = 1, HC = 0; 83 donors, one sample each (so stratified, not grouped, splits).
  * Outer 5-fold StratifiedKFold x 5 seeds (identical splits for every configuration);
    inner 4-fold StratifiedKFold for tuning and every label-dependent selection step.
  * Everything that learns from data sits inside a Pipeline fitted on the training part only:
    detection filter (label-free), scaling, feature selection, hyperparameters.
  * Inner scoring = ROC-AUC (threshold-free). Class labels use a fixed threshold: probability 0.5
    (decision value 0 for SVMs). No threshold is tuned.
  * PRIMARY (pre-specified): L2 logistic regression on all detected circRNAs.
Configurations:
  circRNA-only models, feature-selection comparison (classifier fixed = L2 LR), clinical
  covariates-only baseline (Age, Sex, log2 PMI, RIN), technical-only check (log2 detected
  circRNAs, log2 mapped reads), circRNA + covariates, and a majority-class dummy.
  Batch and Braak stage are never predictors.
Outputs (data/intermediate/research/ml/): one pickle per configuration with out-of-fold scores,
  predictions, per-fold best parameters and selected features.
Run: python3 07_ml_nested_cv.py [config ...]
"""

from __future__ import annotations

import pickle
import sys
import time

import numpy as np
import pandas as pd
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.dummy import DummyClassifier
from sklearn.ensemble import GradientBoostingClassifier, RandomForestClassifier
from sklearn.feature_selection import RFE, SelectFromModel, SelectKBest, mutual_info_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GridSearchCV, RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC

from ml_components import ColumnPicker, DetectionFilter, StabilitySelector
from research_common import BIO, CV_SEEDS, INNER_FOLDS, OUTER_FOLDS, SEED, WORK, ensure_dirs, load_218, write_json

MIN_DETECT = 0.2
COVARIATES = ["Age", "Sex_M", "log2PMI", "RIN"]
TECHNICAL = ["log2Detected", "log2MappedReads"]
LR2 = dict(penalty="l2", solver="lbfgs", max_iter=5000)
C_GRID = np.logspace(-3, 1, 9)


def build_inputs() -> tuple[pd.DataFrame, pd.Series, list, list]:
    X, y, meta = load_218()
    circ = list(X.columns)
    extra = pd.DataFrame({
        "Age": meta["Age"].astype(float), "Sex_M": (meta["Sex"] == "M").astype(float),
        "log2PMI": np.log2(meta["PMI_hours"].astype(float)), "RIN": meta["RIN"].astype(float),
        "log2Detected": np.log2((X.gt(X.min(axis=1), axis=0)).sum(axis=1).astype(float)),
        "log2MappedReads": np.log2(meta["Total_mapped_reads"].astype(float))}, index=X.index)
    frozen = pd.read_csv(BIO.parent / "Cross_Dataset_Validation" / "candidate_validation_results.csv", keep_default_na=False)
    panel = [f for f, s in zip(frozen["Feature_ID_GSE218203"], frozen["Candidate_source"]) if s == "frozen panel" and f in circ]
    return pd.concat([X, extra], axis=1), y, circ, panel


def circ_part(columns, steps) -> Pipeline:
    return Pipeline([("pick", ColumnPicker(columns)), *steps])


def configs(circ: list, panel: list) -> dict:
    filt = [("detect", DetectionFilter(MIN_DETECT)), ("scale", StandardScaler())]
    lr2 = LogisticRegression(**LR2)

    def lr_pipe(select=None):
        steps = [*filt] + ([("select", select)] if select is not None else []) + [("clf", clone(lr2))]
        return circ_part(circ, steps)

    rf_sel = SelectFromModel(RandomForestClassifier(n_estimators=300, random_state=SEED, n_jobs=1), threshold=-np.inf)
    return {
        # --- baselines
        "Dummy_majority": dict(group="baseline", pipe=Pipeline([("pick", ColumnPicker(COVARIATES)),
                                                                ("clf", DummyClassifier(strategy="most_frequent"))]), grid={}),
        "Covariates_only_LR": dict(group="B: clinical covariates only", pipe=Pipeline([
            ("pick", ColumnPicker(COVARIATES)), ("scale", StandardScaler()), ("clf", clone(lr2))]), grid={"clf__C": C_GRID}),
        "Technical_only_LR": dict(group="technical check", pipe=Pipeline([
            ("pick", ColumnPicker(TECHNICAL)), ("scale", StandardScaler()), ("clf", clone(lr2))]), grid={"clf__C": C_GRID}),
        # --- A: circRNA-only classifiers
        "LR_L2_all [PRIMARY]": dict(group="A: circRNA only", pipe=lr_pipe(), grid={"clf__C": C_GRID}),
        "LR_L1_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", LogisticRegression(
            penalty="l1", solver="liblinear", max_iter=5000))]), grid={"clf__C": np.logspace(-2, 1, 8)}),
        "LR_ElasticNet_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", LogisticRegression(
            penalty="elasticnet", solver="saga", max_iter=20000))]),
            grid={"clf__C": [0.01, 0.03, 0.1, 0.3, 1.0], "clf__l1_ratio": [0.2, 0.5, 0.8]}),
        "SVM_linear_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", SVC(kernel="linear"))]),
                               grid={"clf__C": [1e-4, 1e-3, 1e-2, 1e-1, 1.0]}),
        "SVM_RBF_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", SVC(kernel="rbf"))]),
                            grid={"clf__C": [0.1, 1.0, 10.0], "clf__gamma": ["scale", 1e-3, 1e-2]}),
        "RandomForest_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", RandomForestClassifier(
            n_estimators=300, random_state=SEED, n_jobs=1))]), random=12,
            grid={"clf__max_depth": [None, 3, 5], "clf__min_samples_leaf": [1, 3, 5],
                  "clf__max_features": ["sqrt", 0.1], "clf__class_weight": [None, "balanced"]}),
        "GradientBoosting_all": dict(group="A: circRNA only", pipe=circ_part(circ, [*filt, ("clf", GradientBoostingClassifier(
            random_state=SEED))]), random=10,
            grid={"clf__n_estimators": [100, 300], "clf__learning_rate": [0.03, 0.1], "clf__max_depth": [1, 2, 3],
                  "clf__subsample": [0.7, 1.0]}),
        # --- feature-selection comparison (classifier fixed: L2 logistic regression)
        "FS_candidate_panel_LR": dict(group="FS: GSE339279 frozen panel", pipe=circ_part(panel, [
            ("scale", StandardScaler()), ("clf", clone(lr2))]), grid={"clf__C": C_GRID}),
        "FS_L1_select_LR": dict(group="FS: L1 selection", pipe=lr_pipe(SelectFromModel(LogisticRegression(
            penalty="l1", solver="liblinear", max_iter=5000))), grid={"select__estimator__C": [0.05, 0.1, 0.3, 1.0],
                                                                      "clf__C": [0.01, 0.1, 1.0]}),
        "FS_MutualInfo_LR": dict(group="FS: mutual information", pipe=lr_pipe(SelectKBest(
            lambda X, y: mutual_info_classif(X, y, random_state=SEED))),
            grid={"select__k": [5, 10, 25, 50, 100], "clf__C": [0.01, 0.1, 1.0]}),
        "FS_RFE_LR": dict(group="FS: recursive feature elimination", pipe=lr_pipe(RFE(LogisticRegression(**LR2, C=0.1), step=0.2)),
                          grid={"select__n_features_to_select": [5, 10, 25, 50], "clf__C": [0.01, 0.1, 1.0]}),
        "FS_RFimportance_LR": dict(group="FS: random-forest importance", pipe=lr_pipe(rf_sel),
                                   grid={"select__max_features": [10, 25, 50], "clf__C": [0.01, 0.1, 1.0]}),
        "FS_stability_consensus_LR": dict(group="FS: stability (consensus) selection", pipe=lr_pipe(StabilitySelector(random_state=SEED)),
                                          grid={"select__threshold": [0.5, 0.7], "clf__C": [0.01, 0.1, 1.0]}),
        # --- C: circRNA + clinical covariates
        "CircRNA_plus_covariates_LR": dict(group="C: circRNA + covariates", pipe=Pipeline([
            ("features", ColumnTransformer([("circ", Pipeline(filt), circ), ("cov", StandardScaler(), COVARIATES)])),
            ("clf", clone(lr2))]), grid={"clf__C": C_GRID}),
        "Panel_plus_covariates_LR": dict(group="C: circRNA + covariates", pipe=Pipeline([
            ("features", ColumnTransformer([("circ", StandardScaler(), panel), ("cov", StandardScaler(), COVARIATES)])),
            ("clf", clone(lr2))]), grid={"clf__C": C_GRID}),
    }


def score_of(est, X) -> np.ndarray:
    return est.predict_proba(X)[:, 1] if hasattr(est, "predict_proba") else est.decision_function(X)


def selected_features(best: Pipeline, all_names: list) -> list:
    """circRNA / covariate names the fitted pipeline actually uses (non-zero weight where applicable)."""
    if "features" in best.named_steps:  # ColumnTransformer
        ct = best.named_steps["features"]
        circ = ct.named_transformers_["circ"]
        circ_names = list(ct.transformers_[0][2])
        if isinstance(circ, Pipeline) and "detect" in circ.named_steps:
            circ_names = list(np.asarray(circ_names)[circ.named_steps["detect"].get_support()])
        names = circ_names + list(ct.transformers_[1][2])
    else:
        names = list(best.named_steps["pick"].columns)
        for step in ("detect", "select"):
            if step in best.named_steps:
                names = list(np.asarray(names)[best.named_steps[step].get_support()])
    clf = best.named_steps["clf"]
    coef = getattr(clf, "coef_", None)
    if coef is not None and getattr(clf, "penalty", "l2") in ("l1", "elasticnet"):
        names = list(np.asarray(names)[coef.ravel() != 0])
    return names


def nested_cv(cfg: dict, X: pd.DataFrame, y: pd.Series, labels: np.ndarray | None = None, seeds=CV_SEEDS,
              keep_details: bool = True) -> dict:
    yv = np.asarray(y if labels is None else labels)
    res = {"seeds": {}}
    for seed in seeds:
        outer = StratifiedKFold(OUTER_FOLDS, shuffle=True, random_state=seed)
        oof_score, oof_pred = np.full(len(yv), np.nan), np.full(len(yv), -1)
        folds = []
        for k, (tr, te) in enumerate(outer.split(X, yv)):
            inner = StratifiedKFold(INNER_FOLDS, shuffle=True, random_state=seed + 100)
            if cfg["grid"]:
                search_cls = RandomizedSearchCV if cfg.get("random") else GridSearchCV
                kw = dict(n_iter=cfg["random"], random_state=seed) if cfg.get("random") else {}
                search = search_cls(clone(cfg["pipe"]), cfg["grid"], cv=inner, scoring="roc_auc", n_jobs=-1, refit=True, **kw)
                search.fit(X.iloc[tr], yv[tr])
                best, params, inner_auc = search.best_estimator_, search.best_params_, search.best_score_
            else:
                best = clone(cfg["pipe"]).fit(X.iloc[tr], yv[tr])
                params, inner_auc = {}, np.nan
            oof_score[te] = score_of(best, X.iloc[te])
            oof_pred[te] = best.predict(X.iloc[te])
            if keep_details:
                folds.append({"fold": k, "train_idx": tr, "test_idx": te, "best_params": params, "inner_auc": inner_auc,
                              "selected": selected_features(best, list(X.columns)) if cfg["grid"] or "pick" in best.named_steps else []})
        res["seeds"][seed] = {"score": oof_score, "pred": oof_pred, "folds": folds}
    return res


def main(only: list[str]) -> None:
    ensure_dirs()
    outdir = WORK / "ml"
    outdir.mkdir(parents=True, exist_ok=True)
    X, y, circ, panel = build_inputs()
    cfgs = configs(circ, panel)
    write_json(outdir / "design.json", {"configs": {k: {"group": v["group"], "grid": {g: [str(x) for x in vals] for g, vals in v["grid"].items()},
                                                         "random_iter": v.get("random")} for k, v in cfgs.items()},
                                         "candidate_panel_in_GSE218203": panel, "min_detection_fraction": MIN_DETECT,
                                         "outer": OUTER_FOLDS, "inner": INNER_FOLDS, "seeds": CV_SEEDS, "covariates": COVARIATES})
    for name, cfg in cfgs.items():
        if only and name not in only:
            continue
        t0 = time.time()
        res = nested_cv(cfg, X, y)
        res.update(name=name, group=cfg["group"], y=y.to_numpy(), sample_ids=list(X.index))
        with open(outdir / f"{name.split(' ')[0]}.pkl", "wb") as fh:
            pickle.dump(res, fh)
        from sklearn.metrics import roc_auc_score
        aucs = [roc_auc_score(y, s["score"]) for s in res["seeds"].values()]
        print(f"{name:32s} AUC {np.mean(aucs):.3f} +/- {np.std(aucs):.3f}  ({time.time() - t0:.0f}s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
