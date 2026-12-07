"""11: copy scripts, write the manifest, build and verify the three result archives.

Archives (project root):
  biomarker_discovery_results.zip  Biomarker_Discovery + Cross_Dataset_Validation + their reports
  machine_learning_results.zip     Feature_Selection + Machine_Learning (model, figures) + their reports
  complete_research_results.zip    everything in final_research_results/ (incl. Scripts)
Also copies figures to results/machine_learning/figures/ (path requested in the task).
"""

from __future__ import annotations

import shutil
import zipfile

import pandas as pd

from research_common import FIG, OUT, REPORTS, ROOT, WORK, sha256, write_json

SCRIPTS = ROOT / "scripts" / "research"
ARCHIVES = {
    "biomarker_discovery_results.zip": ["Biomarker_Discovery", "Cross_Dataset_Validation",
                                        "Reports/biomarker_discovery_report.md", "Reports/cross_dataset_validation_report.md",
                                        "Reports/complete_research_report.md", "MANIFEST.csv"],
    "machine_learning_results.zip": ["Feature_Selection", "Machine_Learning", "Reports/feature_selection_report.md",
                                     "Reports/machine_learning_report.md", "Reports/bias_and_reliability_audit.md",
                                     "Reports/complete_research_report.md", "MANIFEST.csv"],
    "complete_research_results.zip": ["."],
}
PURPOSE = [("DE_", "Differential expression table"), ("FROZEN", "Frozen GSE339279 candidate panel"),
           ("label_sensitivity", "GSE339279 version A vs B comparison"), ("ranked_candidates", "Ranked candidates (FDR<0.10)"),
           ("covariate", "Covariate diagnostics"), ("candidate_validation", "Cross-dataset candidate validation"),
           ("common_circRNA", "Common circRNA coordinate mapping"), ("direction_of_effect", "Direction-of-effect comparison"),
           ("feature_selection", "Feature-selection comparison / stability"), ("model_comparison", "Model comparison table"),
           ("nested_cv", "Nested CV results"), ("out_of_fold", "Out-of-fold predictions"), ("permutation", "Permutation test"),
           ("final_model", "Final model / metadata"), ("score_vs_covariates", "Confounding check"), ("confusion", "Confusion matrix figure"),
           ("roc_pr", "ROC and PR curves"), ("calibration", "Calibration plot"), ("feature_importance", "Feature importance"),
           ("volcano", "Volcano plot"), ("heatmap", "Heatmap"), ("distribution", "Expression distributions")]


def purpose(p) -> str:
    for key, txt in PURPOSE:
        if key in p.name:
            return txt
    return {".py": "Analysis script", ".R": "Analysis script", ".md": "Report", ".png": "Figure", ".json": "Summary / metadata",
            ".joblib": "Fitted model", ".csv": "Table", ".txt": "Session info"}.get(p.suffix, "Other")


def main() -> None:
    dest = OUT / "Scripts"
    dest.mkdir(parents=True, exist_ok=True)
    for f in list(SCRIPTS.glob("*.py")) + list(SCRIPTS.glob("*.R")):
        shutil.copy2(f, dest / f.name)
    (dest / "tests").mkdir(exist_ok=True)
    for f in (SCRIPTS / "tests").glob("*.py"):
        shutil.copy2(f, dest / "tests" / f.name)
    for f in (WORK / "ml").glob("permutation*"):
        shutil.copy2(f, OUT / "Machine_Learning" / f.name)
    legacy = ROOT / "results" / "machine_learning" / "figures"
    legacy.mkdir(parents=True, exist_ok=True)
    for f in FIG.glob("*.png"):
        shutil.copy2(f, legacy / f.name)

    rows = []
    for p in sorted(OUT.rglob("*")):
        if not p.is_file() or p.name == "MANIFEST.csv":
            continue
        dims = ""
        if p.suffix == ".csv":
            d = pd.read_csv(p, low_memory=False)
            dims = f"{d.shape[0]} rows x {d.shape[1]} columns"
        rows.append({"file": str(p.relative_to(OUT)), "purpose": purpose(p), "dimensions": dims, "bytes": p.stat().st_size,
                     "status": "complete", "sha256": sha256(p)})
    man = pd.DataFrame(rows)
    man.to_csv(OUT / "MANIFEST.csv", index=False)

    checks = {}
    all_files = man["file"].tolist() + ["MANIFEST.csv"]
    for zname, parts in ARCHIVES.items():
        members = [f for f in all_files if parts == ["."] or any(f == part or f.startswith(part + "/") for part in parts)]
        zpath = ROOT / zname
        with zipfile.ZipFile(zpath, "w", zipfile.ZIP_DEFLATED) as z:
            for f in members:
                z.write(OUT / f, f"final_research_results/{f}")
        with zipfile.ZipFile(zpath) as z:
            bad, n = z.testzip(), len(z.namelist())
        checks[zname] = {"files": n, "bytes": zpath.stat().st_size, "crc_ok": bad is None, "complete": n == len(members)}
    write_json(REPORTS / "archive_verification.json", checks)
    print(man.groupby(man["file"].str.split("/").str[0]).size().to_string())
    print(checks)
    if not all(c["crc_ok"] and c["complete"] for c in checks.values()):
        raise SystemExit("archive verification failed")


if __name__ == "__main__":
    main()
