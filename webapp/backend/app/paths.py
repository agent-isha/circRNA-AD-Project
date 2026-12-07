"""Fixed locations used by the diagnostics and pipeline-status features.

ARTIFACTS is an allow-list: the API serves report files only by these keys, never by a client-supplied path.
"""

from __future__ import annotations

from pathlib import Path

BACKEND = Path(__file__).resolve().parents[1]
PROJECT = BACKEND.parents[1]  # circRNA_AD_Project (research repository root)
TEST_RESULTS = BACKEND / "test_results"
VERIFICATION = BACKEND / "verification"
PIPELINE_REPORT = VERIFICATION / "pipeline_report.json"
MODEL_REPORT = VERIFICATION / "model_report.json"

ML = "final_research_results/Machine_Learning"
CLEAN = "final_cleaned_datasets"
ARTIFACTS: dict[str, str] = {
    "clean_metadata": f"{CLEAN}/GSE218203/GSE218203_sample_metadata.csv",
    "clean_log2_matrix": f"{CLEAN}/GSE218203/GSE218203_expression_log2_RPM.csv",
    "clean_counts": f"{CLEAN}/GSE218203/additional/GSE218203_backsplice_counts_cleaned.csv",
    "clean_manifest": f"{CLEAN}/MANIFEST.csv",
    "data_validation": f"{CLEAN}/Reports/validation_results.json",
    "data_cleaning_report": f"{CLEAN}/Reports/overall_data_cleaning_report.md",
    "model_selection": f"{ML}/model_selection.json",
    "model_comparison": f"{ML}/model_comparison.csv",
    "nested_cv_per_seed": f"{ML}/nested_cv_metrics_per_seed.csv",
    "out_of_fold": f"{ML}/out_of_fold_predictions.csv",
    "permutation": f"{ML}/permutation_LR_ElasticNet_all.json",
    "research_model": f"{ML}/final_model/final_model.joblib",
    "final_model_metadata": f"{ML}/final_model/final_model_metadata.json",
    "final_model_features": f"{ML}/final_model/final_model_features.csv",
    "roc_figure": f"{ML}/figures/roc_pr_models.png",
    "app_model": "webapp/backend/model/final_model.joblib",
    "app_model_card": "webapp/backend/model/model_card.json",
    "pipeline_report": "webapp/backend/verification/pipeline_report.json",
}
# Files the browser may open (small, text or image). The model pickle and big matrices are excluded.
SERVABLE = {"data_validation", "data_cleaning_report", "model_selection", "model_comparison", "nested_cv_per_seed",
            "permutation", "final_model_metadata", "final_model_features", "roc_figure", "app_model_card",
            "pipeline_report"}


def artifact_path(key: str) -> Path:
    return PROJECT / ARTIFACTS[key]
