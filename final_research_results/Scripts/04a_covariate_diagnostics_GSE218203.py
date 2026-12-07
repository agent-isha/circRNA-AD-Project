"""04a: GSE218203 covariate diagnostics before modelling (collinearity and confounding).

Checks Age, Sex, PMI, RIN, Braak stage, Batch and sequencing depth / detection:
  * association with diagnosis (Mann-Whitney / Fisher / chi-square)
  * pairwise Spearman correlations and variance inflation factors (VIF) of the candidate design
Braak stage is part of how AD is defined neuropathologically (AD 5-6 vs HC mostly 0-3), so it is
reported but NOT used as a covariate or predictor: adjusting for it would remove the disease effect.

Outputs: final_research_results/Biomarker_Discovery/GSE218203_covariate_diagnostics.csv / .json
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from research_common import BIO, ensure_dirs, load_218, write_json


def vif(df: pd.DataFrame) -> pd.Series:
    """VIF of each column from regressing it on the others (OLS with intercept)."""
    x = (df - df.mean()) / df.std()
    out = {}
    for c in x.columns:
        others = np.column_stack([np.ones(len(x)), x.drop(columns=c).to_numpy()])
        beta, *_ = np.linalg.lstsq(others, x[c].to_numpy(), rcond=None)
        resid = x[c].to_numpy() - others @ beta
        r2 = 1 - resid.var() / x[c].var(ddof=0)
        out[c] = 1 / (1 - r2) if r2 < 1 else np.inf
    return pd.Series(out)


def main() -> None:
    ensure_dirs()
    X, y, meta = load_218()
    counts_detected = (X.gt(X.min(axis=1), axis=0)).sum(axis=1)  # per-sample floor = zero reads
    m = meta.assign(Detected=counts_detected, log2_mapped=np.log2(meta["Total_mapped_reads"]),
                    Sex_M=(meta["Sex"] == "M").astype(int), Batch11=(meta["Batch"] == "11").astype(int))
    ad, hc = m[y == 1], m[y == 0]
    rows = []
    for c in ("Age", "PMI_hours", "RIN", "Braak_Stage", "log2_mapped", "Detected"):
        rows.append({"variable": c, "AD_median": ad[c].median(), "HC_median": hc[c].median(),
                     "test": "Mann-Whitney", "p_value": stats.mannwhitneyu(ad[c], hc[c]).pvalue})
    for c in ("Sex_M", "Batch11"):
        tab = pd.crosstab(y, m[c])
        rows.append({"variable": c, "AD_median": tab.loc[1].to_dict(), "HC_median": tab.loc[0].to_dict(),
                     "test": "Fisher", "p_value": stats.fisher_exact(tab.values).pvalue})
    assoc = pd.DataFrame(rows)
    design_vars = ["Age", "Sex_M", "PMI_hours", "RIN", "Batch11"]
    v = vif(m[design_vars].astype(float))
    corr = m[design_vars + ["Braak_Stage", "Detected", "log2_mapped"]].astype(float).corr("spearman").round(3)
    assoc.to_csv(BIO / "GSE218203_covariate_diagnostics.csv", index=False)
    corr.to_csv(BIO / "GSE218203_covariate_spearman_correlations.csv")
    braak = pd.crosstab(meta["Diagnosis"], meta["Braak_Stage"])
    write_json(BIO / "GSE218203_covariate_diagnostics.json", {
        "VIF_primary_design": v.round(3).to_dict(), "max_VIF": round(float(v.max()), 3),
        "braak_by_diagnosis": braak.to_dict(), "braak_used_as_covariate": False,
        "reason": "Braak stage is part of the AD neuropathological definition; adjusting would remove the effect."})
    print(assoc.round(4).to_string(index=False))
    print("VIF:", v.round(2).to_dict())
    print(braak)


if __name__ == "__main__":
    main()
