"""09b: descriptive stable consensus panel (NOT used to score models: it is derived from all folds).

Rule: circRNAs selected in >= 80% of the 25 outer-fold fits by at least 2 of the 3 sparse
data-driven selectors (L1 selection, L1 logistic regression, RFE). The leakage-free test of a
consensus approach is the in-fold stability-selection configuration (FS_stability_consensus_LR).
Each panel member gets its GSE218203 DE result and, where matched, its GSE339279 result.
"""

from __future__ import annotations

import pandas as pd

from research_common import BIO, FSEL, XVAL

SPARSE = ["FS_L1_select_LR", "LR_L1_all", "FS_RFE_LR"]


def main() -> None:
    f = pd.read_csv(FSEL / "feature_selection_frequency.csv", index_col=0, keep_default_na=False)
    votes = (f[SPARSE] >= 0.8).sum(axis=1)
    panel = f[votes >= 2][["Host_gene", "hg38_ID"] + SPARSE].copy()
    panel["n_methods_ge_80pct"] = votes[votes >= 2]
    de = pd.read_csv(BIO / "DE_GSE218203_main.csv").set_index("Feature_ID")
    panel = panel.join(de[["log2FC", "P_value", "Adj_P_value_BH"]].add_suffix("_GSE218203"), how="left")
    m = pd.read_csv(XVAL / "common_circRNA_mapping.csv").set_index("Feature_ID_GSE218203")
    sens = pd.read_csv(BIO / "GSE339279_label_sensitivity.csv").set_index("Feature_ID")
    for col in ("log2FC_A", "P_value_A", "log2FC_B", "P_value_B"):
        panel[f"{col}_GSE339279"] = [sens.at[m.at[i, "Feature_ID_GSE339279"], col]
                                     if i in m.index and m.at[i, "Feature_ID_GSE339279"] in sens.index else None for i in panel.index]
    panel["In_GSE339279"] = panel.index.isin(m.index)
    panel = panel.sort_values(["n_methods_ge_80pct", "P_value_GSE218203"], ascending=[False, True])
    panel.index.name = "Feature_ID_GSE218203"
    panel.to_csv(FSEL / "stable_consensus_panel_descriptive.csv")
    print(panel.round(3).to_string())


if __name__ == "__main__":
    main()
