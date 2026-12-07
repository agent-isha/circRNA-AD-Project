"""03: annotate GSE339279 DE results and freeze the candidate panel (uses GSE339279 only).

Candidate rule (fixed before any GSE218203 label is used in this pipeline):
  label-robust candidate = nominal P < 0.05 in BOTH the version A and version B primary models,
  with the same direction of change. No circRNA reaches FDR < 0.05 in version B, so the panel is a
  hypothesis list, not a set of significant findings.
Ranking: by the larger (worse) of the two P-values.

Outputs (final_research_results/Biomarker_Discovery/):
  DE_GSE339279_<A|B>_<primary|batch>.csv   annotated DE tables (all tested circRNAs)
  GSE339279_label_sensitivity.csv            A vs B side by side for every circRNA tested in both
  FROZEN_candidate_panel_GSE339279.csv       the panel + SHA-256 recorded in frozen_panel_record.json
"""

from __future__ import annotations

import datetime as dt

import numpy as np
import pandas as pd

from research_common import BIO, FILES, ensure_dirs, sha256, write_json

P_CUT = 0.05


def annotate(de: pd.DataFrame, ann: pd.DataFrame) -> pd.DataFrame:
    a = ann.set_index("Original_ID")
    de = de.rename(columns={"P.Value": "P_value", "adj.P.Val": "Adj_P_value_BH", "logFC": "log2FC",
                            "CI.L": "CI_low", "CI.R": "CI_high"})
    de["Direction"] = np.where(de["log2FC"] > 0, "up in AD", "down in AD")
    de["Host_gene"] = a.loc[de["Feature_ID"], "Host_Gene_Symbol"].to_numpy()
    de["Chromosome"] = a.loc[de["Feature_ID"], "Chromosome"].to_numpy()
    de["Start_0based"] = a.loc[de["Feature_ID"], "Start"].to_numpy()
    de["End"] = a.loc[de["Feature_ID"], "End"].to_numpy()
    de["Strand"] = a.loc[de["Feature_ID"], "Strand"].to_numpy()
    de["Genome"] = "GRCh38"
    cols = ["Feature_ID", "Host_gene", "Chromosome", "Start_0based", "End", "Strand", "Genome", "log2FC", "CI_low",
            "CI_high", "AveExpr", "t", "P_value", "Adj_P_value_BH", "Direction", "n_AD", "n_Control", "Scenario"]
    return de[cols].sort_values("P_value")


def main() -> None:
    ensure_dirs()
    ann = pd.read_csv(FILES["GSE339279_A"]["annot"], keep_default_na=False)
    tables = {}
    for v in ("A", "B"):
        for model in ("primary", "batch"):
            raw = BIO / f"DE_GSE339279_{v}_{model}_raw.csv"
            t = annotate(pd.read_csv(raw), ann)
            t.to_csv(BIO / f"DE_GSE339279_{v}_{model}.csv", index=False)
            raw.unlink()  # replaced by the annotated table
            tables[(v, model)] = t.set_index("Feature_ID")
    a, b = tables[("A", "primary")], tables[("B", "primary")]
    j = a[["Host_gene", "Chromosome", "Start_0based", "End", "Strand", "log2FC", "P_value", "Adj_P_value_BH"]].join(
        b[["log2FC", "P_value", "Adj_P_value_BH"]], lsuffix="_A", rsuffix="_B", how="inner")
    j = j.join(tables[("A", "batch")][["P_value"]].rename(columns={"P_value": "P_value_A_batch"}))
    j = j.join(tables[("B", "batch")][["P_value"]].rename(columns={"P_value": "P_value_B_batch"}))
    j["Same_direction"] = np.sign(j["log2FC_A"]) == np.sign(j["log2FC_B"])
    j["Label_robust_candidate"] = (j["P_value_A"] < P_CUT) & (j["P_value_B"] < P_CUT) & j["Same_direction"]
    j["Rank_P_max"] = j[["P_value_A", "P_value_B"]].max(axis=1)
    j = j.sort_values("Rank_P_max")
    j.index.name = "Feature_ID"
    j.to_csv(BIO / "GSE339279_label_sensitivity.csv")

    panel = j[j["Label_robust_candidate"]].copy()
    panel["Candidate_rank"] = range(1, len(panel) + 1)
    path = BIO / "FROZEN_candidate_panel_GSE339279.csv"
    panel.to_csv(path)
    write_json(BIO / "frozen_panel_record.json", {
        "rule": "nominal P < 0.05 in both GSE339279 primary models (A and B), same direction",
        "n_candidates": len(panel), "frozen_at": dt.datetime.now().isoformat(timespec="seconds"),
        "sha256": sha256(path), "uses_GSE218203_labels": False,
        "n_tested_in_both_versions": len(j),
        "spearman_logFC_A_vs_B": round(float(j[["log2FC_A", "log2FC_B"]].corr("spearman").iloc[0, 1]), 3),
        "note": "GSE218203 DE results from an earlier session (all non-significant) existed; this rule uses only GSE339279.",
    })
    print(panel[["Host_gene", "log2FC_A", "P_value_A", "log2FC_B", "P_value_B"]].round(4).to_string())


if __name__ == "__main__":
    main()
