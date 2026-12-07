"""06: cross-dataset validation by exact back-splice junction coordinates (no matrix merging).

Matching key: GRCh38 chromosome + start (0-based) + end, and strand where GSE218203's is known.
  GSE339279: GRCh38 coordinates from the submitter IDs (verified on exon boundaries).
  GSE218203: hg38_ID from the verified hg19 -> hg38 liftover (rules U1 + P1).
The convention is checked by counting matches when one end is shifted by -1/+1 bp: the exact
key must give far more matches than any shift. Host-gene names are never used to match.

Validation set = the frozen GSE339279 panel (primary) + every circRNA with FDR < 0.10 in any
GSE339279 scenario (secondary). Each is compared with the GSE218203 main model.
Categories (one per candidate):
  Significant in both            GSE218203 P < 0.05, same direction
  Directionally consistent       same direction, GSE218203 P >= 0.05 (significant in one dataset only)
  Directionally inconsistent     opposite direction (significant in one dataset only if GSE218203 P >= 0.05)
  Unable to validate             not present in GSE218203, or present but not testable there
Also: genome-wide concordance of log2FC among all circRNAs tested in both datasets.
Interpretation note: hippocampus bulk tissue vs laser-captured temporal-cortex neurons.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

from research_common import BIO, FILES, ROOT, XVAL, ensure_dirs, write_json

LEGACY_OUT = ROOT / "results" / "cross_dataset"


def keys_339() -> pd.DataFrame:
    a = pd.read_csv(FILES["GSE339279_A"]["annot"], keep_default_na=False)
    a = a[a["Chromosome"].str.match(r"^chr[0-9XYM]+$")]
    return a.assign(key=a["Chromosome"] + ":" + a["Start"].astype(str) + "-" + a["End"].astype(str))


def keys_218() -> pd.DataFrame:
    a = pd.read_csv(FILES["GSE218203"]["annot"], keep_default_na=False)
    a = a[a["hg38_ID"] != ""].copy()
    a["hg38_Start"] = a["hg38_Start"].astype(float).astype(int)
    a["hg38_End"] = a["hg38_End"].astype(float).astype(int)
    return a.assign(key=a["hg38_ID"])


def convention_check(k339: pd.DataFrame, k218: pd.DataFrame) -> dict:
    s218 = set(zip(k218["hg38_Chromosome"], k218["hg38_Start"], k218["hg38_End"]))
    res = {}
    for ds in (-1, 0, 1):
        for de in (-1, 0, 1):
            res[f"start{ds:+d}_end{de:+d}"] = sum((c, s + ds, e + de) in s218 for c, s, e in
                                                  zip(k339["Chromosome"], k339["Start"], k339["End"]))
    return res


def annotation_confidence(r: pd.Series) -> str:
    both = str(r.get("Both_ends_on_exon_boundaries")) == "True"
    rule = r.get("hg38_ID_Rule", "")
    if both and str(rule).startswith("U1"):
        return "high (exon boundaries in both; exact liftover)"
    if both and str(rule).startswith("P1"):
        return "medium (liftover span changed; ends on exons)"
    return "low"


def classify(r: pd.Series) -> str:
    if not r["In_GSE218203"]:
        return "Unable to validate (not detected in GSE218203)"
    if not r["Testable_in_GSE218203"]:
        return "Unable to validate (too sparse in GSE218203)"
    same = np.sign(r["log2FC_GSE218203"]) == np.sign(r["log2FC_GSE339279_A"])
    if same and r["P_GSE218203"] < 0.05:
        return "Significant in both"
    if same:
        return "Directionally consistent (significant in GSE339279 only)"
    return "Directionally inconsistent"


def main() -> None:
    ensure_dirs()
    LEGACY_OUT.mkdir(parents=True, exist_ok=True)
    k339, k218 = keys_339(), keys_218()
    conv = convention_check(k339, k218)
    m = k339.merge(k218[["Original_ID", "key", "Strand", "hg38_ID_Rule", "Host_Gene_hg19_RefSeq", "Retained_in_cleaned_matrix"]],
                   on="key", suffixes=("_339", "_218"))
    m["Strand_agrees"] = np.where(m["Strand_218"] == "unknown", "unknown (GSE218203)", m["Strand_339"] == m["Strand_218"])
    strand_conflict = m["Strand_agrees"].astype(str) == "False"
    m = m[~strand_conflict]
    m.rename(columns={"Original_ID_339": "Feature_ID_GSE339279", "Original_ID_218": "Feature_ID_GSE218203"}).to_csv(
        XVAL / "common_circRNA_mapping.csv", index=False)

    de218 = pd.read_csv(BIO / "DE_GSE218203_main.csv").set_index("Feature_ID")
    de218b = pd.read_csv(BIO / "DE_GSE218203_no_Braak4_HC.csv").set_index("Feature_ID")
    sens = pd.read_csv(BIO / "GSE339279_label_sensitivity.csv").set_index("Feature_ID")
    allde = pd.read_csv(BIO / "DE_all_scenarios_combined.csv")
    secondary = set(allde[(allde["Scenario"].str.startswith("GSE339279")) & (allde["Adj_P_value_BH"] < 0.10)]["Feature_ID"])
    frozen = pd.read_csv(BIO / "FROZEN_candidate_panel_GSE339279.csv")["Feature_ID"].tolist()
    cands = list(dict.fromkeys(frozen + sorted(secondary)))
    map339 = m.set_index("Original_ID_339") if "Original_ID_339" in m else m.set_index("Feature_ID_GSE339279")
    a339 = k339.set_index("Original_ID")
    rows = []
    for f in cands:
        s = sens.loc[f] if f in sens.index else None
        hit = map339.loc[[f]] if f in map339.index else None
        id218 = hit["Original_ID_218"].iloc[0] if hit is not None else ""
        r = {"Feature_ID_GSE339279": f, "Candidate_source": "frozen panel" if f in frozen else "FDR<0.10 in a GSE339279 scenario",
             "Host_gene_GSE339279": a339.at[f, "Host_Gene_Symbol"], "hg38_key": a339.at[f, "key"], "Strand_GSE339279": a339.at[f, "Strand"],
             "log2FC_GSE339279_A": s["log2FC_A"] if s is not None else np.nan, "P_GSE339279_A": s["P_value_A"] if s is not None else np.nan,
             "FDR_GSE339279_A": s["Adj_P_value_BH_A"] if s is not None else np.nan,
             "log2FC_GSE339279_B": s["log2FC_B"] if s is not None else np.nan, "P_GSE339279_B": s["P_value_B"] if s is not None else np.nan,
             "FDR_GSE339279_B": s["Adj_P_value_BH_B"] if s is not None else np.nan,
             "Feature_ID_GSE218203": id218, "In_GSE218203": hit is not None, "Testable_in_GSE218203": id218 in de218.index,
             "Host_gene_GSE218203": hit["Host_Gene_hg19_RefSeq"].iloc[0] if hit is not None else "",
             "Strand_check": hit["Strand_agrees"].iloc[0] if hit is not None else "",
             "Annotation_confidence": annotation_confidence(pd.concat([hit.iloc[0], a339.loc[f]])) if hit is not None else "n/a"}
        if r["Testable_in_GSE218203"]:
            d = de218.loc[id218]
            r.update(log2FC_GSE218203=d["log2FC"], P_GSE218203=d["P_value"], FDR_GSE218203=d["Adj_P_value_BH"],
                     P_GSE218203_no_Braak4_HC=de218b.at[id218, "P_value"], log2FC_GSE218203_no_Braak4_HC=de218b.at[id218, "log2FC"])
        rows.append(r)
    v = pd.DataFrame(rows)
    v["Category"] = v.apply(classify, axis=1)
    frozen_tested = v[(v["Candidate_source"] == "frozen panel") & v["Testable_in_GSE218203"]]
    if len(frozen_tested):
        p = frozen_tested["P_GSE218203"].to_numpy()
        v.loc[frozen_tested.index, "BH_within_frozen_panel_GSE218203"] = stats.false_discovery_control(p)
    v.to_csv(XVAL / "candidate_validation_results.csv", index=False)
    v.to_csv(LEGACY_OUT / "candidate_validation_results.csv", index=False)

    # genome-wide direction concordance among circRNAs tested in both datasets
    a_de = pd.read_csv(BIO / "DE_GSE339279_A_primary.csv").set_index("Feature_ID")
    b_de = pd.read_csv(BIO / "DE_GSE339279_B_primary.csv").set_index("Feature_ID")
    rows = []
    for _, r in m.iterrows():
        f339, f218 = r["Original_ID_339"], r["Original_ID_218"]
        if f218 in de218.index and f339 in a_de.index:
            rows.append({"Feature_ID_GSE339279": f339, "Feature_ID_GSE218203": f218, "log2FC_218": de218.at[f218, "log2FC"],
                         "P_218": de218.at[f218, "P_value"], "log2FC_339A": a_de.at[f339, "log2FC"], "P_339A": a_de.at[f339, "P_value"],
                         "log2FC_339B": b_de.at[f339, "log2FC"] if f339 in b_de.index else np.nan,
                         "P_339B": b_de.at[f339, "P_value"] if f339 in b_de.index else np.nan})
    g = pd.DataFrame(rows)
    g.to_csv(XVAL / "direction_of_effect_comparison_all_common_tested.csv", index=False)
    conc = {}
    for lab in ("339A", "339B"):
        gg = g.dropna(subset=[f"log2FC_{lab}"])
        agree = int((np.sign(gg["log2FC_218"]) == np.sign(gg[f"log2FC_{lab}"])).sum())
        conc[lab] = {"n": len(gg), "same_direction": agree,
                     "binomial_p_vs_0.5": stats.binomtest(agree, len(gg)).pvalue if len(gg) else None,
                     "spearman_logFC": stats.spearmanr(gg["log2FC_218"], gg[f"log2FC_{lab}"])[0] if len(gg) > 2 else None}
    summary = {"convention_check_matches": conv, "common_circRNAs_by_coordinates": int(len(m)),
               "strand_conflicts_removed": int(strand_conflict.sum()),
               "common_and_tested_in_both_main_models": len(g), "genome_wide_concordance": conc,
               "candidates": int(len(v)), "categories": {f"{a} | {b}": int(n) for (a, b), n in v.groupby(["Candidate_source", "Category"]).size().items()}}
    write_json(XVAL / "cross_dataset_summary.json", summary)
    print(pd.Series(conv).to_string())
    print({k: summary[k] for k in ("common_circRNAs_by_coordinates", "strand_conflicts_removed", "common_and_tested_in_both_main_models")})
    print(conc)
    print(v[["Host_gene_GSE339279", "Candidate_source", "log2FC_GSE339279_A", "log2FC_GSE339279_B", "log2FC_GSE218203",
             "P_GSE218203", "Category"]].round(4).to_string(index=False))


if __name__ == "__main__":
    main()
