"""05: annotate GSE218203 DE tables, build the combined ranked table, and draw DE figures.

Figures (Biomarker_Discovery/figures/): volcano plot per scenario; heatmap of the leading
circRNAs per dataset (z-scored log2 values, samples ordered by group); expression distributions
of the leading circRNAs by group. "Leading" = 20 smallest P-values in the dataset's main scenario
(descriptive only; no selection for later steps is made from these figures).
"""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import seaborn as sns  # noqa: E402

from research_common import BIO, FILES, ensure_dirs, load_218, load_339  # noqa: E402

FIGS = BIO / "figures"
TOP = 20


def annotate_218(scenario: str, ann: pd.DataFrame) -> pd.DataFrame:
    raw = BIO / f"DE_GSE218203_{scenario}_raw.csv"
    de = pd.read_csv(raw).rename(columns={"P.Value": "P_value", "adj.P.Val": "Adj_P_value_BH", "logFC": "log2FC",
                                          "CI.L": "CI_low", "CI.R": "CI_high"})
    a = ann.set_index("Original_ID").loc[de["Feature_ID"]]
    de["Host_gene"] = a["Host_Gene_hg19_RefSeq"].to_numpy()
    de["Chromosome"] = a["Chromosome_hg19"].to_numpy()
    de["Start_0based"] = a["Start_hg19"].to_numpy()
    de["End"] = a["End_hg19"].to_numpy()
    de["Strand"] = a["Strand"].to_numpy()
    de["Genome"] = "hg19"
    de["hg38_ID"] = a["hg38_ID"].to_numpy()
    de["Direction"] = np.where(de["log2FC"] > 0, "up in AD", "down in AD")
    de = de.rename(columns={"n_HC": "n_Control"})
    cols = ["Feature_ID", "Host_gene", "Chromosome", "Start_0based", "End", "Strand", "Genome", "hg38_ID", "log2FC",
            "CI_low", "CI_high", "AveExpr", "t", "P_value", "Adj_P_value_BH", "Direction", "n_AD", "n_Control", "Scenario"]
    out = de[cols].sort_values("P_value")
    out.to_csv(BIO / f"DE_GSE218203_{scenario}.csv", index=False)
    raw.unlink()
    return out


def volcano(de: pd.DataFrame, title: str, path) -> None:
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    sig = de["Adj_P_value_BH"] < 0.05
    nom = (de["P_value"] < 0.05) & ~sig
    ax.scatter(de["log2FC"], -np.log10(de["P_value"]), s=8, c="#bdc3c7")
    ax.scatter(de.loc[nom, "log2FC"], -np.log10(de.loc[nom, "P_value"]), s=10, c="#e67e22", label="P < 0.05")
    ax.scatter(de.loc[sig, "log2FC"], -np.log10(de.loc[sig, "P_value"]), s=14, c="#c0392b", label="FDR < 0.05")
    for _, r in de.head(8).iterrows():
        ax.annotate(str(r["Host_gene"])[:12], (r["log2FC"], -np.log10(r["P_value"])), fontsize=6)
    ax.axvline(0, c="k", lw=0.5)
    ax.set(xlabel="log2 fold change (AD vs control)", ylabel="-log10 P",
           title=f"{title}\n{len(de)} tested, {int(sig.sum())} FDR<0.05, {int((de['P_value'] < 0.05).sum())} P<0.05")
    ax.title.set_fontsize(8)
    ax.legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def heatmap_and_dist(X: pd.DataFrame, groups: pd.Series, de: pd.DataFrame, name: str) -> None:
    top = de.head(TOP)
    feats = top["Feature_ID"].tolist()
    order = groups.sort_values().index
    z = X.loc[order, feats]
    z = ((z - z.mean()) / z.std().replace(0, 1)).T
    z.index = [f"{g} | {f[:28]}" for g, f in zip(top["Host_gene"].astype(str), feats)]
    cols = groups.loc[order].map({"AD": "#c0392b", "Control": "#2471a3", "HC": "#2471a3"})
    cg = sns.clustermap(z, col_cluster=False, row_cluster=True, col_colors=cols, cmap="RdBu_r", center=0,
                        vmin=-2.5, vmax=2.5, xticklabels=False, figsize=(10, 7))
    cg.fig.suptitle(f"{name}: top {TOP} circRNAs by P (z-scored log2; red bar = AD)", fontsize=9)
    cg.savefig(FIGS / f"heatmap_top{TOP}_{name}.png", dpi=130)
    plt.close(cg.fig)
    long = X.loc[:, feats[:8]].assign(Group=groups).melt(id_vars="Group", var_name="circRNA", value_name="log2")
    long["circRNA"] = long["circRNA"].map(dict(zip(feats, [f"{g}\n{f[:20]}" for g, f in zip(top["Host_gene"].astype(str), feats)])))
    fig, ax = plt.subplots(figsize=(13, 4.5))
    sns.boxplot(data=long, x="circRNA", y="log2", hue="Group", ax=ax, fliersize=1)
    ax.tick_params(axis="x", labelsize=6)
    ax.set(title=f"{name}: expression of the 8 leading circRNAs by group", xlabel="")
    fig.tight_layout()
    fig.savefig(FIGS / f"distribution_top8_{name}.png", dpi=150)
    plt.close(fig)


def main() -> None:
    ensure_dirs()
    FIGS.mkdir(parents=True, exist_ok=True)
    ann = pd.read_csv(FILES["GSE218203"]["annot"], keep_default_na=False)
    tables = [annotate_218(s, ann) for s in ("main", "no_Braak4_HC", "plus_detection")]
    for v in ("A", "B"):
        for model in ("primary", "batch"):
            tables.append(pd.read_csv(BIO / f"DE_GSE339279_{v}_{model}.csv"))
    allde = pd.concat(tables, ignore_index=True)
    allde.to_csv(BIO / "DE_all_scenarios_combined.csv", index=False)
    for sc, t in allde.groupby("Scenario"):
        volcano(t.sort_values("P_value"), sc, FIGS / f"volcano_{sc}.png")

    X, y, meta = load_218()
    heatmap_and_dist(X, meta["Diagnosis"], allde[allde["Scenario"] == "GSE218203_main"].sort_values("P_value"), "GSE218203_main")
    for v in ("A", "B"):
        X3, m3 = load_339(v)
        heatmap_and_dist(X3, m3["Diagnosis_group"], allde[allde["Scenario"] == f"GSE339279_{v}_primary"].sort_values("P_value"),
                         f"GSE339279_{v}_primary")
    summ = allde.groupby("Scenario").agg(tested=("Feature_ID", "size"), FDR_lt_0_05=("Adj_P_value_BH", lambda s: int((s < 0.05).sum())),
                                         FDR_lt_0_10=("Adj_P_value_BH", lambda s: int((s < 0.10).sum())),
                                         P_lt_0_05=("P_value", lambda s: int((s < 0.05).sum())),
                                         n_AD=("n_AD", "first"), n_Control=("n_Control", "first"))
    summ["expected_P_lt_0_05_under_null"] = (summ["tested"] * 0.05).round(1)
    summ.to_csv(BIO / "DE_summary_by_scenario.csv")
    ranked = allde[allde["Adj_P_value_BH"] < 0.10].sort_values("P_value")
    ranked.to_csv(BIO / "ranked_candidates_FDR_lt_0_10_any_scenario.csv", index=False)
    print(summ.to_string())
    print(ranked[["Scenario", "Feature_ID", "Host_gene", "log2FC", "P_value", "Adj_P_value_BH"]].to_string(index=False))


if __name__ == "__main__":
    main()
