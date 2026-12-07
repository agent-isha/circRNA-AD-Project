"""Stage 4 QC: do sample labels line up with the data? Infer sex from four independent
data files for the same donors and compare each with the recorded sex in GEO metadata.

Run after 02_clean_qc.py:  python3 scripts/02b_sex_concordance.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE339279"
OUT = ROOT / "results" / "quality_control" / "stage4_cleaning"
META_ALL = ROOT / "data" / "metadata" / "GSE339279_metadata_parsed_all_426_libraries.csv"
ANNOTATION = ROOT / "data" / "annotation" / "circRNA_annotation_5296.csv"

Y_GENES = ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "EIF1AY", "USP9Y", "ZFY"]
PAR_Y = [(10_000, 2_781_479), (56_887_902, 57_217_415)]


def strip_suffix(columns: pd.Index) -> pd.Index:
    """'1000-plus' / '1000-minus' -> '1000' so all files share the donor library ID."""
    return columns.str.replace(r"-(plus|minus)$", "", regex=True)


def linear_sex_score(path: Path) -> pd.DataFrame:
    tpm = pd.read_csv(path, index_col=0)
    tpm.columns = strip_suffix(tpm.columns)
    symbol = tpm.index.str.split("_", n=1).str[1]
    xist = tpm[symbol == "XIST"].sum()
    y = tpm[symbol.isin(Y_GENES)].sum()
    # log2 ratio: strongly positive = male, strongly negative = female
    score = np.log2(y + 1) - np.log2(xist + 1)
    return pd.DataFrame({"xist_tpm": xist, "chrY_genes_tpm": y, "score": score})


def circ_sex_score(path: Path, y_nonpar_coords: set[str]) -> pd.DataFrame:
    fpb = pd.read_csv(path, index_col=0)
    fpb.columns = strip_suffix(fpb.columns)
    bsj = fpb.index.str.rsplit(":", n=1).str[0]  # drop transcript ID, keep chrom:start-end:strand
    total = fpb.sum()
    y = fpb[bsj.isin(y_nonpar_coords)].sum()
    return pd.DataFrame({"chrY_fpb": y, "total_fpb": total, "score": y / total * 1e4})


def call_sex(score: pd.Series, threshold: float) -> pd.Series:
    return pd.Series(np.where(score > threshold, "Male", "Female"), index=score.index)


def main() -> None:
    meta = pd.read_csv(META_ALL, keep_default_na=False, dtype=str)
    recorded = (meta[meta["library_type"] == "total RNA-Seq"]
                .set_index("library_name")[["sex", "ad_status", "batch"]])

    anno = pd.read_csv(ANNOTATION, index_col=0)
    on_y = anno[anno["chrom"] == "chrY"]
    nonpar = on_y[[not any(a <= s and e <= b for a, b in PAR_Y) for s, e in zip(on_y.start, on_y.end)]]
    y_coords = set(nonpar.index.str.rsplit(":", n=1).str[0])

    sources = {
        "total_linear": linear_sex_score(RAW / "GSE339279_totalRiboM_linearTPM_142samples.csv.gz"),
        "polyAplus_linear": linear_sex_score(RAW / "GSE339279_polyAplus_linearTPM_142samples.csv.gz"),
        "total_circ": circ_sex_score(RAW / "GSE339279_totalRiboM_circrnaFPB_128samples.csv", y_coords),
        "polyAminus_circ": circ_sex_score(RAW / "GSE339279_polyAminus_circrnaFPB_128samples.csv.gz", y_coords),
    }
    # Linear: log-ratio threshold 0; circ: midpoint of the empty gap between the two clusters.
    thresholds = {"total_linear": 0.0, "polyAplus_linear": 0.0, "total_circ": 8.0, "polyAminus_circ": 8.0}

    table = recorded.copy()
    for name, df in sources.items():
        table[f"{name}_score"] = df["score"].reindex(table.index).round(3)
        table[f"{name}_sex"] = call_sex(df["score"], thresholds[name]).reindex(table.index)
    table.index.name = "library_name"
    table.to_csv(OUT / "sex_concordance_all_sources.csv")

    summary = {}
    names = ["recorded"] + list(sources)
    col = {"recorded": "sex", **{n: f"{n}_sex" for n in sources}}
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            both = table[[col[a], col[b]]].dropna()
            summary[f"{a} vs {b}"] = {"n": int(len(both)),
                                      "agree": int((both[col[a]] == both[col[b]]).sum())}
    for n in sources:
        summary[f"{n} inferred counts"] = table[col[n]].value_counts().to_dict()
    (OUT / "sex_concordance_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))

    fig, axes = plt.subplots(1, 4, figsize=(18, 4))
    for ax, n in zip(axes, sources):
        for s, c in [("Female", "#d62728"), ("Male", "#1f77b4")]:
            v = table.loc[table["sex"] == s, f"{n}_score"].dropna()
            ax.scatter(np.random.default_rng(0).normal(0 if s == "Female" else 1, 0.06, len(v)), v,
                       s=10, color=c, alpha=0.7)
        ax.axhline(thresholds[n], ls="--", color="grey")
        ax.set_xticks([0, 1], ["recorded F", "recorded M"])
        ax.set_title(n)
    axes[0].set_ylabel("sex score (higher = male)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_sex_concordance_4_sources.png", dpi=150)


if __name__ == "__main__":
    main()
