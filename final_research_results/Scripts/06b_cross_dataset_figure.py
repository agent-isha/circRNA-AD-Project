"""06b: direction-of-effect figure for circRNAs tested in both datasets (GSE218203 main vs GSE339279 A and B)."""

from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from research_common import XVAL  # noqa: E402


def main() -> None:
    g = pd.read_csv(XVAL / "direction_of_effect_comparison_all_common_tested.csv")
    v = pd.read_csv(XVAL / "candidate_validation_results.csv", keep_default_na=False)
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    for ax, lab, name in ((axes[0], "339A", "version A (GEO labels)"), (axes[1], "339B", "version B (proposed corrected)")):
        d = g.dropna(subset=[f"log2FC_{lab}"])
        rho = stats.spearmanr(d["log2FC_218"], d[f"log2FC_{lab}"])[0]
        same = (d["log2FC_218"] * d[f"log2FC_{lab}"] > 0).sum()
        ax.scatter(d[f"log2FC_{lab}"], d["log2FC_218"], s=14, c="#7f8c8d")
        for _, r in v[v["Category"] == "Significant in both"].iterrows():
            hit = d[d["Feature_ID_GSE218203"] == r["Feature_ID_GSE218203"]]
            ax.scatter(hit[f"log2FC_{lab}"], hit["log2FC_218"], s=40, c="#c0392b")
            ax.annotate(r["Host_gene_GSE339279"], (hit[f"log2FC_{lab}"].iloc[0], hit["log2FC_218"].iloc[0]), fontsize=8)
        ax.axhline(0, c="k", lw=0.5)
        ax.axvline(0, c="k", lw=0.5)
        ax.set(xlabel=f"log2FC GSE339279 {name}", ylabel="log2FC GSE218203 (main)",
               title=f"{len(d)} circRNAs tested in both: same direction {same}/{len(d)}, Spearman {rho:.2f}")
        ax.title.set_fontsize(9)
    fig.tight_layout()
    fig.savefig(XVAL / "figures" / "direction_of_effect_scatter.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
