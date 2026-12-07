"""Stage 3: initial inspection of GSE339279. Reads raw files only; modifies nothing.

Run from anywhere:  python3 scripts/01_inspect_dataset.py
Outputs go to results/quality_control/stage3_inspection/ and data/metadata/.
"""

from __future__ import annotations

import json
import platform
import re
import sys
from datetime import datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # write files only, no GUI window
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE339279"
SERIES_MATRIX = RAW / "GSE339279_series_matrix.txt"
EXPRESSION = RAW / "GSE339279_totalRiboM_circrnaFPB_128samples.csv"
OUT = ROOT / "results" / "quality_control" / "stage3_inspection"
META_OUT = ROOT / "data" / "metadata"

# chr:start-end:strand:transcript. The transcript is Ensembl (ENST00000447500.4) or
# RefSeq (NM_001291345 / NR_...), e.g. chr1:805798-810170:-:ENST00000447500.4
CIRC_ID = re.compile(r"^(chr[0-9XYM]+):(\d+)-(\d+):([+-]):((?:ENST\d+\.\d+)|(?:[NX][MR]_\d+(?:\.\d+)?))$")
GROUP_ORDER = ["Control", "AD", "AD_VaD", "AD_LBD", "Other", "NA"]


# ---------- parsing ----------

def parse_series_matrix(path: Path) -> tuple[dict[str, list[str]], pd.DataFrame]:
    """Return series-level fields and one row per GEO sample (verbatim values)."""
    series: dict[str, list[str]] = {}
    sample_rows: dict[str, list[list[str]]] = {}
    with path.open(encoding="utf-8") as fh:
        for line in fh:
            parts = [p.strip('"') for p in line.rstrip("\n").split("\t")]
            key = parts[0]
            if key.startswith("!Series_"):
                series.setdefault(key[len("!Series_"):], []).append(parts[1] if len(parts) > 1 else "")
            elif key.startswith("!Sample_"):
                sample_rows.setdefault(key[len("!Sample_"):], []).append(parts[1:])

    n = len(sample_rows["geo_accession"][0])
    columns: dict[str, list[str]] = {}
    for field, rows in sample_rows.items():
        for i, values in enumerate(rows):
            if field == "characteristics_ch1":
                # Each row holds one "key: value" characteristic for every sample.
                name = values[0].split(": ", 1)[0].strip().lower().replace(" ", "_")
                columns[name] = [v.split(": ", 1)[1] if ": " in v else v for v in values]
            else:
                columns[field if i == 0 else f"{field}_{i + 1}"] = values
    df = pd.DataFrame(columns)
    assert len(df) == n
    return series, df


def add_library_fields(meta: pd.DataFrame) -> pd.DataFrame:
    """Split the title 'Hippocampus, total RNA-Seq, 1000' into library type and donor ID."""
    title_parts = meta["title"].str.split(", ", expand=True)
    meta = meta.copy()
    meta["library_type"] = title_parts[1]
    meta["donor_id"] = title_parts[2]
    meta["library_name"] = meta["description"].str.replace("Library name: ", "", regex=False)
    return meta


def load_expression(path: Path) -> pd.DataFrame:
    df = pd.read_csv(path, index_col=0)
    df.index.name = "circRNA_id"
    return df


# ---------- checks ----------

def expression_checks(expr: pd.DataFrame) -> dict:
    values = expr.to_numpy(dtype=float)
    nonzero = values[values > 0]
    return {
        "n_features": int(expr.shape[0]),
        "n_samples": int(expr.shape[1]),
        "dtypes": sorted({str(t) for t in expr.dtypes}),
        "n_missing_values": int(np.isnan(values).sum()),
        "n_negative_values": int((values < 0).sum()),
        "n_duplicate_feature_ids": int(expr.index.duplicated().sum()),
        "n_duplicate_sample_ids": int(expr.columns.duplicated().sum()),
        "n_identical_duplicate_rows": int(expr.duplicated().sum()),
        "n_identical_duplicate_columns": int(expr.T.duplicated().sum()),
        "zero_fraction_overall": round(float((values == 0).mean()), 4),
        "n_features_all_zero": int((values == 0).all(axis=1).sum()),
        "n_samples_all_zero": int((values == 0).all(axis=0).sum()),
        "fraction_integer_values": round(float(np.mean(np.isclose(values, np.round(values)))), 4),
        "min": float(values.min()),
        "max": float(values.max()),
        "nonzero_quantiles": {q: round(float(np.quantile(nonzero, q)), 4)
                              for q in (0.01, 0.25, 0.5, 0.75, 0.99)},
    }


def count_recovery_check(expr: pd.DataFrame) -> pd.DataFrame:
    """Test whether each sample's values are integer multiples of its smallest nonzero value.

    If so, FPB = reads / mapped_bases * 1e9, the smallest value is 1 read, and
    value / min recovers back-splice read counts exactly.
    """
    rows = []
    for sample in expr.columns:
        col = expr[sample].to_numpy(dtype=float)
        nz = col[col > 0]
        unit = nz.min()
        ratio = nz / unit
        rows.append({
            "sample": sample,
            "min_nonzero_fpb": unit,
            "implied_mapped_bases_billions": 1.0 / unit,
            "fraction_integer_multiples": float(np.mean(np.abs(ratio - np.round(ratio)) < 1e-3)),
            "implied_max_reads": float(ratio.max()),
            "implied_total_bsj_reads": float(ratio.sum()),
        })
    return pd.DataFrame(rows)


def feature_id_checks(ids: pd.Index) -> tuple[pd.DataFrame, dict]:
    parsed = ids.to_series().str.extract(CIRC_ID)
    parsed.columns = ["chrom", "start", "end", "strand", "transcript"]
    valid = parsed.notna().all(axis=1)
    parsed["start"] = pd.to_numeric(parsed["start"])
    parsed["end"] = pd.to_numeric(parsed["end"])
    parsed["genomic_span"] = parsed["end"] - parsed["start"]
    bsj = parsed["chrom"] + ":" + parsed["start"].astype("Int64").astype(str) + "-" \
        + parsed["end"].astype("Int64").astype(str) + ":" + parsed["strand"]
    parsed["bsj_key"] = bsj
    bsj_counts = bsj[valid].value_counts()
    summary = {
        "n_ids": int(len(ids)),
        "n_invalid_format": int((~valid).sum()),
        "invalid_examples": ids[~valid.to_numpy()][:10].tolist(),
        "n_start_not_less_than_end": int((parsed["start"] >= parsed["end"]).sum()),
        "n_unique_bsj": int(bsj_counts.size),
        "n_bsj_with_multiple_ids": int((bsj_counts > 1).sum()),
        "n_unique_transcripts": int(parsed["transcript"].nunique()),
        "transcript_id_source": parsed["transcript"].str.extract(r"^(ENST|NM_|NR_|XM_|XR_)")[0]
            .value_counts().to_dict(),
        "chromosomes": parsed["chrom"].value_counts().to_dict(),
        "span_quantiles_bp": {q: int(parsed["genomic_span"].quantile(q)) for q in (0, 0.5, 0.99, 1)},
    }
    return parsed, summary


def summarize_metadata(meta: pd.DataFrame, expr_samples: list[str]) -> dict:
    total = meta[meta["library_type"] == "total RNA-Seq"].set_index("library_name")
    in_matrix = total.loc[[s for s in expr_samples if s in total.index]]
    not_in_matrix = total.drop(index=[s for s in expr_samples if s in total.index])
    return {
        "n_geo_samples": int(len(meta)),
        "library_types": meta["library_type"].value_counts().to_dict(),
        "n_unique_donors": int(meta["donor_id"].nunique()),
        "n_duplicate_gsm": int(meta["geo_accession"].duplicated().sum()),
        "n_duplicate_library_names": int(meta["library_name"].duplicated().sum()),
        "organisms": meta["organism_ch1"].value_counts().to_dict(),
        "tissues": meta["tissue"].value_counts().to_dict(),
        "molecule": meta["molecule_ch1"].value_counts().to_dict(),
        "matrix_samples_missing_from_metadata": [s for s in expr_samples if s not in total.index],
        "total_rna_donors_not_in_matrix": not_in_matrix[["geo_accession", "ad_status"]]
            .reset_index().to_dict(orient="records"),
        "group_counts_in_matrix": in_matrix["ad_status"].value_counts().to_dict(),
    }


# ---------- plots ----------

def plot_groups(meta_matrix: pd.DataFrame, path: Path) -> None:
    order = [g for g in GROUP_ORDER if g in set(meta_matrix["ad_status"])]
    fig, axes = plt.subplots(1, 3, figsize=(15, 4))
    sns.countplot(data=meta_matrix, x="ad_status", order=order, ax=axes[0], color="#4C72B0")
    axes[0].set_title("Samples per group (circRNA matrix)")
    for c in axes[0].containers:
        axes[0].bar_label(c)
    pd.crosstab(meta_matrix["batch"], meta_matrix["ad_status"])[order].plot(
        kind="bar", stacked=True, ax=axes[1], colormap="tab10")
    axes[1].set_title("Batch (plate) x group")
    axes[1].legend(fontsize=7)
    pd.crosstab(meta_matrix["sex"], meta_matrix["ad_status"])[order].plot(
        kind="bar", ax=axes[2], colormap="tab10")
    axes[2].set_title("Sex x group")
    axes[2].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_covariates(meta_matrix: pd.DataFrame, path: Path) -> None:
    order = [g for g in GROUP_ORDER if g in set(meta_matrix["ad_status"])]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4))
    sns.boxplot(data=meta_matrix, x="ad_status", y="age_numeric", order=order, ax=axes[0], color="#DDDDDD")
    sns.stripplot(data=meta_matrix, x="ad_status", y="age_numeric", order=order, ax=axes[0], size=3)
    axes[0].set_title("Age by group ('90+' plotted as 90)")
    sns.boxplot(data=meta_matrix, x="ad_status", y="rqn", order=order, ax=axes[1], color="#DDDDDD")
    sns.stripplot(data=meta_matrix, x="ad_status", y="rqn", order=order, ax=axes[1], size=3)
    axes[1].set_title("RNA quality number (RQN) by group")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_expression(expr: pd.DataFrame, groups: pd.Series, path: Path) -> None:
    values = expr.to_numpy(dtype=float)
    nonzero = values[values > 0]
    detected = (expr > 0).sum(axis=0)
    order = groups.sort_values(key=lambda s: s.map({g: i for i, g in enumerate(GROUP_ORDER)})).index
    # log2(FPB + 1) is used here for display only, not as a processing decision.
    log_expr = np.log2(expr[order] + 1)

    fig, axes = plt.subplots(3, 1, figsize=(16, 12))
    axes[0].hist(np.log10(nonzero), bins=100, color="#4C72B0")
    axes[0].set_xlabel("log10(FPB), nonzero values only")
    axes[0].set_ylabel("count")
    axes[0].set_title(f"Distribution of nonzero values ({nonzero.size:,} of {values.size:,}; "
                      f"{(values == 0).mean():.1%} zeros)")
    axes[1].boxplot(log_expr.to_numpy(), showfliers=False)
    axes[1].set_xticks(range(1, len(order) + 1), [f"{s}|{groups[s]}" for s in order],
                       rotation=90, fontsize=5)
    axes[1].set_ylabel("log2(FPB + 1)")
    axes[1].set_title("Per-sample distribution (display transform only), sorted by group")
    colors = groups[order].map({g: c for g, c in zip(GROUP_ORDER, sns.color_palette("tab10"))})
    axes[2].bar(range(len(order)), detected[order], color=colors)
    axes[2].set_xticks(range(len(order)), order, rotation=90, fontsize=5)
    axes[2].set_ylabel("circRNAs detected (> 0)")
    axes[2].set_title("Detected circRNAs per sample (colour = group)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_feature_detection(expr: pd.DataFrame, path: Path) -> None:
    detection = (expr > 0).mean(axis=1)
    fig, ax = plt.subplots(figsize=(8, 4))
    ax.hist(detection, bins=50, color="#55A868")
    ax.set_xlabel("fraction of samples with value > 0")
    ax.set_ylabel("number of circRNAs")
    ax.set_title("Per-circRNA detection rate")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------- main ----------

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    META_OUT.mkdir(parents=True, exist_ok=True)

    series, meta = parse_series_matrix(SERIES_MATRIX)
    meta = add_library_fields(meta)
    meta.to_csv(META_OUT / "GSE339279_metadata_parsed_all_426_libraries.csv", index=False)

    expr = load_expression(EXPRESSION)
    expr_samples = expr.columns.tolist()

    total = meta[meta["library_type"] == "total RNA-Seq"].set_index("library_name")
    meta_matrix = total.loc[[s for s in expr_samples if s in total.index]].copy()
    meta_matrix["age_numeric"] = pd.to_numeric(meta_matrix["age"].str.replace("+", "", regex=False),
                                               errors="coerce")
    meta_matrix["rqn"] = pd.to_numeric(meta_matrix["rqn"], errors="coerce")

    expr_summary = expression_checks(expr)
    meta_summary = summarize_metadata(meta, expr_samples)
    ids_parsed, id_summary = feature_id_checks(expr.index)
    recovery = count_recovery_check(expr)

    # Tables
    per_sample = pd.DataFrame({
        "sample": expr.columns,
        "ad_status": meta_matrix["ad_status"].reindex(expr.columns).to_numpy(),
        "batch": meta_matrix["batch"].reindex(expr.columns).to_numpy(),
        "n_detected": (expr > 0).sum(axis=0).to_numpy(),
        "fraction_zero": (expr == 0).mean(axis=0).round(4).to_numpy(),
        "n_missing": expr.isna().sum(axis=0).to_numpy(),
        "sum_fpb": expr.sum(axis=0).round(3).to_numpy(),
        "median_nonzero_fpb": expr.where(expr > 0).median(axis=0).round(4).to_numpy(),
    }).merge(recovery, on="sample")
    per_sample.to_csv(OUT / "per_sample_summary.csv", index=False)

    per_feature = pd.DataFrame({
        "n_detected": (expr > 0).sum(axis=1),
        "detection_rate": (expr > 0).mean(axis=1).round(4),
        "n_missing": expr.isna().sum(axis=1),
        "mean_fpb": expr.mean(axis=1).round(4),
        "max_fpb": expr.max(axis=1).round(4),
    }).join(ids_parsed)
    per_feature.to_csv(OUT / "per_feature_summary.csv")

    dup_bsj = ids_parsed[ids_parsed["bsj_key"].duplicated(keep=False)].sort_values("bsj_key")
    dup_bsj.to_csv(OUT / "duplicate_bsj_report.csv")

    group_cols = [g for g in GROUP_ORDER if g in set(meta_matrix["ad_status"])]
    crosstabs = {
        "batch_x_group": pd.crosstab(meta_matrix["batch"], meta_matrix["ad_status"])[group_cols],
        "sex_x_group": pd.crosstab(meta_matrix["sex"], meta_matrix["ad_status"])[group_cols],
    }
    for name, table in crosstabs.items():
        table.to_csv(OUT / f"{name}.csv")
    covariates = meta_matrix.groupby("ad_status").agg(
        n=("ad_status", "size"),
        age_median=("age_numeric", "median"),
        n_age_90plus=("age", lambda a: int((a == "90+").sum())),
        rqn_median=("rqn", "median"),
        rqn_min=("rqn", "min"),
        n_female=("sex", lambda s: int((s == "Female").sum())),
    ).reindex(group_cols)
    covariates.to_csv(OUT / "covariates_by_group.csv")
    meta_matrix.reset_index().to_csv(OUT / "metadata_for_matrix_samples.csv", index=False)

    detection = per_feature["detection_rate"]
    detection_bins = {
        "min_samples_detected": int(per_feature["n_detected"].min()),
        "detected_in_0_samples": int((per_feature["n_detected"] == 0).sum()),
        "detected_in_<10%": int((detection < 0.10).sum()),
        "detected_in_10-50%": int(((detection >= 0.10) & (detection < 0.50)).sum()),
        "detected_in_50-90%": int(((detection >= 0.50) & (detection < 0.90)).sum()),
        "detected_in_>=90%": int((detection >= 0.90).sum()),
    }

    # Plots
    plot_groups(meta_matrix, OUT / "fig1_group_batch_sex.png")
    plot_covariates(meta_matrix, OUT / "fig2_age_rqn_by_group.png")
    plot_expression(expr, meta_matrix["ad_status"], OUT / "fig3_expression_distributions.png")
    plot_feature_detection(expr, OUT / "fig4_feature_detection_rate.png")

    summary = {
        "run_at": datetime.now().isoformat(timespec="seconds"),
        "inputs": [str(SERIES_MATRIX.relative_to(ROOT)), str(EXPRESSION.relative_to(ROOT))],
        "versions": {
            "python": platform.python_version(),
            "pandas": pd.__version__, "numpy": np.__version__,
            "matplotlib": matplotlib.__version__, "seaborn": sns.__version__,
        },
        "series": {k: series.get(k, [""])[0] for k in ("title", "geo_accession", "platform_id", "status")},
        "processing_described_by_submitter": sorted(set(meta["data_processing"]))
            if "data_processing" in meta else [],
        "metadata": meta_summary,
        "expression": expr_summary,
        "feature_ids": id_summary,
        "feature_detection": detection_bins,
        "count_recovery": {
            "samples_all_values_integer_multiples": int((recovery["fraction_integer_multiples"] > 0.999).sum()),
            "min_fraction_integer_multiples": round(float(recovery["fraction_integer_multiples"].min()), 4),
            "implied_mapped_bases_billions_range": [round(float(recovery["implied_mapped_bases_billions"].min()), 2),
                                                    round(float(recovery["implied_mapped_bases_billions"].max()), 2)],
        },
    }
    # Collect every data_processing_N field the submitter wrote.
    proc_cols = [c for c in meta.columns if c.startswith("data_processing")]
    summary["processing_described_by_submitter"] = [meta[c].iloc[0] for c in proc_cols]
    (OUT / "inspection_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    sys.exit(main())
