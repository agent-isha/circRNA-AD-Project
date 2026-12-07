"""Stage 4 (part 1): recover counts, sample QC, feature QC + annotation, zero analysis.

Reads raw files and downloaded annotation; writes new files only (never overwrites inputs).
Run:  python3 scripts/02_clean_qc.py
Low-expression filtering is done next, in R/edgeR: scripts/03_filter_low_expression.R
"""

from __future__ import annotations

import gzip
import json
import re
from collections import defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE339279"
EXPRESSION = RAW / "GSE339279_totalRiboM_circrnaFPB_128samples.csv"
META_ALL = ROOT / "data" / "metadata" / "GSE339279_metadata_parsed_all_426_libraries.csv"
ANNO = ROOT / "data" / "annotation"
GTF = ANNO / "Homo_sapiens.GRCh38.108.gtf.gz"
REFSEQ = ANNO / "ncbiRefSeq.txt.gz"
INTER = ROOT / "data" / "intermediate"
OUT = ROOT / "results" / "quality_control" / "stage4_cleaning"

AD_GROUPS = ["AD", "AD_VaD", "AD_LBD"]
EXCLUDED_LABELS = {"Other": "diagnosis is neither AD nor control",
                   "NA": "diagnosis label missing"}
# GRCh38 pseudo-autosomal regions on chrY (present in both sexes, so useless for a sex check).
PAR_Y = [(10_000, 2_781_479), (56_887_902, 57_217_415)]
CIRC_ID = re.compile(r"^(?P<chrom>[^:]+):(?P<start>\d+)-(?P<end>\d+):(?P<strand>[+-]):(?P<tx>.+)$")


def read_csv_keep_na(path: Path, **kw) -> pd.DataFrame:
    """Read with keep_default_na=False so the diagnosis label 'NA' stays a string."""
    return pd.read_csv(path, keep_default_na=False, **kw)


# ---------- 1. counts ----------

def recover_counts(fpb: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """FPB = reads / mapped_bases * 1e9, so reads = FPB / (smallest nonzero FPB of that sample)."""
    unit = fpb.where(fpb > 0).min()
    counts = (fpb / unit).round().astype(int)
    max_err = float((counts * unit - fpb).abs().max().max())
    if max_err > 1e-6:
        raise ValueError(f"FPB is not an integer multiple of the unit (max error {max_err})")
    depth = pd.DataFrame({
        "fpb_unit": unit,
        "mapped_bases_billions": 1.0 / unit,
        "total_bsj_reads": counts.sum(),
    })
    depth.index.name = "sample"
    return counts, depth


# ---------- 2. samples ----------

def build_sample_table(meta_all: pd.DataFrame, samples: list[str], depth: pd.DataFrame) -> pd.DataFrame:
    total = meta_all[meta_all["library_type"] == "total RNA-Seq"].copy()
    total["library_name"] = total["library_name"].astype(str)
    total = total.set_index("library_name")
    meta = total.loc[samples, ["geo_accession", "donor_id", "ad_status", "age", "sex",
                               "batch", "rqn", "tissue", "organism_ch1"]].copy()
    meta.index.name = "sample"
    meta["age_90plus"] = meta["age"] == "90+"
    meta["age_numeric"] = pd.to_numeric(meta["age"].str.replace("+", "", regex=False))
    meta["rqn"] = pd.to_numeric(meta["rqn"])
    meta["group_primary"] = np.where(meta["ad_status"] == "Control", "Control",
                                     np.where(meta["ad_status"].isin(AD_GROUPS), "AD", ""))
    meta["group_pure_ad"] = np.where(meta["ad_status"] == "Control", "Control",
                                     np.where(meta["ad_status"] == "AD", "AD", ""))
    return meta.join(depth)


def sample_checks(meta: pd.DataFrame, meta_all: pd.DataFrame) -> dict:
    return {
        "duplicate_sample_ids": int(meta.index.duplicated().sum()),
        "duplicate_donors": int(meta["donor_id"].duplicated().sum()),
        "non_hippocampus": int((meta["tissue"] != "hippocampus").sum()),
        "non_human": int((meta["organism_ch1"] != "Homo sapiens").sum()),
        "empty_fields": {c: int((meta[c].astype(str).str.strip() == "").sum())
                         for c in ["ad_status", "age", "sex", "batch", "rqn"]},
        # The same donor must carry the same label in all three library types.
        "donors_with_inconsistent_labels_across_libraries": int(
            (meta_all.groupby("donor_id")[["ad_status", "sex", "age"]].nunique() > 1).any(axis=1).sum()),
        "label_values": sorted(meta["ad_status"].unique().tolist()),
    }


def excluded_samples(meta: pd.DataFrame, meta_all: pd.DataFrame) -> pd.DataFrame:
    rows = [{"sample": s, "geo_accession": r.geo_accession, "ad_status": r.ad_status,
             "stage": "Stage 4 (this script)", "reason": EXCLUDED_LABELS[r.ad_status],
             "approved_by_user": "yes (2026-11-19)"}
            for s, r in meta[meta["ad_status"].isin(EXCLUDED_LABELS)].iterrows()]
    total = meta_all[meta_all["library_type"] == "total RNA-Seq"]
    absent = total[~total["library_name"].astype(str).isin(meta.index)]
    rows += [{"sample": str(r.library_name), "geo_accession": r.geo_accession, "ad_status": r.ad_status,
              "stage": "before download (submitter)",
              "reason": "has metadata but no column in the GEO circRNA matrix; reason not stated on GEO",
              "approved_by_user": "n/a (not in data)"}
             for r in absent.itertuples()]
    return pd.DataFrame(rows)


def sex_check(counts: pd.DataFrame, feat: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    """Reads on male-specific chrY (outside PAR) per sample, compared with recorded sex."""
    on_y = (feat["chrom"] == "chrY")
    in_par = feat.apply(lambda r: any(a <= r.start and r.end <= b for a, b in PAR_Y), axis=1)
    y_ids = feat.index[on_y & ~in_par]
    result = meta[["sex"]].copy()
    result["chrY_nonPAR_reads"] = counts.loc[y_ids].sum()
    result["chrY_nonPAR_reads_per_10k_bsj"] = (result["chrY_nonPAR_reads"]
                                               / meta["total_bsj_reads"] * 1e4).round(2)
    result["n_chrY_nonPAR_features"] = len(y_ids)
    return result


# ---------- 3. features + annotation ----------

def parse_ids(ids: pd.Index) -> pd.DataFrame:
    feat = ids.to_series().str.extract(CIRC_ID)
    if feat.isna().any().any():
        raise ValueError("unparseable circRNA IDs: " + ", ".join(ids[feat.isna().any(axis=1)][:5]))
    feat["start"] = feat["start"].astype(int)
    feat["end"] = feat["end"].astype(int)
    feat["on_alt_contig"] = feat["chrom"].str.contains(r"_alt$|_random$|^chrUn", regex=True)
    # A suffix like "_2" after a complete accession marks a transcript mapped to several loci.
    # The accession itself (NM_001291345) also contains "_digits", so anchor on the full accession.
    parts = feat["tx"].str.extract(r"^(?P<base>ENST\d+\.\d+|[NX][MR]_\d+(?:\.\d+)?)(?:_(?P<suffix>\d+))?$")
    if parts["base"].isna().any():
        raise ValueError("unexpected transcript IDs: " + ", ".join(feat["tx"][parts["base"].isna()][:5]))
    feat["multi_locus_suffix"] = parts["suffix"].fillna("")
    feat["tx_base"] = parts["base"]
    feat["tx_source"] = np.where(feat["tx_base"].str.startswith("ENST"), "Ensembl", "RefSeq")
    feat.index.name = "circRNA_id"
    return feat


def load_ensembl(path: Path) -> tuple[pd.DataFrame, dict[str, tuple[set, set]]]:
    """Transcript table and exon boundaries (0-based starts, 1-based ends) from the Ensembl GTF."""
    attr = re.compile(r'(\w+) "([^"]*)"')
    tx_rows, exons = [], defaultdict(lambda: (set(), set()))
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("transcript", "exon"):
                continue
            a = dict(attr.findall(f[8]))
            tid = f"{a['transcript_id']}.{a.get('transcript_version', '')}"
            if f[2] == "transcript":
                tx_rows.append((tid, "chr" + f[0] if f[0] != "MT" else "chrM", int(f[3]) - 1, int(f[4]),
                                f[6], a.get("gene_id"), a.get("gene_name", ""), a.get("gene_biotype", ""),
                                a.get("transcript_biotype", "")))
            else:
                exons[tid][0].add(int(f[3]) - 1)
                exons[tid][1].add(int(f[4]))
    tx = pd.DataFrame(tx_rows, columns=["tx", "tx_chrom", "tx_start", "tx_end", "tx_strand",
                                        "gene_id", "gene_symbol", "gene_biotype", "tx_biotype"])
    return tx, dict(exons)


def load_refseq(path: Path) -> tuple[pd.DataFrame, dict[tuple[str, str], tuple[set, set]]]:
    """UCSC ncbiRefSeq table (0-based starts). Keyed by accession without version + chromosome."""
    cols = ["bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount",
            "exonStarts", "exonEnds", "score", "name2", "s1", "s2", "frames"]
    rs = pd.read_csv(path, sep="\t", header=None, names=cols, compression="gzip")
    rs["acc"] = rs["name"].str.replace(r"\.\d+$", "", regex=True)
    exons: dict[tuple[str, str], tuple[set, set]] = defaultdict(lambda: (set(), set()))
    for r in rs.itertuples():
        key = (r.acc, r.chrom)
        exons[key][0].update(int(x) for x in r.exonStarts.rstrip(",").split(","))
        exons[key][1].update(int(x) for x in r.exonEnds.rstrip(",").split(","))
    tx = rs.rename(columns={"chrom": "tx_chrom", "strand": "tx_strand", "txStart": "tx_start",
                            "txEnd": "tx_end", "name2": "gene_symbol"})
    # One accession can map to several loci on one chromosome; keep the widest span for the range check.
    tx = (tx.groupby(["acc", "tx_chrom"], as_index=False)
            .agg(tx_start=("tx_start", "min"), tx_end=("tx_end", "max"),
                 tx_strand=("tx_strand", "first"), gene_symbol=("gene_symbol", "first")))
    return tx, dict(exons)


def annotate(feat: pd.DataFrame) -> pd.DataFrame:
    ens_tx, ens_exons = load_ensembl(GTF)
    rs_tx, rs_exons = load_refseq(REFSEQ)
    ens_nover = ens_tx.assign(tx_nover=ens_tx["tx"].str.replace(r"\.\d+$", "", regex=True))

    rows = []
    for cid, f in feat.iterrows():
        hit, exon_sets, how = None, None, "not found"
        if f.tx_source == "Ensembl":
            m = ens_tx[ens_tx["tx"] == f.tx_base]
            if m.empty:  # version differs from v108
                m = ens_nover[ens_nover["tx_nover"] == f.tx_base.split(".")[0]]
                how = "Ensembl v108 (different version)" if not m.empty else how
            else:
                how = "Ensembl v108 exact"
            if not m.empty:
                hit = m.iloc[0]
                exon_sets = ens_exons.get(hit["tx"])
        else:
            m = rs_tx[(rs_tx["acc"] == f.tx_base) & (rs_tx["tx_chrom"] == f.chrom)]
            if not m.empty:
                hit, how = m.iloc[0], "RefSeq (UCSC ncbiRefSeq)"
                exon_sets = rs_exons.get((f.tx_base, f.chrom))
        row = {"circRNA_id": cid, "annotation_match": how}
        if hit is not None:
            row.update({
                "gene_symbol": hit["gene_symbol"],
                "gene_id": hit.get("gene_id", ""),
                "gene_biotype": hit.get("gene_biotype", ""),
                "strand_matches_host": hit["tx_strand"] == f.strand,
                "within_host_transcript": hit["tx_chrom"] == f.chrom
                                          and hit["tx_start"] <= f.start and f.end <= hit["tx_end"],
                "start_on_exon_start": bool(exon_sets) and f.start in exon_sets[0],
                "end_on_exon_end": bool(exon_sets) and f.end in exon_sets[1],
            })
        rows.append(row)
    return feat.join(pd.DataFrame(rows).set_index("circRNA_id"))


def excluded_features(feat: pd.DataFrame) -> pd.DataFrame:
    reasons = []
    for cid, f in feat.iterrows():
        if f.on_alt_contig:
            reasons.append((cid, "alternative-haplotype/unplaced contig; may duplicate a primary-assembly locus"))
        elif f.chrom == "chrY":
            reasons.append((cid, "chrY: encodes sex (cohort 75% male), not disease"))
    out = pd.DataFrame(reasons, columns=["circRNA_id", "reason"])
    out["stage"] = "Stage 4 feature QC"
    out["approved_by_user"] = "yes (2026-11-19)"
    return out


# ---------- 4. zeros ----------

def zero_analysis(counts: pd.DataFrame, meta: pd.DataFrame) -> tuple[dict, pd.DataFrame]:
    zero_frac = (counts == 0).mean()
    rho_depth = stats.spearmanr(zero_frac, meta.loc[zero_frac.index, "total_bsj_reads"])
    rho_bases = stats.spearmanr(zero_frac, meta.loc[zero_frac.index, "mapped_bases_billions"])
    rho_rqn = stats.spearmanr(zero_frac, meta.loc[zero_frac.index, "rqn"])
    grp = meta.loc[zero_frac.index, "group_primary"]
    mw = stats.mannwhitneyu(zero_frac[grp == "Control"], zero_frac[grp == "AD"])
    per_feat = pd.DataFrame({
        "zero_fraction": (counts == 0).mean(axis=1),
        "mean_count_when_detected": counts.where(counts > 0).mean(axis=1),
    })
    rho_feat = stats.spearmanr(per_feat["zero_fraction"], per_feat["mean_count_when_detected"])
    summary = {
        "n_missing_values": int(counts.isna().sum().sum()),
        "zero_fraction_overall": round(float((counts == 0).to_numpy().mean()), 4),
        "per_sample_zero_fraction_vs_total_bsj_reads_spearman": [round(rho_depth.statistic, 3), float(rho_depth.pvalue)],
        "per_sample_zero_fraction_vs_mapped_bases_spearman": [round(rho_bases.statistic, 3), float(rho_bases.pvalue)],
        "per_sample_zero_fraction_vs_rqn_spearman": [round(rho_rqn.statistic, 3), float(rho_rqn.pvalue)],
        "zero_fraction_median_control_vs_ad": [round(float(zero_frac[grp == "Control"].median()), 3),
                                               round(float(zero_frac[grp == "AD"].median()), 3)],
        "zero_fraction_control_vs_ad_mannwhitney_p": float(mw.pvalue),
        "per_feature_zero_fraction_vs_mean_detected_count_spearman": [round(rho_feat.statistic, 3), float(rho_feat.pvalue)],
    }
    return summary, per_feat


def plot_zeros(counts: pd.DataFrame, meta: pd.DataFrame, per_feat: pd.DataFrame, path: Path) -> None:
    zero_frac = (counts == 0).mean()
    m = meta.loc[zero_frac.index]
    colors = m["group_primary"].map({"Control": "#1f77b4", "AD": "#ff7f0e"})
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
    ax[0].scatter(m["total_bsj_reads"], zero_frac, c=colors, s=14)
    ax[0].set_xscale("log")
    ax[0].set_xlabel("total back-splice reads (log)")
    ax[0].set_ylabel("fraction of zeros in sample")
    ax[0].set_title("Zeros vs sequencing depth (blue=Control, orange=AD)")
    ax[1].scatter(m["rqn"], zero_frac, c=colors, s=14)
    ax[1].set_xlabel("RQN")
    ax[1].set_title("Zeros vs RNA quality")
    ax[2].scatter(per_feat["mean_count_when_detected"], per_feat["zero_fraction"], s=3, alpha=0.4)
    ax[2].set_xscale("log")
    ax[2].set_xlabel("mean reads when detected (log)")
    ax[2].set_ylabel("fraction of samples with 0")
    ax[2].set_title("Per circRNA: zeros vs abundance")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_sex_check(sex: pd.DataFrame, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(6, 4))
    for s, color in [("Female", "#d62728"), ("Male", "#1f77b4")]:
        v = sex.loc[sex["sex"] == s, "chrY_nonPAR_reads_per_10k_bsj"]
        ax.scatter(np.full(len(v), s) , v, alpha=0.6, color=color)
    ax.set_ylabel("chrY (non-PAR) reads per 10k back-splice reads")
    ax.set_title("Recorded sex vs chrY circRNA reads")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


# ---------- main ----------

def main() -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    INTER.mkdir(parents=True, exist_ok=True)

    fpb = pd.read_csv(EXPRESSION, index_col=0)
    fpb.index.name = "circRNA_id"
    meta_all = read_csv_keep_na(META_ALL, dtype=str)

    # 1. counts
    counts, depth = recover_counts(fpb)
    counts.to_csv(INTER / "01_bsj_counts_recovered_5296x128.csv")
    depth.to_csv(INTER / "01_sample_depth_128.csv")

    # 2. samples
    meta = build_sample_table(meta_all, counts.columns.tolist(), depth)
    checks = sample_checks(meta, meta_all)
    feat = parse_ids(counts.index)
    sex = sex_check(counts, feat, meta)
    sex.to_csv(OUT / "sex_check_chrY.csv")
    plot_sex_check(sex, OUT / "fig_sex_check_chrY.png")
    excl_s = excluded_samples(meta, meta_all)
    excl_s.to_csv(OUT / "excluded_samples_report.csv", index=False)
    keep_samples = meta.index[meta["group_primary"] != ""]
    meta_clean = meta.loc[keep_samples]
    meta_clean.to_csv(ROOT / "data" / "metadata" / "sample_metadata_clean_123.csv")

    # 3. features
    feat = annotate(feat)
    feat.to_csv(ANNO / "circRNA_annotation_5296.csv")
    excl_f = excluded_features(feat)
    excl_f.to_csv(OUT / "excluded_features_report_qc.csv", index=False)
    keep_features = feat.index.difference(excl_f["circRNA_id"], sort=False)
    counts_qc = counts.loc[keep_features, keep_samples]
    counts_qc.to_csv(INTER / f"02_bsj_counts_qc_{counts_qc.shape[0]}x{counts_qc.shape[1]}.csv")

    # 4. zeros (on the QC'd matrix)
    zero_summary, per_feat = zero_analysis(counts_qc, meta_clean)
    per_feat.to_csv(OUT / "per_feature_zero_analysis.csv")
    plot_zeros(counts_qc, meta_clean, per_feat, OUT / "fig_zero_analysis.png")

    kept = feat.loc[keep_features]
    summary = {
        "counts": {"max_reconstruction_error": float((counts * depth["fpb_unit"] - fpb).abs().max().max()),
                   "total_bsj_reads_range": [int(depth["total_bsj_reads"].min()), int(depth["total_bsj_reads"].max())]},
        "sample_checks": checks,
        "sex_check": {
            "female_chrY_reads_per_10k_max": float(sex.loc[sex.sex == "Female", "chrY_nonPAR_reads_per_10k_bsj"].max()),
            "male_chrY_reads_per_10k_min": float(sex.loc[sex.sex == "Male", "chrY_nonPAR_reads_per_10k_bsj"].min()),
            "n_chrY_nonPAR_features": int(sex["n_chrY_nonPAR_features"].iloc[0]),
        },
        "samples": {"before": int(counts.shape[1]), "after": int(len(keep_samples)),
                    "group_primary": meta_clean["group_primary"].value_counts().to_dict(),
                    "group_pure_ad": meta_clean.loc[meta_clean["group_pure_ad"] != "", "group_pure_ad"]
                        .value_counts().to_dict()},
        "features": {"before": int(counts.shape[0]), "after": int(len(keep_features)),
                     "excluded_by_reason": excl_f["reason"].value_counts().to_dict(),
                     "multi_locus_kept_flagged": int((kept["multi_locus_suffix"] != "").sum())},
        "annotation": {
            "match_type": feat["annotation_match"].value_counts().to_dict(),
            "kept_features_without_gene_symbol": int(kept["gene_symbol"].fillna("").eq("").sum()),
            "kept_strand_mismatch": int((kept["strand_matches_host"] == False).sum()),  # noqa: E712
            "kept_outside_host_transcript": int((kept["within_host_transcript"] == False).sum()),  # noqa: E712
            "kept_both_ends_on_exon_boundaries": int((kept["start_on_exon_start"] & kept["end_on_exon_end"]).sum()),
            "kept_unique_host_genes": int(kept["gene_symbol"].nunique()),
            "kept_host_gene_biotypes": kept["gene_biotype"].replace("", "RefSeq (n/a)").fillna("unmatched")
                .value_counts().to_dict(),
            "kept_max_circRNAs_per_host_gene": int(kept["gene_symbol"].value_counts().max()),
        },
        "zeros": zero_summary,
    }
    (OUT / "stage4_part1_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
