"""Stage 4 QC: are GEO metadata rows attached to the right expression columns?

Evidence 1: sex inferred from the data (XIST / chrY genes) vs recorded sex, under
           "metadata row i describes data column i + shift" for libraries sorted by ID.
Evidence 2: recorded RQN vs RQN predicted from linear-expression PCs (5-fold CV),
           per segment and shift.
Output: a PROPOSED corrected mapping. It is not applied anywhere until the user decides.

Run after 02b_sex_concordance.py:  python3 scripts/02c_label_alignment_check.py
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import KFold, cross_val_predict

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "GSE339279"
OUT = ROOT / "results" / "quality_control" / "stage4_cleaning"
META_ALL = ROOT / "data" / "metadata" / "GSE339279_metadata_parsed_all_426_libraries.csv"
SEX_TABLE = OUT / "sex_concordance_all_sources.csv"
SEED = 0
SHIFTS = [-1, 0, 1, 2, 3]
# Positions (0-based, in ID-sorted order) where samples are within the breakpoint
# uncertainty that sex alone cannot resolve; these stay unassigned.
AMBIGUITY_MARGIN = 3


def load_inputs() -> tuple[list[str], pd.DataFrame, np.ndarray]:
    meta = pd.read_csv(META_ALL, keep_default_na=False, dtype=str)
    meta = meta[meta["library_type"] == "total RNA-Seq"].set_index("library_name")
    order = sorted(meta.index, key=int)
    meta = meta.loc[order]
    sex = pd.read_csv(SEX_TABLE, keep_default_na=False, dtype={"library_name": str}).set_index("library_name")
    meta["inferred_sex"] = sex.loc[order, "total_linear_sex"]
    tpm = pd.read_csv(RAW / "GSE339279_totalRiboM_linearTPM_142samples.csv.gz", index_col=0)[order]
    x = np.log2(tpm[tpm.mean(axis=1) > 1] + 1).T
    z = (x - x.mean()) / x.std().replace(0, 1)
    pcs = PCA(10, random_state=SEED).fit_transform(z)
    return order, meta, pcs


def sex_agreement(meta: pd.DataFrame, shift: int, rows: range) -> tuple[int, int]:
    rec, inf = meta["sex"].to_numpy(), meta["inferred_sex"].to_numpy()
    pairs = [(i, i + shift) for i in rows if 0 <= i + shift < len(meta)]
    return sum(rec[i] == inf[j] for i, j in pairs), len(pairs)


def rqn_fit(meta: pd.DataFrame, pcs: np.ndarray, shift: int, rows: range) -> float:
    rqn = meta["rqn"].astype(float).to_numpy()
    pairs = [(i, i + shift) for i in rows if 0 <= i + shift < len(meta)]
    y = rqn[[i for i, _ in pairs]]
    x = pcs[[j for _, j in pairs]]
    pred = cross_val_predict(LinearRegression(), x, y, cv=KFold(5, shuffle=True, random_state=SEED))
    return float(np.corrcoef(pred, y)[0, 1])


def best_breakpoints(meta: pd.DataFrame) -> list[dict]:
    """Shift 0 before b1, +1 on [b1, b2), +2 from b2. Score = agreements - mismatches."""
    rec, inf, n = meta["sex"].to_numpy(), meta["inferred_sex"].to_numpy(), len(meta)
    results = []
    for b1 in range(1, n):
        for b2 in range(b1 + 1, n):
            agree = mismatch = 0
            for j in range(n):
                i = j - (0 if j < b1 else 1 if j < b2 else 2)
                if j in (b1, b2):  # the data column at each break has no metadata row of its own
                    continue
                agree += rec[i] == inf[j]
                mismatch += rec[i] != inf[j]
            results.append({"b1": b1, "b2": b2, "agree": int(agree), "mismatch": int(mismatch)})
    results.sort(key=lambda r: (r["agree"] - r["mismatch"]), reverse=True)
    return results


def proposed_mapping(order: list[str], meta: pd.DataFrame, b1: int, b2: int,
                     b1_range: tuple[int, int], b2_range: tuple[int, int]) -> pd.DataFrame:
    rows = []
    for j, lib in enumerate(order):
        shift = 0 if j < b1 else 1 if j < b2 else 2
        i = j - shift
        ambiguous = (b1_range[0] - AMBIGUITY_MARGIN <= j <= b1_range[1] + AMBIGUITY_MARGIN
                     or b2_range[0] - AMBIGUITY_MARGIN <= j <= b2_range[1] + AMBIGUITY_MARGIN)
        src = meta.iloc[i]
        rows.append({
            "library_name": lib, "sorted_position": j, "proposed_shift": shift,
            "ambiguous_near_breakpoint": ambiguous,
            "geo_ad_status": meta.iloc[j]["ad_status"], "geo_sex": meta.iloc[j]["sex"],
            "proposed_metadata_from_gsm": src["geo_accession"],
            "proposed_ad_status": src["ad_status"], "proposed_sex": src["sex"],
            "proposed_age": src["age"], "proposed_rqn": src["rqn"], "proposed_batch": src["batch"],
            "inferred_sex_from_data": meta.iloc[j]["inferred_sex"],
        })
    return pd.DataFrame(rows)


def plot_evidence(meta: pd.DataFrame, path: Path) -> None:
    rec, inf, n = meta["sex"].to_numpy(), meta["inferred_sex"].to_numpy(), len(meta)
    fig, ax = plt.subplots(figsize=(14, 2.8))
    for row, shift in enumerate([0, 1, 2]):
        for i in range(n):
            j = i + shift
            if j < n:
                ax.add_patch(plt.Rectangle((j, row), 1, 0.8,
                                           color="#4C72B0" if rec[i] == inf[j] else "#DD8452"))
    ax.set_xlim(0, n)
    ax.set_ylim(0, 3)
    ax.set_yticks([0.4, 1.4, 2.4], ["offset 0", "offset +1", "offset +2"])
    ax.set_xlabel("data column (libraries sorted by ID)")
    ax.set_title("Recorded sex vs sex inferred from data (blue = agree, orange = disagree)")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main() -> None:
    order, meta, pcs = load_inputs()
    n = len(order)
    breaks = best_breakpoints(meta)
    top = [b for b in breaks if (b["agree"] - b["mismatch"]) == (breaks[0]["agree"] - breaks[0]["mismatch"])]
    b1_range = (min(b["b1"] for b in top), max(b["b1"] for b in top))
    b2_range = (min(b["b2"] for b in top), max(b["b2"] for b in top))
    b1, b2 = b1_range[1], b2_range[0]

    segments = {"segment_1": range(0, b1), "segment_2": range(b1, b2), "segment_3": range(b2, n)}
    evidence = {
        name: {f"shift_{s}": {"sex_agree": "%d/%d" % sex_agreement(meta, s, rows),
                              "rqn_cv_r": round(rqn_fit(meta, pcs, s, rows), 3)} for s in SHIFTS}
        for name, rows in segments.items()
    }
    mapping = proposed_mapping(order, meta, b1, b2, b1_range, b2_range)
    mapping.to_csv(OUT / "PROPOSED_corrected_label_mapping.csv", index=False)
    plot_evidence(meta, OUT / "fig_label_alignment_sex.png")

    circ_cols = set(pd.read_csv(RAW / "GSE339279_totalRiboM_circrnaFPB_128samples.csv", nrows=0).columns[1:])
    in_circ = mapping[mapping["library_name"].isin(circ_cols)]
    to_group = lambda s: s.map(lambda v: "Control" if v == "Control" else
                                ("AD" if v in ("AD", "AD_VaD", "AD_LBD") else "excluded"))
    unamb = in_circ[~in_circ["ambiguous_near_breakpoint"]]
    summary = {
        "geo_as_published_sex_mismatches": int((meta["sex"] != meta["inferred_sex"]).sum()),
        "best_model": {"b1_sorted_position_range": b1_range, "b2_sorted_position_range": b2_range,
                       "b1_library_range": [order[b1_range[0]], order[b1_range[1]]],
                       "b2_library_range": [order[b2_range[0]], order[b2_range[1]]],
                       "agree": top[0]["agree"], "mismatch": top[0]["mismatch"]},
        "evidence_by_segment": evidence,
        "circ_matrix_effect": {
            "n_samples": int(len(in_circ)),
            "diagnosis_label_changes": int((in_circ["geo_ad_status"] != in_circ["proposed_ad_status"]).sum()),
            "control_ad_flips_unambiguous": int((to_group(unamb["geo_ad_status"]) != to_group(unamb["proposed_ad_status"])).sum()),
            "groups_geo_as_published": to_group(in_circ["geo_ad_status"]).value_counts().to_dict(),
            "groups_proposed_excluding_ambiguous": to_group(unamb["proposed_ad_status"]).value_counts().to_dict(),
            "n_ambiguous": int(in_circ["ambiguous_near_breakpoint"].sum()),
        },
    }
    (OUT / "label_alignment_summary.json").write_text(json.dumps(summary, indent=2, default=str))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
