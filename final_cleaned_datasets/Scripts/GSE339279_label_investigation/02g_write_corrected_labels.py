"""Stage 4: write corrected GSE339279 sample labels as NEW files (originals untouched).

Evidence (scripts 02b, 02c, 02d, 02e):
  * Sex from 4 processed files AND from the raw reads filed under each GSM agree with one
    another (raw reads vs processed: 142/142). The GEO/BioSample sex disagrees for 34 donors,
    and in all 34 the raw reads side with the processed files. So each data column is the
    library its name says; the GEO characteristics are attached to the wrong GSMs.
  * A two-break shift (0 / +1 / +2 in library-ID order) explains sex for every assignable
    library and is the best shift for RQN in every segment.
Assumption (cannot be tested from the data): the whole characteristics row moved, so
diagnosis, age and batch move with sex and RQN. Batch and age were checked (02f) but carry
too little signal to confirm or refute this.

Rules:
  * Segment 1 (shift 0): labels unchanged.
  * Segments 2-3: every field taken from the metadata row the shift points to.
  * Libraries within the break-point uncertainty (02c, +/- 3 positions): "unassigned";
    excluded from labelled analyses. The library at each break has no metadata row at all.

Outputs (data/metadata/):
  GSE339279_labels_corrected_142_total_RNA.csv   one row per library: original + corrected fields
  sample_metadata_corrected_circ128.csv          the 128 circRNA-matrix samples with analysis group
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
QC = ROOT / "results" / "quality_control" / "stage4_cleaning"
META = ROOT / "data" / "metadata"
RAW = ROOT / "data" / "raw" / "GSE339279"
AD_LABELS = {"AD", "AD_VaD", "AD_LBD"}


def analysis_group(status: str, assigned: bool) -> str:
    if not assigned:
        return "unassigned (break point)"
    if status == "Control":
        return "Control"
    return "AD" if status in AD_LABELS else f"excluded ({status or 'missing'})"


def main() -> None:
    meta = pd.read_csv(META / "GSE339279_metadata_parsed_all_426_libraries.csv", keep_default_na=False, dtype=str)
    meta = meta[meta["library_type"] == "total RNA-Seq"].set_index("geo_accession")
    prop = pd.read_csv(QC / "PROPOSED_corrected_label_mapping.csv", keep_default_na=False, dtype=str)
    reads = pd.read_csv(QC / "raw_read_sex_comparison.csv", keep_default_na=False, dtype=str).set_index("library_name")

    rows = []
    for _, p in prop.iterrows():
        own = meta[meta["library_name"] == p["library_name"]].iloc[0]
        src = meta.loc[p["proposed_metadata_from_gsm"]]
        assigned = p["ambiguous_near_breakpoint"] != "True"
        status = ("unchanged (segment 1)" if p["proposed_shift"] == "0" and assigned else
                  "unassigned (break point)" if not assigned else f"corrected (shift +{p['proposed_shift']})")
        rows.append({
            "library_name": p["library_name"], "geo_accession_of_data": own.name,
            "run_accession": reads.at[p["library_name"], "run_accession"],
            "label_status": status, "shift": int(p["proposed_shift"]),
            "metadata_taken_from_gsm": src.name if assigned else "",
            **{f"geo_{f}": own[f] for f in ("ad_status", "sex", "age", "rqn", "batch")},
            **{f"corrected_{f}": (src[f] if assigned else "") for f in ("ad_status", "sex", "age", "rqn", "batch")},
            "sex_from_raw_reads": reads.at[p["library_name"], "reads_sex"],
            "analysis_group": analysis_group(src["ad_status"], assigned),
        })
    t = pd.DataFrame(rows)
    assigned = t["label_status"] != "unassigned (break point)"
    assert (t.loc[assigned, "corrected_sex"] == t.loc[assigned, "sex_from_raw_reads"]).all(), "corrected sex must match reads"
    t.to_csv(META / "GSE339279_labels_corrected_142_total_RNA.csv", index=False)

    circ_cols = list(pd.read_csv(RAW / "GSE339279_totalRiboM_circrnaFPB_128samples.csv", nrows=0).columns[1:])
    circ = t.set_index("library_name").loc[circ_cols].reset_index()
    circ.to_csv(META / "sample_metadata_corrected_circ128.csv", index=False)

    geo_group = circ["geo_ad_status"].map(lambda s: analysis_group(s, True))
    summary = {
        "libraries": len(t), "label_status": t["label_status"].value_counts().to_dict(),
        "corrected_sex_matches_raw_reads_assigned": f"{int(assigned.sum())}/{int(assigned.sum())}",
        "circ128_groups_geo_as_published": geo_group.value_counts().to_dict(),
        "circ128_groups_corrected": circ["analysis_group"].value_counts().to_dict(),
        "circ128_diagnosis_changed_among_assigned": int(((circ["geo_ad_status"] != circ["corrected_ad_status"])
                                                         & (circ["label_status"] != "unassigned (break point)")).sum()),
        "circ128_group_flips_among_assigned": int(((geo_group != circ["analysis_group"])
                                                   & (circ["label_status"] != "unassigned (break point)")).sum()),
    }
    (QC / "corrected_labels_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
