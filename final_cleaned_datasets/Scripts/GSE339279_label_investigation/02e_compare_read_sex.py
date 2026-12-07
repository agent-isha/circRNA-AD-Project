"""Stage 4 QC: compare sex from raw reads (02d) with GEO labels, processed files and the proposed mapping.

Read-based call per run (thresholds fixed before looking at the comparison):
  Male    if chrY_fraction >= 0.8      Female if chrY_fraction <= 0.2
  else "ambiguous"; also "ambiguous" if fewer than MIN_MARKER_READS marker reads.

Writes:
  results/quality_control/stage4_cleaning/raw_read_sex_comparison.csv
  results/quality_control/stage4_cleaning/raw_read_sex_summary.json
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
QC = ROOT / "results" / "quality_control" / "stage4_cleaning"
MIN_MARKER_READS = 20


def call_sex(xist: int, chry: int) -> str:
    total = xist + chry
    if total < MIN_MARKER_READS:
        return "ambiguous"
    frac = chry / total
    return "Male" if frac >= 0.8 else "Female" if frac <= 0.2 else "ambiguous"


def agreement(a: pd.Series, b: pd.Series) -> dict:
    ok = (a != "ambiguous") & (b != "ambiguous") & (a != "") & (b != "")
    return {"compared": int(ok.sum()), "agree": int((a[ok] == b[ok]).sum()), "disagree": int((a[ok] != b[ok]).sum())}


def main() -> None:
    reads = pd.read_csv(QC / "raw_read_sex_check.csv", dtype={"library_name": str})
    reads = reads.drop_duplicates("library_name", keep="last").set_index("library_name")
    reads["reads_sex"] = [call_sex(x, y) for x, y in zip(reads["xist_reads"], reads["chrY_reads"])]

    proc = pd.read_csv(QC / "sex_concordance_all_sources.csv", dtype={"library_name": str}, keep_default_na=False)
    proc = proc.set_index("library_name")
    prop = pd.read_csv(QC / "PROPOSED_corrected_label_mapping.csv", dtype={"library_name": str}, keep_default_na=False)
    prop = prop.set_index("library_name")

    t = reads.join(proc[[c for c in proc.columns if c.endswith("_sex")]]).join(
        prop[["sorted_position", "proposed_shift", "ambiguous_near_breakpoint", "proposed_sex", "proposed_metadata_from_gsm"]])
    t = t.sort_values("library_name", key=lambda s: s.astype(int))
    t.to_csv(QC / "raw_read_sex_comparison.csv")

    sources = {"GEO label": "geo_sex", "processed total linear": "total_linear_sex",
               "processed polyA+ linear": "polyAplus_linear_sex", "processed total circRNA": "total_circ_sex",
               "processed polyA- circRNA": "polyAminus_circ_sex", "proposed corrected label": "proposed_sex"}
    geo_discordant = (t["geo_sex"] != t["total_linear_sex"]) & (t["total_linear_sex"] != "")
    summary = {
        "runs_checked": len(t),
        "read_calls": t["reads_sex"].value_counts().to_dict(),
        "marker_reads_median": int((t["xist_reads"] + t["chrY_reads"]).median()),
        "reads_vs": {name: agreement(t["reads_sex"], t[col].fillna("")) for name, col in sources.items() if col in t},
        "among_GEO_vs_processed_discordant": {
            "n": int(geo_discordant.sum()),
            "reads_agree_with_GEO": int((geo_discordant & (t["reads_sex"] == t["geo_sex"])).sum()),
            "reads_agree_with_processed": int((geo_discordant & (t["reads_sex"] == t["total_linear_sex"])).sum()),
        },
        "by_proposed_segment": {
            str(s): agreement(g["reads_sex"], g["geo_sex"]) for s, g in t.groupby("proposed_shift", dropna=False)},
        "thresholds": {"male_if_chrY_fraction_>=": 0.8, "female_if_<=": 0.2, "min_marker_reads": MIN_MARKER_READS},
    }
    (QC / "raw_read_sex_summary.json").write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
