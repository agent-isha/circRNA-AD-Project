"""06: final circRNA annotation tables for both datasets, and assembly of the cleaning logs.

GSE339279 (GRCh38): parsed from the submitter IDs chrom:start-end:strand:transcript and the
  Stage 4 annotation (Ensembl v108 / UCSC ncbiRefSeq hg38). Strand is the one CLEAR reports in
  the ID (taken from its host transcript); it is checked against the host gene, not inferred.
  The 0-based start convention is supported by both back-splice ends lying exactly on exon
  boundaries for most circRNAs.
GSE218203 (hg19 in the source IDs): annotation from scripts/GSE218203/03 (strand and host gene
  only when both ends sit on exon boundaries of the same gene) joined with the hg19 -> hg38
  liftover from scripts/GSE218203/07 (re-run here).
Nothing is invented: unknown values stay "unknown"/empty and are flagged. No circRNA is removed
here because its host gene is unknown. Original IDs are kept; matrices are not merged.

Outputs: final_cleaned_datasets/<dataset>/<dataset>_circRNA_annotations.csv and
         <dataset>_cleaning_log.csv (all log parts in the required column format).
"""

from __future__ import annotations

import json

import numpy as np
import pandas as pd

from final_common import ANNOT_339, INTER, LOG_COLUMNS, OUT_218, OUT_339, PROCESSED_218, ensure_dirs, log_rows
from run_steps import run


def annotate_339() -> pd.DataFrame:
    a = pd.read_csv(ANNOT_339, keep_default_na=False)
    fq = pd.read_csv(OUT_339 / "GSE339279_feature_QC.csv", keep_default_na=False).set_index("circRNA_id")
    t = pd.DataFrame({
        "Original_ID": a["circRNA_id"], "Chromosome": a["chrom"], "Start": a["start"], "End": a["end"],
        "Strand": a["strand"], "Strand_source": "submitter ID (CLEAR, from host transcript)",
        "Genome_Assembly": "GRCh38", "Coordinate_Convention": "Start 0-based (BED), End 1-based; as in source ID",
        "Span_bp": a["end"] - a["start"],
        "Host_Transcript": a["tx"], "Host_Transcript_Source": a["tx_source"],
        "Host_Gene_Symbol": a["gene_symbol"].replace("", "unknown"), "Host_Gene_ID": a["gene_id"].replace("", "unknown"),
        "Host_Gene_Biotype": a["gene_biotype"].replace("", "unknown"), "Annotation_Match": a["annotation_match"],
        "Both_ends_on_exon_boundaries": (a["start_on_exon_start"].astype(str) == "True") & (a["end_on_exon_end"].astype(str) == "True"),
        "Strand_matches_host": a["strand_matches_host"], "Within_host_transcript": a["within_host_transcript"],
    })
    dup = t.duplicated(["Chromosome", "Start", "End"], keep=False)
    flags = []
    for i, r in t.iterrows():
        f = []
        if str(a.at[i, "on_alt_contig"]) == "True":
            f.append("alt_contig")
        if r["Chromosome"] == "chrY":
            f.append("chrY")
        if a.at[i, "multi_locus_suffix"]:
            f.append("multi_locus_transcript_suffix")
        if dup[i]:
            f.append("duplicate_coordinates")
        if r["Annotation_Match"] == "not found":
            f.append("host_transcript_not_found")
        if r["Host_Gene_Symbol"] == "unknown" and r["Annotation_Match"] != "not found":
            f.append("host_gene_without_symbol")
        if str(r["Strand_matches_host"]) == "False":
            f.append("strand_differs_from_host")
        if str(r["Within_host_transcript"]) == "False":
            f.append("outside_host_transcript")
        if not r["Both_ends_on_exon_boundaries"]:
            f.append("not_both_ends_on_exon_boundaries")
        flags.append(";".join(f))
    t["Flags"] = flags
    for v in ("A", "B"):
        t[f"Retained_version_{v}"] = fq.loc[t["Original_ID"], f"Retained_version_{v}"].to_numpy()
        t[f"Removal_reason_version_{v}"] = fq.loc[t["Original_ID"], f"Removal_reason_version_{v}"].to_numpy()
    return t


def annotate_218() -> pd.DataFrame:
    run("07_liftover_hg38.py")
    a = pd.read_csv(PROCESSED_218 / "GSE218203_circRNA_annotations.csv", keep_default_na=False)
    lift = pd.read_csv(PROCESSED_218 / "GSE218203_circRNA_hg38_liftover.csv", keep_default_na=False)
    a = a.rename(columns={"Chromosome": "Chromosome_hg19", "Start": "Start_hg19", "End": "End_hg19",
                          "Host_Gene": "Host_Gene_hg19_RefSeq"})
    keep = ["Original_ID", "Liftover_Status", "Liftover_Note", "hg38_ID_Rule", "hg38_ID", "hg38_Chromosome",
            "hg38_Start", "hg38_End", "hg38_Host_Gene_Ensembl", "hg38_Host_Gene_RefSeq"]
    t = a.merge(lift[keep], on="Original_ID", how="left", validate="one_to_one")
    no38 = t["hg38_ID"] == ""
    t[["hg38_Chromosome", "hg38_Start", "hg38_End"]] = t[["hg38_Chromosome", "hg38_Start", "hg38_End"]].astype(object)
    t.loc[no38, ["hg38_Chromosome", "hg38_Start", "hg38_End"]] = ""
    t.loc[no38, "Flags"] = (t.loc[no38, "Flags"] + ";no_hg38_ID").str.strip(";")
    t.loc[t["Host_Gene_hg19_RefSeq"] == "unknown", "Flags"] = (
        t.loc[t["Host_Gene_hg19_RefSeq"] == "unknown", "Flags"] + ";host_gene_unknown").str.strip(";")
    return t


def assemble_logs() -> dict:
    out = {}
    parts = {"GSE339279": [INTER / "GSE339279_final" / f for f in ("log_02.csv", "log_03.csv")],
             "GSE218203": [INTER / "GSE218203_final" / f for f in ("log_04.csv", "log_05.csv", "log_06.csv")]}
    for ds, files in parts.items():
        log = pd.concat([pd.read_csv(f, keep_default_na=False) for f in files], ignore_index=True)[LOG_COLUMNS]
        folder = OUT_339 if ds == "GSE339279" else OUT_218
        log.to_csv(folder / f"{ds}_cleaning_log.csv", index=False)
        out[ds] = log["Operation"].value_counts().to_dict()
    return out


def main() -> None:
    ensure_dirs()
    t339 = annotate_339()
    t339.to_csv(OUT_339 / "GSE339279_circRNA_annotations.csv", index=False)
    t218 = annotate_218()
    t218.to_csv(OUT_218 / "GSE218203_circRNA_annotations.csv", index=False)

    lifted = t218[t218["hg38_ID"] != ""]
    log06 = pd.concat([
        log_rows(t218.loc[t218["hg38_ID"] == "", "Original_ID"], "GSE218203", "annotation: no hg38 ID",
                 t218.loc[t218["hg38_ID"] == "", "Liftover_Note"].replace("", "span changed; ends not on hg38 exon boundaries"),
                 "hg19 coordinates", "no hg38_ID (kept in matrix)"),
        log_rows(["all circRNAs"], "GSE218203", "annotation: hg19 -> hg38 liftover (added columns only)",
                 "UCSC hg19ToHg38 chain; rules U1 + P1", f"{len(t218)} hg19 IDs", f"{len(lifted)} with hg38_ID"),
    ], ignore_index=True)
    (INTER / "GSE218203_final").mkdir(parents=True, exist_ok=True)
    log06.to_csv(INTER / "GSE218203_final" / "log_06.csv", index=False)

    def flag_counts(s: pd.Series) -> dict:
        return pd.Series([f for x in s for f in x.split(";") if f]).value_counts().to_dict()

    summary = {
        "GSE339279": {"features": len(t339), "assembly": "GRCh38",
                      "both_ends_on_exon_boundaries": int(t339["Both_ends_on_exon_boundaries"].sum()),
                      "host_gene_symbol_known": int((t339["Host_Gene_Symbol"] != "unknown").sum()),
                      "unique_host_gene_symbols": int(t339.loc[t339["Host_Gene_Symbol"] != "unknown", "Host_Gene_Symbol"].nunique()),
                      "unique_host_gene_ids_ensembl": int(t339.loc[t339["Host_Gene_ID"] != "unknown", "Host_Gene_ID"].nunique()),
                      "strand_values": t339["Strand"].value_counts().to_dict(), "flags": flag_counts(t339["Flags"])},
        "GSE218203": {"features": len(t218), "assembly": "hg19 in source IDs; hg38 IDs added",
                      "strand_values": t218["Strand"].value_counts().to_dict(),
                      "host_gene_known_hg19": int((t218["Host_Gene_hg19_RefSeq"] != "unknown").sum()),
                      "with_hg38_ID": int(len(lifted)), "flags": flag_counts(t218["Flags"])},
        "cleaning_log_operations": assemble_logs(),
    }
    (OUT_339 / "qc_figures_and_tables" / "annotation_summary.json").write_text(json.dumps(summary["GSE339279"], indent=2))
    (OUT_218 / "qc_figures_and_tables" / "annotation_summary.json").write_text(json.dumps(summary["GSE218203"], indent=2))
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
