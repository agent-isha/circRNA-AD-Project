"""Step 7 (approved U1): lift GSE218203 circRNA coordinates from hg19 to hg38.

Rules (approved):
  * U1: hg38_ID is assigned when both ends lift through the same chain on the + strand with
    the span unchanged (status "lifted"; see liftover.py).
  * P1: a "span_changed" circRNA (both ends lift exactly, but the builds differ by an indel
    inside it) also gets an hg38_ID when both hg38 ends sit on exon boundaries of one gene
    (Ensembl v108 or UCSC ncbiRefSeq hg38). The exon match is the evidence that the ends are right.
Everything else stays in the table with a reason and no hg38_ID. Column hg38_ID_Rule says which
rule applied.

Independent check that the liftover is right: in hg19 ~95% of IDs had both ends on exon
boundaries of the same gene. If the lifted coordinates are correct, a similar share should
now match hg38 exon boundaries (Ensembl v108 and UCSC ncbiRefSeq hg38), and the hg38 host
gene should agree with the hg19 host gene.

This step only adds a coordinate mapping table. Expression matrices keep their original IDs;
nothing is matched to another dataset here.

Outputs:
  data/processed/GSE218203/GSE218203_circRNA_hg38_liftover.csv
  results/quality_control/GSE218203/07_liftover/liftover_summary.json
"""

from __future__ import annotations

import importlib
import json

import pandas as pd

from common import ANNOTATION, INTER, PROCESSED, QC, REFSEQ_FILE, ensure_dirs, write_log
from liftover import lift_interval, read_chain

ann_mod = importlib.import_module("03_annotate_circrnas")

CHAIN_FILE = ANNOTATION / "liftover" / "hg19ToHg38.over.chain.gz"
OUT = QC / "07_liftover"
CDR1AS_CANDIDATE = "chrX_139865339_139866824"


def hg38_host(ann_obj, chrom: str, start0: int, end: int) -> str:
    hits = ann_mod.same_gene_hits(ann_obj, chrom, start0, end)
    return ";".join(sorted({h[1] for h in hits})) if hits else ""


def overlapping_genes(spans: pd.DataFrame, chrom: str, start0: int, end: int) -> str:
    g = spans[(spans["chrom"] == chrom) & (spans["start0"] < end) & (spans["end"] > start0)]
    return ";".join(sorted({f"{n}({s})" for n, s in zip(g["name"], g["strand"])}))


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    hg19 = pd.read_csv(PROCESSED / "GSE218203_circRNA_annotations.csv", keep_default_na=False)
    chain = read_chain(CHAIN_FILE)

    lifted = pd.DataFrame([lift_interval(chain, c, s, e) for c, s, e in
                           zip(hg19["Chromosome"], hg19["Start"], hg19["End"])])
    t = pd.concat([hg19[["Original_ID", "Chromosome", "Start", "End", "Strand", "Host_Gene",
                         "Retained_in_cleaned_matrix"]].rename(columns={
                             "Chromosome": "hg19_Chromosome", "Start": "hg19_Start", "End": "hg19_End",
                             "Strand": "Strand_from_hg19", "Host_Gene": "hg19_Host_Gene_RefSeq"}),
                   lifted.rename(columns={"status": "Liftover_Status", "new_chrom": "hg38_Chromosome",
                                          "new_start": "hg38_Start", "new_end": "hg38_End",
                                          "reason": "Liftover_Note"})], axis=1)
    ok = t["Liftover_Status"] == "lifted"
    span = t["Liftover_Status"] == "span_changed"
    has_coords = ok | span

    ensembl = ann_mod.load_ensembl_hg38()
    refseq38 = ann_mod.load_ucsc_refseq(REFSEQ_FILE, "hg38")
    for label, a in [("Ensembl", ensembl), ("RefSeq", refseq38)]:
        t[f"hg38_Host_Gene_{label}"] = [hg38_host(a, c, s, e) if k else "" for k, c, s, e in
                                         zip(has_coords, t["hg38_Chromosome"], t["hg38_Start"], t["hg38_End"])]
    on_exons38 = (t["hg38_Host_Gene_Ensembl"] != "") | (t["hg38_Host_Gene_RefSeq"] != "")
    p1 = span & on_exons38
    accepted = ok | p1
    t["hg38_ID_Rule"] = ""
    t.loc[ok, "hg38_ID_Rule"] = "U1: exact, span unchanged"
    t.loc[p1, "hg38_ID_Rule"] = "P1: span changed, both hg38 ends on exon boundaries of one gene"
    t["hg38_ID"] = ""
    t.loc[accepted, "hg38_ID"] = (t.loc[accepted, "hg38_Chromosome"] + ":" + t.loc[accepted, "hg38_Start"].astype(str)
                                  + "-" + t.loc[accepted, "hg38_End"].astype(str))
    t.to_csv(PROCESSED / "GSE218203_circRNA_hg38_liftover.csv", index=False)

    # validation (lifted set): exon-boundary match rate before vs after, and host-gene agreement (RefSeq both builds)
    had19 = (t["hg19_Host_Gene_RefSeq"] != "unknown") & ok
    has38 = (t["hg38_Host_Gene_RefSeq"] != "") & ok
    both = had19 & has38
    dup = t.loc[accepted].duplicated(["hg38_Chromosome", "hg38_Start", "hg38_End"], keep=False).sum()

    delta = (t["hg38_End"] - t["hg38_Start"]) - (t["hg19_End"] - t["hg19_Start"])
    in_clean = t["Retained_in_cleaned_matrix"].astype(str).eq("True")
    cdr = t.loc[t["Original_ID"] == CDR1AS_CANDIDATE].iloc[0]
    cdr_overlap = overlapping_genes(ensembl.spans, cdr["hg38_Chromosome"], int(cdr["hg38_Start"]), int(cdr["hg38_End"]))

    def n(mask) -> int:
        return int(mask.sum())

    summary = {
        "chain_file": "UCSC hg19ToHg38.over.chain.gz",
        "n_features": len(t),
        "hg38_ID_assigned": n(accepted), "hg38_ID_assigned_in_cleaned_matrix": n(accepted & in_clean),
        "by_rule": {"U1_exact": n(ok), "P1_span_changed_on_exons": n(p1)},
        "no_hg38_ID": n(~accepted), "no_hg38_ID_in_cleaned_matrix": n(~accepted & in_clean),
        "lifted": n(ok), "span_changed": n(span), "failed": n(~has_coords),
        "failure_reasons": t.loc[~has_coords, "Liftover_Note"].value_counts().to_dict(),
        "span_changed_detail": {
            "abs_delta_1bp": n(span & (delta.abs() == 1)), "abs_delta_2_to_10bp": n(span & delta.abs().between(2, 10)),
            "abs_delta_over_10bp": n(span & (delta.abs() > 10)),
            "hg19_both_ends_on_exons": n(span & (t["hg19_Host_Gene_RefSeq"] != "unknown")),
            "hg38_both_ends_on_exons_Ensembl_or_RefSeq": n(span & on_exons38),
            "hg38_host_gene_equals_hg19_RefSeq": n(span & (t["hg38_Host_Gene_RefSeq"] == t["hg19_Host_Gene_RefSeq"])),
            "in_cleaned_matrix": n(span & in_clean),
            "in_cleaned_matrix_and_hg38_on_exons": n(span & in_clean & on_exons38),
        },
        "lifted_but_changed_chromosome": n(ok & (t["Liftover_Note"] != "")),
        "lifted_in_cleaned_matrix": n(ok & in_clean),
        "failed_in_cleaned_matrix": n(~has_coords & in_clean),
        "duplicate_hg38_coordinates_among_assigned": int(dup),
        "validation": {
            "scope": "the 'lifted' set only",
            "both_ends_on_exon_boundaries_hg19_RefSeq": n(had19),
            "both_ends_on_exon_boundaries_hg38_RefSeq": n(has38),
            "both_ends_on_exon_boundaries_hg38_Ensembl": n(ok & (t["hg38_Host_Gene_Ensembl"] != "")),
            "annotated_in_hg19_but_not_hg38_RefSeq": n(had19 & ~has38),
            "host_gene_identical_hg19_vs_hg38_RefSeq": n(both & (t["hg19_Host_Gene_RefSeq"] == t["hg38_Host_Gene_RefSeq"])),
            "host_gene_differs_hg19_vs_hg38_RefSeq": n(both & (t["hg19_Host_Gene_RefSeq"] != t["hg38_Host_Gene_RefSeq"])),
        },
        "U8_candidate": {"Original_ID": CDR1AS_CANDIDATE, "hg38_ID": cdr["hg38_ID"],
                         "Ensembl_v108_genes_overlapping": cdr_overlap,
                         "hg38_host_gene_Ensembl": cdr["hg38_Host_Gene_Ensembl"],
                         "hg38_host_gene_RefSeq": cdr["hg38_Host_Gene_RefSeq"]},
    }
    (OUT / "liftover_summary.json").write_text(json.dumps(summary, indent=2))
    write_log("07_liftover_hg38", [{
        "step": "liftover", "operation": "hg19 -> hg38 via UCSC chain; U1 exact rule + P1 (span changed but both ends on hg38 exon boundaries)",
        "input": "GSE218203_circRNA_annotations.csv", "output": "GSE218203_circRNA_hg38_liftover.csv",
        "samples_before": "", "samples_after": "", "features_before": len(t), "features_after": n(accepted),
        "details": f"hg38_ID: {n(ok)} by U1 + {n(p1)} by P1; {n(span & ~p1)} span_changed off exons and {n(~has_coords)} failed get no hg38_ID (kept in table with reason); expression matrices unchanged"}])
    log = pd.read_csv(PROCESSED / "GSE218203_cleaning_log.csv")
    log = log[log["script"] != "07_liftover_hg38"]
    part = pd.read_csv(INTER / "log_07_liftover_hg38.csv")
    part.insert(0, "order", len(log) + 1)
    pd.concat([log, part], ignore_index=True).to_csv(PROCESSED / "GSE218203_cleaning_log.csv", index=False)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
