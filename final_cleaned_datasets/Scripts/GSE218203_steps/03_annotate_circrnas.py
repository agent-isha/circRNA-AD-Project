"""Step 3: parse circRNA IDs, determine genome build + coordinate convention, annotate strand / host gene.

IDs look like chr1_10032075_10041228 (no strand). GEO states "Assembly: hg38", but this is
tested, not assumed: for every candidate (annotation build x start convention) we count
circRNAs whose two back-splice ends fall on exon boundaries of the same gene. The winning
combination must be clearly dominant, otherwise the script stops.

Annotation rules:
  * Strand and host gene only when BOTH ends sit on exon boundaries of the same gene(s).
  * Otherwise 'unknown'; nothing is guessed. Ambiguities are flagged, not resolved.
  * No features are removed here.

Outputs:
  data/processed/GSE218203/GSE218203_circRNA_annotations.csv
  results/quality_control/GSE218203/03_annotation/build_and_convention_test.json
"""

from __future__ import annotations

import gzip
import json
import re
from collections import defaultdict
from dataclasses import dataclass

import pandas as pd

from common import (GTF_FILE, ID_PATTERN, PROCESSED, QC, REFSEQ_FILE, REFSEQ_HG19_FILE, ensure_dirs,
                    load_matrix, write_log)

OUT = QC / "03_annotation"
PRIMARY = re.compile(r"^chr([0-9]{1,2}|X|Y|M)$")
PAR_Y = {"hg38": [(10_000, 2_781_479), (56_887_902, 57_217_415)],
         "hg19": [(10_000, 2_649_520), (59_034_049, 59_363_566)]}


@dataclass
class Annotation:
    label: str
    build: str
    starts: dict      # (chrom, exon_start_0based) -> {(gene_id, gene_name, strand)}
    ends: dict        # (chrom, exon_end)          -> {(gene_id, gene_name, strand)}
    spans: pd.DataFrame  # gene spans: chrom, start0, end, strand, name


def parse_ids(ids: pd.Index) -> pd.DataFrame:
    p = ids.to_series().str.extract(ID_PATTERN)
    p["start"] = p["start"].astype(int)
    p["end"] = p["end"].astype(int)
    p.index.name = "Original_ID"
    return p


def load_ensembl_hg38() -> Annotation:
    attr = re.compile(r'(\w+) "([^"]*)"')
    starts, ends, genes = defaultdict(set), defaultdict(set), {}
    with gzip.open(GTF_FILE, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if f[2] not in ("exon", "gene"):
                continue
            chrom = "chrM" if f[0] == "MT" else "chr" + f[0]
            a = dict(attr.findall(f[8]))
            key = (a["gene_id"], a.get("gene_name", a["gene_id"]), f[6])
            if f[2] == "gene":
                genes[a["gene_id"]] = (chrom, int(f[3]) - 1, int(f[4]), f[6], key[1])
            else:
                starts[(chrom, int(f[3]) - 1)].add(key)  # GTF is 1-based; store 0-based
                ends[(chrom, int(f[4]))].add(key)
    spans = pd.DataFrame(genes.values(), columns=["chrom", "start0", "end", "strand", "name"])
    return Annotation("Ensembl v108 (hg38)", "hg38", starts, ends, spans)


def load_ucsc_refseq(path, build: str) -> Annotation:
    cols = ["bin", "name", "chrom", "strand", "txStart", "txEnd", "cdsStart", "cdsEnd", "exonCount",
            "exonStarts", "exonEnds", "score", "name2", "s1", "s2", "frames"]
    rs = pd.read_csv(path, sep="\t", header=None, names=cols, compression="gzip")
    starts, ends = defaultdict(set), defaultdict(set)
    for r in rs.itertuples():
        key = (r.name2, r.name2, r.strand)  # UCSC table has gene symbol only, no stable gene ID
        for s in r.exonStarts.rstrip(",").split(","):
            starts[(r.chrom, int(s))].add(key)  # UCSC starts are 0-based
        for e in r.exonEnds.rstrip(",").split(","):
            ends[(r.chrom, int(e))].add(key)
    spans = (rs.groupby(["chrom", "name2", "strand"], as_index=False)
               .agg(start0=("txStart", "min"), end=("txEnd", "max"))
               .rename(columns={"name2": "name"}))
    return Annotation(f"UCSC ncbiRefSeq ({build})", build, starts, ends, spans)


def same_gene_hits(ann: Annotation, chrom: str, start0: int, end: int) -> set:
    return ann.starts.get((chrom, start0), set()) & ann.ends.get((chrom, end), set())


def build_convention_test(p: pd.DataFrame, annotations: list[Annotation]) -> pd.DataFrame:
    rows = []
    for ann in annotations:
        for label, shift in [("0-based start", 0), ("1-based start", -1)]:
            both = sum(bool(same_gene_hits(ann, c, s + shift, e)) for c, s, e in zip(p.chrom, p.start, p.end))
            rows.append({"annotation": ann.label, "build": ann.build, "convention": label, "shift": shift,
                         "both_ends_same_gene": both, "fraction": round(both / len(p), 4)})
    return pd.DataFrame(rows).sort_values("both_ends_same_gene", ascending=False)


def annotate(p: pd.DataFrame, ann: Annotation, shift: int) -> pd.DataFrame:
    by_chrom = {c: g for c, g in ann.spans.groupby("chrom")}
    rows = []
    for oid, r in p.iterrows():
        start0 = r.start + shift
        rec = {"Original_ID": oid, "Chromosome": r.chrom, "Start": start0, "End": r.end, "Strand": "unknown",
               "Genome_Assembly": "hg19 (GRCh37)" if ann.build == "hg19" else "hg38 (GRCh38)",
               "Host_Gene": "unknown", "Annotation_Status": "", "Annotation_Source": "", "Overlapping_Genes": "",
               "Span_bp": r.end - start0, "Flags": ""}
        flags = []
        if not PRIMARY.match(r.chrom):
            rec.update(Annotation_Status="non-primary contig", Flags="non_primary_contig")
            rows.append(rec)
            continue
        hits = same_gene_hits(ann, r.chrom, start0, r.end)
        g = by_chrom.get(r.chrom)
        over = g[(g["start0"] <= start0) & (g["end"] >= r.end)] if g is not None else pd.DataFrame(columns=["name", "strand"])
        rec["Overlapping_Genes"] = ";".join(sorted({f"{n}({s})" for n, s in zip(over["name"], over["strand"])}))
        strands = {h[2] for h in hits}
        names = sorted({h[1] for h in hits})
        if hits:
            rec["Annotation_Source"] = ann.label
            rec["Host_Gene"] = ";".join(names)
            if len(strands) == 1:
                rec["Strand"] = next(iter(strands))
                rec["Annotation_Status"] = ("both ends on exon boundaries of one gene" if len(names) == 1
                                            else "both ends on exon boundaries; several genes, same strand")
                if len(names) > 1:
                    flags.append("one_to_many_genes")
            else:
                rec["Strand"] = "ambiguous"
                rec["Annotation_Status"] = "both ends on exon boundaries of genes on opposite strands"
                flags.append("ambiguous_strand")
        else:
            one_end = bool(ann.starts.get((r.chrom, start0)) or ann.ends.get((r.chrom, r.end)))
            rec["Annotation_Status"] = ("one end on an exon boundary" if one_end else
                                        "inside annotated gene(s), no exon-boundary match" if len(over)
                                        else "intergenic / unannotated")
            if len(over) and over["strand"].nunique() > 1:
                flags.append("overlapping_genes_on_both_strands")
        if r.chrom == "chrY":
            flags.append("chrY_PAR" if any(a <= start0 and r.end <= b for a, b in PAR_Y[ann.build]) else "chrY_nonPAR")
        if r.chrom == "chrM":
            flags.append("mitochondrial")
        rec["Flags"] = ";".join(flags)
        rows.append(rec)
    return pd.DataFrame(rows)


def main() -> None:
    ensure_dirs()
    OUT.mkdir(parents=True, exist_ok=True)
    m = load_matrix()
    p = parse_ids(m.index)
    annotations = [load_ensembl_hg38(), load_ucsc_refseq(REFSEQ_FILE, "hg38"), load_ucsc_refseq(REFSEQ_HG19_FILE, "hg19")]
    test = build_convention_test(p, annotations)
    test.to_csv(OUT / "build_and_convention_test.csv", index=False)
    best, second = test.iloc[0], test.iloc[1]
    if not (best["fraction"] > 0.5 and best["both_ends_same_gene"] > 10 * max(second["both_ends_same_gene"], 1)):
        raise SystemExit(f"No clearly dominant build/convention:\n{test}")
    chosen = next(a for a in annotations if a.label == best["annotation"])
    ann = annotate(p, chosen, int(best["shift"]))
    dup = ann.duplicated(["Chromosome", "Start", "End"], keep=False)
    ann.loc[dup, "Flags"] = (ann.loc[dup, "Flags"] + ";duplicate_coordinates").str.strip(";")
    ann["Coordinate_Convention"] = f"{best['convention']} in source ID; Start column stored 0-based (BED), End 1-based"
    ann.to_csv(PROCESSED / "GSE218203_circRNA_annotations.csv", index=False)

    flags = pd.Series([f for x in ann["Flags"] for f in x.split(";") if f]).value_counts().to_dict()
    summary = {
        "n_features": int(len(ann)),
        "geo_stated_assembly": "hg38 (series matrix data_processing)",
        "empirical_build_and_convention": {"annotation": best["annotation"], "build": best["build"],
                                           "convention": best["convention"], "both_ends_same_gene": int(best["both_ends_same_gene"]),
                                           "fraction": float(best["fraction"])},
        "all_tests": test.to_dict(orient="records"),
        "annotation_status": ann["Annotation_Status"].value_counts().to_dict(),
        "strand": ann["Strand"].value_counts().to_dict(),
        "flags": flags,
        "unique_host_genes": int(ann.loc[ann["Host_Gene"] != "unknown", "Host_Gene"].nunique()),
        "duplicate_coordinates": int(dup.sum()),
        "span_bp_quantiles": ann["Span_bp"].quantile([0, 0.5, 0.99, 1]).astype(int).to_dict(),
    }
    (OUT / "build_and_convention_test.json").write_text(json.dumps(summary, indent=2, default=str))
    write_log("03_annotate_circrnas", [{
        "step": "annotation",
        "operation": f"empirical build/convention test -> {best['build']} / {best['convention']}; strand+host gene only for both-end exon-boundary matches",
        "input": "matrix row IDs; Ensembl v108 GTF (hg38); UCSC ncbiRefSeq hg38 and hg19",
        "output": "GSE218203_circRNA_annotations.csv", "samples_before": m.shape[1], "samples_after": m.shape[1],
        "features_before": len(ann), "features_after": len(ann),
        "details": f"GEO states hg38 but IDs fit {best['build']} ({best['fraction']:.1%} both-end matches); no features removed"}])
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
