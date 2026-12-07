"""Stage 4 QC, third independent source: sex inferred from the raw sequencing reads.

Question: the processed matrices disagree with the GEO sex labels for 34 donors. Is the
error in the GEO/BioSample characteristics, or in the column names of the processed files?
The raw reads in SRA/ENA are filed under each GSM, so their sex answers that directly:
  reads(GSM) sex == processed-column sex  -> processed files are fine; characteristics are misattached
  reads(GSM) sex == GEO characteristic    -> characteristics are fine; processed columns are mislabelled

Method (no aligner, no new dependency):
  * Marker k-mers (k = 31) from the repeat-masked genomic sequence (Ensembl, GRCh38) of
    XIST (female) and 7 chrY genes (male). Any k-mer also found in the 7 chrX homologs is
    removed, so X-Y shared sequence cannot count as male evidence. Introns are included:
    total-RNA libraries contain many pre-mRNA reads, which raises sensitivity.
  * Read 1 is streamed from ENA over HTTPS with a byte range (first MAX_BYTES of the
    fastq.gz) and decompressed in memory. Only counts are written; no reads are saved.
  * A read counts as a hit if any of its k-mers (sampled every STRIDE bases) is a marker.

Output: results/quality_control/stage4_cleaning/raw_read_sex_check.csv (one row per run)
Run:    python3 scripts/02d_raw_read_sex_check.py [library_name ...]   (default: all total RNA-Seq)
"""

from __future__ import annotations

import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
import urllib.request
import zlib
from collections.abc import Iterator
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MARKERS = ROOT / "data" / "annotation" / "sex_markers"
ENA_TABLE = ROOT / "data" / "metadata" / "GSE339279_sra" / "ena_read_runs_PRJNA1498080.tsv"
META_ALL = ROOT / "data" / "metadata" / "GSE339279_metadata_parsed_all_426_libraries.csv"
OUT = ROOT / "results" / "quality_control" / "stage4_cleaning"
RESULT = OUT / "raw_read_sex_check.csv"

K = 31
STRIDE = 4
MAX_BYTES = 20_000_000  # ~400k reads; the two test runs gave ~170 marker reads at this depth
WORKERS = 4  # parallel downloads; results are written by the main thread only
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def canonical(kmer: str) -> str:
    rc = kmer.translate(COMPLEMENT)[::-1]
    return min(kmer, rc)


def unmasked_kmers(seq: str, k: int = K) -> set[str]:
    """Canonical k-mers that contain only upper-case (not repeat-masked) A/C/G/T."""
    out = set()
    for i in range(len(seq) - k + 1):
        kmer = seq[i:i + k]
        if kmer.isupper() and set(kmer) <= set("ACGT"):
            out.add(canonical(kmer))
    return out


def all_kmers(seq: str, k: int = K) -> set[str]:
    s = seq.upper()
    return {canonical(s[i:i + k]) for i in range(len(s) - k + 1)}


def build_marker_sets() -> dict[str, set[str]]:
    files = {g: sorted(MARKERS.glob(f"{g}_*.txt")) for g in ("female", "male", "x_homolog")}
    female = set().union(*(unmasked_kmers(f.read_text()) for f in files["female"]))
    male = set().union(*(unmasked_kmers(f.read_text()) for f in files["male"]))
    x_hom = set().union(*(all_kmers(f.read_text()) for f in files["x_homolog"]))
    shared = female & male
    return {"female": female - shared, "male": male - x_hom - shared}


def classify_read(seq: str, markers: dict[str, set[str]], stride: int = STRIDE) -> str:
    for i in range(0, len(seq) - K + 1, stride):
        c = canonical(seq[i:i + K])
        if c in markers["male"]:
            return "male"
        if c in markers["female"]:
            return "female"
    return ""


def parse_fastq_sequences(text: str) -> list[str]:
    """Sequences of complete 4-line records; a trailing partial record is dropped."""
    lines = text.split("\n")
    n = (len(lines) - 1) // 4 * 4  # the last element may be a partial line
    return [lines[i + 1] for i in range(0, n, 4) if lines[i].startswith("@")]


def stream_head(url: str, max_bytes: int = MAX_BYTES) -> str:
    req = urllib.request.Request(url, headers={"Range": f"bytes=0-{max_bytes - 1}"})
    raw = urllib.request.urlopen(req, timeout=600).read()
    d = zlib.decompressobj(16 + zlib.MAX_WBITS)
    text = d.decompress(raw)
    # fastq.gz from ENA may hold several gzip members; continue into later members
    while d.unused_data:
        rest = d.unused_data
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        text += d.decompress(rest)
    return text.decode("ascii", errors="replace")


def runs_table() -> pd.DataFrame:
    ena = pd.read_csv(ENA_TABLE, sep="\t", dtype=str)
    meta = pd.read_csv(META_ALL, keep_default_na=False, dtype=str)
    tot = meta[meta["library_type"] == "total RNA-Seq"][["geo_accession", "library_name", "sex", "ad_status"]]
    t = tot.merge(ena, left_on="geo_accession", right_on="library_name", suffixes=("", "_ena"))
    t["r1_url"] = "https://" + t["fastq_ftp"].str.split(";").str[0]
    return t.sort_values("library_name", key=lambda s: s.astype(int))


def check(row: pd.Series, markers: dict[str, set[str]]) -> dict:
    reads = parse_fastq_sequences(stream_head(row["r1_url"]))
    calls = [classify_read(r, markers) for r in reads]
    f, m = calls.count("female"), calls.count("male")
    return {"library_name": row["library_name"], "geo_accession": row["geo_accession"],
            "run_accession": row["run_accession"], "geo_sex": row["sex"], "reads_scanned": len(reads),
            "xist_reads": f, "chrY_reads": m, "chrY_fraction": round(m / (f + m), 3) if f + m else None}


def main(libraries: list[str]) -> None:
    OUT.mkdir(parents=True, exist_ok=True)
    markers = build_marker_sets()
    print({k: len(v) for k, v in markers.items()}, flush=True)
    runs = runs_table()
    if libraries:
        runs = runs[runs["library_name"].isin(libraries)]
    done = pd.read_csv(RESULT, dtype=str) if RESULT.exists() else pd.DataFrame(columns=["library_name"])
    todo = runs[~runs["library_name"].isin(done["library_name"])]
    print(f"{len(todo)} runs to check ({len(runs) - len(todo)} already done)", flush=True)
    with ThreadPoolExecutor(WORKERS) as pool:
        futures = {pool.submit(check, row, markers): row["library_name"] for _, row in todo.iterrows()}
        for fut in as_completed(futures):
            try:
                res = fut.result()
            except Exception as e:  # a failed download is reported and retried on the next run
                print(f"FAILED {futures[fut]}: {e}", flush=True)
                continue
            print(res, flush=True)
            # append after every run so an interrupted job can resume
            pd.DataFrame([res]).to_csv(RESULT, mode="a", header=not RESULT.exists(), index=False)


if __name__ == "__main__":
    main(sys.argv[1:])
