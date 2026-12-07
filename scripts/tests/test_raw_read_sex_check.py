"""Tests for the k-mer helpers in 02d_raw_read_sex_check.py (no network)."""

from __future__ import annotations

import importlib
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
mod = importlib.import_module("02d_raw_read_sex_check")

SEQ_A = "ACGTTGCAAGGCTTACCGATCGATTGCAGTCAGGT"  # 35 bp, 5 k-mers of 31
SEQ_B = "TTTTGGGGCCCCAAAATTTTGGGGCCCCAAAATTTT"


def test_canonical_is_strand_independent():
    kmer = SEQ_A[:31]
    rc = kmer.translate(mod.COMPLEMENT)[::-1]
    assert mod.canonical(kmer) == mod.canonical(rc)


def test_masked_bases_are_skipped():
    masked = SEQ_A[:10] + SEQ_A[10:20].lower() + SEQ_A[20:]
    assert mod.unmasked_kmers(masked) == set()
    assert len(mod.unmasked_kmers(SEQ_A)) == 5


def test_classify_read_both_strands():
    markers = {"female": mod.unmasked_kmers(SEQ_A), "male": mod.unmasked_kmers(SEQ_B)}
    assert mod.classify_read(SEQ_A, markers, stride=1) == "female"
    assert mod.classify_read(SEQ_A.translate(mod.COMPLEMENT)[::-1], markers, stride=1) == "female"
    assert mod.classify_read(SEQ_B, markers, stride=1) == "male"
    assert mod.classify_read("A" * 40, markers, stride=1) == ""


def test_partial_fastq_record_is_dropped():
    text = "@r1\nACGT\n+\nIIII\n@r2\nTTGG\n+\nII"  # r2 truncated
    assert mod.parse_fastq_sequences(text) == ["ACGT"]
