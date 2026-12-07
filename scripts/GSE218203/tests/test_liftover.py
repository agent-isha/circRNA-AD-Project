"""Tests for liftover.py using a tiny hand-written chain file."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from liftover import lift_interval, read_chain  # noqa: E402

# chain 1: chrA[100,300) -> chrA'[1100,...) with a 10-bp gap in the old build at 200-210
#          blocks: [100,200)->[1100,1200), [210,300)->[1200,1290)
# chain 2: chrA[500,600) -> chrB[0,100) on - strand
# chain 3: chrA[700,800) -> chrC[50,150) on + strand (moved chromosome)
CHAIN = """chain 1000 chrA 10000 + 100 300 chrA 10000 + 1100 1290 1
100 10 0
90

chain 900 chrA 10000 + 500 600 chrB 5000 - 0 100 2
100

chain 800 chrA 10000 + 700 800 chrC 5000 + 50 150 3
100
"""


@pytest.fixture()
def chain(tmp_path: Path):
    p = tmp_path / "t.chain"
    p.write_text(CHAIN)
    return read_chain(p)


def test_simple_offset_inside_one_block(chain):
    r = lift_interval(chain, "chrA", 120, 180)
    assert (r["status"], r["new_chrom"], r["new_start"], r["new_end"]) == ("lifted", "chrA", 1120, 1180)


def test_block_edges_are_inclusive_start_exclusive_end(chain):
    r = lift_interval(chain, "chrA", 100, 200)
    assert (r["new_start"], r["new_end"]) == (1100, 1200)


def test_span_change_across_deletion_is_kept_separate(chain):
    r = lift_interval(chain, "chrA", 150, 250)  # crosses the 10-bp old-build-only gap
    assert r["status"] == "span_changed" and r["reason"] == "span changed by -10 bp"
    assert (r["new_start"], r["new_end"]) == (1150, 1240)


def test_end_in_gap_is_rejected(chain):
    assert lift_interval(chain, "chrA", 150, 205)["reason"] == "an end falls in an unaligned region"


def test_minus_strand_is_rejected(chain):
    assert lift_interval(chain, "chrA", 510, 590)["reason"] == "region is inverted in the new build"


def test_chromosome_move_is_lifted_but_noted(chain):
    r = lift_interval(chain, "chrA", 710, 790)
    assert (r["status"], r["new_chrom"], r["new_start"], r["new_end"]) == ("lifted", "chrC", 60, 140)
    assert "moved" in r["reason"]


def test_unknown_chromosome(chain):
    assert lift_interval(chain, "chrZ", 1, 10)["reason"] == "chromosome not in chain file"


def test_ends_on_different_chains(chain):
    assert lift_interval(chain, "chrA", 150, 750)["reason"] == "ends map to different chains"
