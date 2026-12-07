"""Minimal UCSC chain-file liftover for back-splice junctions (no extra dependency).

A chain file is a list of alignments between two assemblies. Each chain holds ungapped
blocks: inside a block, position p in the old build maps to p + offset in the new build.
A junction is lifted only when it can be done without guessing:
  * its first and last base both fall inside blocks of the SAME chain (and only one chain),
  * that chain maps to the + strand of the new assembly,
  * the span (end - start) is unchanged, i.e. no indel between the builds inside the circRNA.
If only the last condition fails, status is "span_changed": both ends lifted exactly and the
coordinates are returned, but kept apart from "lifted" so the caller decides. Anything else
is "failed" with a reason, never approximated.

Coordinates: start is 0-based, end is exclusive (BED), as in UCSC chain files.
"""

from __future__ import annotations

import gzip
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass
class Blocks:
    """All ungapped blocks on one old-build chromosome, as parallel arrays."""
    t_start: np.ndarray
    t_end: np.ndarray
    q_start: np.ndarray
    chain_id: np.ndarray
    q_chrom: list[str]
    q_strand: list[str]
    q_size: np.ndarray


def read_chain(path: Path) -> dict[str, Blocks]:
    raw: dict[str, list[tuple]] = defaultdict(list)
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as fh:
        header = None
        for line in fh:
            f = line.split()
            if not f:
                continue
            if f[0] == "chain":
                header = f
                t_pos, q_pos = int(f[5]), int(f[10])
                continue
            size = int(f[0])
            t_chrom, q_chrom, q_strand, q_size, cid = header[2], header[7], header[9], int(header[8]), int(header[12])
            raw[t_chrom].append((t_pos, t_pos + size, q_pos, cid, q_chrom, q_strand, q_size))
            if len(f) == 3:
                t_pos += size + int(f[1])
                q_pos += size + int(f[2])
    out = {}
    for chrom, rows in raw.items():
        cols = list(zip(*rows))
        out[chrom] = Blocks(np.array(cols[0]), np.array(cols[1]), np.array(cols[2]), np.array(cols[3]),
                            list(cols[4]), list(cols[5]), np.array(cols[6]))
    return out


def _hits(blocks: Blocks, pos: int) -> np.ndarray:
    return np.flatnonzero((blocks.t_start <= pos) & (pos < blocks.t_end))


def lift_interval(chain: dict[str, Blocks], chrom: str, start0: int, end: int) -> dict:
    """Lift [start0, end) to the new build. Returns new coordinates or a rejection reason."""
    fail = {"status": "failed", "new_chrom": "", "new_start": -1, "new_end": -1}
    blocks = chain.get(chrom)
    if blocks is None:
        return {**fail, "reason": "chromosome not in chain file"}
    first, last = _hits(blocks, start0), _hits(blocks, end - 1)
    if len(first) == 0 or len(last) == 0:
        return {**fail, "reason": "an end falls in an unaligned region"}
    if len(first) > 1 or len(last) > 1:
        return {**fail, "reason": "an end is covered by more than one chain"}
    i, j = first[0], last[0]
    if blocks.chain_id[i] != blocks.chain_id[j]:
        return {**fail, "reason": "ends map to different chains"}
    if blocks.q_strand[i] != "+":
        return {**fail, "reason": "region is inverted in the new build"}
    new_start = int(blocks.q_start[i] + (start0 - blocks.t_start[i]))
    new_end = int(blocks.q_start[j] + (end - 1 - blocks.t_start[j])) + 1
    if new_end - new_start != end - start0:
        # each end lifted exactly, but the builds differ by an indel inside the circRNA;
        # coordinates are returned so the caller can check them, status keeps them separate
        return {"status": "span_changed", "new_chrom": blocks.q_chrom[i], "new_start": new_start,
                "new_end": new_end, "reason": f"span changed by {new_end - new_start - (end - start0):+d} bp"}
    reason = "" if blocks.q_chrom[i] == chrom else f"moved from {chrom} to {blocks.q_chrom[i]}"
    return {"status": "lifted", "new_chrom": blocks.q_chrom[i], "new_start": new_start, "new_end": new_end,
            "reason": reason}
