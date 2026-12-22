#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Hierarchical-consistency QC between two collinearity outputs.

Compares two ``.coll`` files (typically the reference engine against
the fast one) at block level. Every block of the first file is matched
to its best-overlapping block of the second file on the same molecule
pair by anchor-set Jaccard; matched pairs are then classified by
mutual anchor containment — ``equal`` (both sides >= ``containment``),
``nested`` (exactly one side inside the other), ``partial`` (neither).
A ``partial`` match means the two engines disagree about the block's
extent — the disagreement class the hierarchical-consistency checks of
the 2025 collinearity literature target. Unmatched blocks (no overlap
above ``min_jaccard`` on either side) are reported as their own rows.
The verdict is data, not an exit code.
"""

from __future__ import annotations

from pathlib import Path

import polars as pl

from pancake.coll.profile import read_coll_blocks


def consistency_report(
    coll_a: str | Path,
    coll_b: str | Path,
    min_jaccard: float = 0.2,
    containment: float = 0.9,
) -> tuple[pl.DataFrame, dict]:
    """Compare two ``.coll`` files; returns the row frame and summary."""
    blocks_a = read_coll_blocks(coll_a)
    blocks_b = read_coll_blocks(coll_b)
    by_pair: dict[tuple[str, str], list] = {}
    for b in blocks_b:
        by_pair.setdefault((b.chr1, b.chr2), []).append(b)

    def pairs(block):
        return {(g1, g2) for g1, _, g2, _ in block.anchors}

    rows: list[tuple] = []
    used_b: set[tuple[str, str, int]] = set()
    matched = equal = nested = partial = unmatched_a = 0
    for block in blocks_a:
        pa = pairs(block)
        pair_key = (block.chr1, block.chr2)
        best = None
        for bi, b in enumerate(by_pair.get(pair_key, [])):
            if (pair_key[0], pair_key[1], bi) in used_b:
                continue
            pb = pairs(b)
            inter = len(pa & pb)
            union = len(pa | pb)
            j = inter / union if union else 0.0
            if j >= min_jaccard and (best is None or j > best[0]):
                best = (j, bi, inter)
        if best is None:
            unmatched_a += 1
            rows.append(
                (
                    block.chr1,
                    block.chr2,
                    len(block.anchors),
                    "unmatched",
                    0,
                    0.0,
                    0.0,
                    0.0,
                )
            )
            continue
        j, bi, inter = best
        used_b.add((pair_key[0], pair_key[1], bi))
        b = by_pair[pair_key][bi]
        pb = pairs(b)
        ca = inter / len(pa) if pa else 0.0
        cb = inter / len(pb) if pb else 0.0
        if ca >= containment and cb >= containment:
            relation = "equal"
            equal += 1
        elif ca >= containment or cb >= containment:
            relation = "nested"
            nested += 1
        else:
            relation = "partial"
            partial += 1
        matched += 1
        rows.append(
            (block.chr1, block.chr2, len(block.anchors), relation, len(pb), j, ca, cb)
        )

    unmatched_b = len(blocks_b) - len(used_b)
    summary = {
        "blocks_a": len(blocks_a),
        "blocks_b": len(blocks_b),
        "matched": matched,
        "unmatched_a": unmatched_a,
        "unmatched_b": unmatched_b,
        "equal": equal,
        "nested": nested,
        "partial": partial,
        "verdict": "consistent" if partial == 0 else "violations",
    }
    frame = pl.DataFrame(
        rows,
        schema=[
            ("chr1", pl.String),
            ("chr2", pl.String),
            ("n_anchors_a", pl.Int64),
            ("relation", pl.String),
            ("n_anchors_b", pl.Int64),
            ("jaccard", pl.Float64),
            ("containment_a", pl.Float64),
            ("containment_b", pl.Float64),
        ],
        orient="row",
    )
    return frame, summary
