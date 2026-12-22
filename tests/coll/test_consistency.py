#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for :mod:`pancake.coll.consistency`."""

from __future__ import annotations

from pancake.coll.consistency import consistency_report


def _coll_text(blocks: list[tuple[str, str, list[tuple[str, int, str, int]]]]) -> str:
    lines: list[str] = []
    for idx, (chr1, chr2, anchors) in enumerate(blocks, 1):
        lines.append(
            f"# Alignment {idx}: score=100 pvalue=0.001 N={len(anchors)} {chr1}&{chr2} plus"
        )
        for g1, l1, g2, l2 in anchors:
            lines.append(f"{g1}\t{l1}\t{g2}\t{l2}\t1")
    return "\n".join(lines) + "\n"


def test_consistency_report_tracks_used_blocks_per_chromosome_pair(tmp_path):
    """Matching block index 0 on one chromosome pair must not skip index 0 on another."""
    blocks = [
        ("chr1", "chrA", [("a1", 1, "b1", 1), ("a2", 2, "b2", 2), ("a3", 3, "b3", 3)]),
        ("chr2", "chrB", [("c1", 1, "d1", 1), ("c2", 2, "d2", 2), ("c3", 3, "d3", 3)]),
        ("chr3", "chrC", [("e1", 1, "f1", 1), ("e2", 2, "f2", 2), ("e3", 3, "f3", 3)]),
    ]
    coll_a = tmp_path / "a.coll"
    coll_b = tmp_path / "b.coll"
    text = _coll_text(blocks)
    coll_a.write_text(text, encoding="utf-8")
    coll_b.write_text(text, encoding="utf-8")

    frame, summary = consistency_report(coll_a, coll_b)
    assert summary["blocks_a"] == 3
    assert summary["blocks_b"] == 3
    assert summary["matched"] == 3
    assert summary["equal"] == 3
    assert summary["unmatched_a"] == 0
    assert summary["unmatched_b"] == 0
    assert summary["verdict"] == "consistent"
    assert frame["relation"].to_list() == ["equal", "equal", "equal"]
