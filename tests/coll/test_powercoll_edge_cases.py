#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Regression tests for two staging-copy edge-case defects.

1. The block extraction loop broke out entirely when one direction had
   no candidates at all, discarding the other direction's chains (a
   real self-blastp with a pure forward chain produced zero blocks).
2. The export skipped any block whose loc1 equals loc2 throughout,
   including cross-genome blocks whose gene orders merely coincide.
"""

from __future__ import annotations

import polars as pl

from pancake.coll import powercoll


def _bed(prefix: str, chromosome: str, genes: int) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "chrom": [chromosome] * genes,
            "name": [f"{prefix}_{i + 1:03d}" for i in range(genes)],
            "chromStart": [i * 1000 for i in range(genes)],
            "chromEnd": [i * 1000 + 900 for i in range(genes)],
            "strand": ["+"] * genes,
        }
    )


def _blast(pairs: list[tuple[str, str, int]]) -> pl.DataFrame:
    return pl.DataFrame(
        {
            "gene1": [p[0] for p in pairs],
            "gene2": [p[1] for p in pairs],
            "bitscore": [p[2] for p in pairs],
        }
    )


def _engine(bed1, bed2, blast) -> powercoll.Collinearity:
    return powercoll.Collinearity(bed1=bed1, bed2=bed2, blast=blast, over_gap=5)


def test_single_direction_chain_produces_blocks(tmp_path):
    """A pure forward chain with no backward candidates must be found."""
    bed1 = _bed("gA", "chrA", 10)
    bed2 = _bed("gB", "chrB", 10)
    blast = _blast([(f"gA_{i:03d}", f"gB_{i:03d}", 200 + i) for i in range(1, 11)])
    engine = _engine(bed1, bed2, blast)
    engine.run()
    engine.export("out", str(tmp_path))

    assert sum(len(res) for res in engine.resls) == 1
    text = (tmp_path / "out.coll").read_text()
    assert "# Alignment 1:" in text and "plus" in text


def test_cross_genome_same_order_block_is_exported(tmp_path):
    """chrA/chrB differ, so a block with identical orders is real output."""
    bed1 = _bed("gA", "chrA", 10)
    bed2 = _bed("gB", "chrB", 10)
    blast = _blast([(f"gA_{i:03d}", f"gB_{i:03d}", 200 + i) for i in range(1, 11)])
    engine = _engine(bed1, bed2, blast)
    engine.run()
    engine.export("out", str(tmp_path))

    text = (tmp_path / "out.coll").read_text()
    assert "chrA&chrB" in text
    assert len(text.strip().splitlines()) == 1 + 10


def test_self_identity_block_still_skipped(tmp_path):
    """The trivial diagonal of a self-comparison stays out of the export."""
    bed = _bed("gA", "chrA", 10)
    blast = _blast([(f"gA_{i:03d}", f"gA_{i:03d}", 200 + i) for i in range(1, 11)])
    engine = _engine(bed, bed.clone(), blast)
    engine.run()
    engine.export("out", str(tmp_path))

    assert sum(len(res) for res in engine.resls) == 1  # found by the scan
    assert "# Alignment" not in (tmp_path / "out.coll").read_text()
