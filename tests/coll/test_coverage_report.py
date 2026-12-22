#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Fragmented-assembly tolerance and the collinear-coverage report.

The engines place no wholeness requirement on the molecules, so
scaffold-level beds are valid input; fragmentation splits long blocks
below the ``over_gap`` anchor minimum and the loss shows up in the
per-molecule collinear gene fractions this report quantifies (the
assembly-quality side metric)."""

from __future__ import annotations

import polars as pl
import pytest

import conftest
from pancake.coll import power3, powercoll


def _build(fixture, **kwargs):
    return power3.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"].clone()),
        bed2=conftest.to_power_bed(fixture["bed2_pl"].clone()),
        blast=fixture["blast_pl"].clone(),
        **kwargs,
    )


def _fragment_bed(bed_pl: pl.DataFrame, genes_per_scaffold: int) -> pl.DataFrame:
    """Chop every chromosome into scaffolds of ``genes_per_scaffold``
    genes (the frame row order is the gene order)."""
    return bed_pl.with_columns(
        (
            pl.col("chr")
            + pl.lit("_part")
            + ((pl.int_range(pl.len()).over("chr") // genes_per_scaffold) + 1).cast(
                pl.String
            )
        ).alias("chr")
    )


def test_coverage_report_matches_anchor_union():
    """Anchored gene counts equal the union of block loc spans per
    chromosome, recomputed independently from resls."""
    fixture = conftest.all_fixtures()[0]  # f1
    engine = _build(fixture)
    engine.run()
    report = {
        (row["genome"], row["chr"]): row
        for row in engine.coverage_report().iter_rows(named=True)
    }

    expected = {}
    for side, chr_attr, locs_attr in (
        ("genome1", "chr1", "loc1ls"),
        ("genome2", "chr2", "loc2ls"),
    ):
        per_chr: dict[str, set[int]] = {}
        for res in engine.resls:
            bucket = per_chr.setdefault(getattr(res, chr_attr), set())
            for locs in getattr(res, locs_attr):
                bucket.update(int(v) for v in locs)
        expected[side] = per_chr

    for (genome, chr_v), row in report.items():
        if chr_v == "ALL":
            continue
        assert row["genes_anchored"] == len(expected[genome].get(chr_v, set()))
        assert 0.0 <= row["collinear_fraction"] <= 1.0
        assert row["genes_total"] >= row["genes_anchored"]

    # ALL rows aggregate the per-chromosome rows
    for genome in ("genome1", "genome2"):
        all_row = report[(genome, "ALL")]
        members = [row for (g, c), row in report.items() if g == genome and c != "ALL"]
        assert all_row["genes_total"] == sum(m["genes_total"] for m in members)
        assert all_row["genes_anchored"] == sum(m["genes_anchored"] for m in members)
        assert all_row["collinear_fraction"] == pytest.approx(
            all_row["genes_anchored"] / all_row["genes_total"]
        )


def test_fragmentation_drops_blocks_and_report_quantifies_it():
    """Chopping f1's chromosomes into 8-gene scaffolds splits the
    20/24-anchor blocks below the over_gap=15 minimum: the blocks vanish
    and the coverage report shows the collapse (the i-ADHoRe 3.0
    fragmentation direction: collinear gene recovery crashes with
    assembly fragmentation)."""
    fixture = conftest.all_fixtures()[0]  # f1
    whole = _build(fixture)
    whole.run()
    whole_blocks = sum(len(res) for res in whole.resls)
    whole_report = {
        (r["genome"], r["chr"]): r["collinear_fraction"]
        for r in whole.coverage_report().iter_rows(named=True)
    }
    assert whole_blocks >= 2
    assert whole_report[("genome1", "chrA1")] > 0.5

    fragmented = power3.Collinearity(
        bed1=conftest.to_power_bed(_fragment_bed(fixture["bed1_pl"], 8)),
        bed2=conftest.to_power_bed(_fragment_bed(fixture["bed2_pl"], 8)),
        blast=fixture["blast_pl"].clone(),
    )
    fragmented.run()
    frag_blocks = sum(len(res) for res in fragmented.resls)
    frag_report = {
        (r["genome"], r["chr"]): r["collinear_fraction"]
        for r in fragmented.coverage_report().iter_rows(named=True)
    }
    # every 8-gene piece of a split block falls below over_gap: the
    # strong blocks of f1 are gone
    assert frag_blocks < whole_blocks
    assert frag_report[("genome1", "ALL")] < 0.2
    assert frag_report[("genome1", "ALL")] < whole_report[("genome1", "ALL")]
    # the report covers every fragment, gene content conserved
    assert (
        sum(
            r["genes_total"]
            for r in fragmented.coverage_report().iter_rows(named=True)
            if r["genome"] == "genome1" and r["chr"] != "ALL"
        )
        == 72
    )  # f1: 60 + 12 genes


def test_coverage_report_requires_run():
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture)
    with pytest.raises(pl.exceptions.ColumnNotFoundError):
        engine.coverage_report()


def test_coverage_report_on_twin_engine():
    """The report is engine-agnostic within the power family: the frozen
    twin produces one too (different blocks, same schema)."""
    fixture = conftest.all_fixtures()[0]
    engine = powercoll.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"].clone()),
        bed2=conftest.to_power_bed(fixture["bed2_pl"].clone()),
        blast=fixture["blast_pl"].clone(),
    )
    engine.run()
    report = engine.coverage_report()
    assert report.columns == [
        "genome",
        "chr",
        "genes_total",
        "genes_anchored",
        "collinear_fraction",
    ]
    assert len(report) > 0
