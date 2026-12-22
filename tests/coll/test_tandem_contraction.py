#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Tandem-array contraction before grading (MCScanX pre-processing).

MCScanX collapses the hits of one gene onto a run of neighbouring genes
(read_data.cc ``filter_matches_x``/``filter_matches_y``) so tandem
arrays neither form false local diagonals nor consume grading slots.
These tests pin the binned collapse, the representative choice, the
window boundary, the chromosome-pair isolation and the disabled mode.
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


def _engine(bed1, bed2, blast, tandem_window: int = 5) -> powercoll.Collinearity:
    return powercoll.Collinearity(
        bed1=bed1, bed2=bed2, blast=blast, tandem_window=tandem_window
    )


def _pairs(engine) -> set[tuple[str, str]]:
    return set(zip(engine.blast["gene1"].to_list(), engine.blast["gene2"].to_list()))


def test_tandem_represent_prefers_minimum_evalue():
    """With an evalue column the representative is the minimum-evalue
    hit (MCScanX read_data.cc), even when another bin member has the
    higher bitscore; without the column the choice falls back to
    bitscore."""
    bed1, bed2 = _bed("gA", "chrA", 40), _bed("gB", "chrB", 40)

    with_evalue = pl.DataFrame(
        {
            "gene1": ["gA_010", "gA_010"],
            "gene2": ["gB_010", "gB_011"],
            "bitscore": [500.0, 200.0],
            "evalue": [1e-5, 1e-40],
        }
    )
    engine = _engine(bed1, bed2, with_evalue)
    engine.run()
    assert _pairs(engine) == {("gA_010", "gB_011")}  # min e-value wins

    without_evalue = with_evalue.drop("evalue")
    engine = _engine(bed1, bed2, without_evalue)
    engine.run()
    assert _pairs(engine) == {("gA_010", "gB_010")}  # bitscore fallback


def test_tandem_run_collapses_to_best_hit():
    """gA1_020 hits five adjacent genes with a duplicated row: one bin,
    and the representative is the highest-bitscore pair."""
    bed1, bed2 = _bed("gA", "chrA", 40), _bed("gB", "chrB", 40)
    blast = _blast(
        [
            ("gA_020", "gB_020", 300),
            ("gA_020", "gB_020", 300),
            ("gA_020", "gB_021", 300),
            ("gA_020", "gB_022", 299),
            ("gA_020", "gB_023", 298),
            ("gA_020", "gB_024", 298),
        ]
    )
    engine = _engine(bed1, bed2, blast, tandem_window=5)
    engine.run()
    pairs = _pairs(engine)
    assert ("gA_020", "gB_020") in pairs
    assert not pairs - {("gA_020", "gB_020")}


def test_representative_tie_breaks_leftmost():
    """Equal bitscores inside one bin keep the leftmost subject gene."""
    bed1, bed2 = _bed("gA", "chrA", 10), _bed("gB", "chrB", 10)
    blast = _blast(
        [
            ("gA_001", "gB_004", 300),
            ("gA_001", "gB_005", 300),
            ("gA_001", "gB_006", 300),
        ]
    )
    engine = _engine(bed1, bed2, blast)
    engine.run()
    assert _pairs(engine) == {("gA_001", "gB_004")}


def test_window_boundary_follows_mcscanx():
    """A gap of exactly ``window`` stays in one bin (break is strictly
    greater), one more starts a new bin."""
    bed1, bed2 = _bed("gA", "chrA", 10), _bed("gB", "chrB", 10)
    at_window = _blast([("gA_001", "gB_004", 300), ("gA_001", "gB_009", 300)])
    engine = _engine(bed1, bed2, at_window, tandem_window=5)
    engine.run()
    assert engine.blast.height == 1

    beyond = _blast([("gA_001", "gB_004", 300), ("gA_001", "gB_010", 300)])
    engine = _engine(bed1, bed2, beyond, tandem_window=5)
    engine.run()
    assert engine.blast.height == 2


def test_window_zero_disables_contraction():
    bed1, bed2 = _bed("gA", "chrA", 10), _bed("gB", "chrB", 10)
    blast = _blast([("gA_001", f"gB_00{n}", 300) for n in (1, 2, 3)])
    engine = _engine(bed1, bed2, blast, tandem_window=0)
    engine.run()
    assert engine.blast.height == 3


def test_chromosome_isolation():
    """Equally close genes on a different chromosome never share a bin."""
    bed2 = pl.concat([_bed("gB1", "chrB1", 10), _bed("gB2", "chrB2", 10)], rechunk=True)
    bed1 = _bed("gA", "chrA", 10)
    blast = _blast([("gA_001", "gB1_002", 300), ("gA_001", "gB2_003", 299)])
    engine = _engine(bed1, bed2, blast)
    engine.run()
    assert engine.blast.height == 2


def test_mirror_side_collapses_per_subject():
    """The y-pass: adjacent query genes hitting one subject gene collapse
    to the single best pair."""
    bed1, bed2 = _bed("gA", "chrA", 40), _bed("gB", "chrB", 40)
    blast = _blast(
        [
            ("gA_030", "gB_030", 250),
            ("gA_031", "gB_030", 249),
            ("gA_032", "gB_030", 248),
        ]
    )
    engine = _engine(bed1, bed2, blast)
    engine.run()
    assert _pairs(engine) == {("gA_030", "gB_030")}


def test_evalue_column_preferred_for_representative():
    """With an evalue column the lowest e-value wins over bitscore."""
    bed1, bed2 = _bed("gA", "chrA", 10), _bed("gB", "chrB", 10)
    blast = pl.DataFrame(
        {
            "gene1": ["gA_001", "gA_001", "gA_001"],
            "gene2": ["gB_003", "gB_004", "gB_005"],
            "bitscore": [200.0, 400.0, 300.0],
            "evalue": [1e-30, 1e-5, 1e-20],
        }
    )
    engine = _engine(bed1, bed2, blast)
    engine.run()
    assert _pairs(engine) == {("gA_001", "gB_003")}


def test_real_block_survives_contraction():
    """The designed f3 plus block survives the collapse: all fifteen
    designed anchors stay in one plus block on chrA1&chrB1 (contracted
    noise anchors may legitimately chain into it)."""
    import conftest

    fixture = conftest.all_fixtures()[2]  # f3
    engine = conftest.build_power3(fixture)
    engine.run()
    designed = {("chrA1", "chrB1", i, i, "plus") for i in range(1, 16)}
    anchors = {
        (res.chr1, res.chr2, int(a), int(b), res.directls[i])
        for res in engine.resls
        for i in range(len(res))
        for a, b in zip(res.loc1ls[i].tolist(), res.loc2ls[i].tolist())
    }
    assert designed <= anchors


def test_contraction_reduces_graded_rows_on_f3():
    """f3: the designed tandem runs collapse (the 6-row gA1_020 run to its
    best pair, the 5 mirrored gB1_030 hits to one), while disabling the
    window keeps every row."""
    import conftest

    fixture = conftest.all_fixtures()[2]  # f3
    raw = fixture["blast_pl"].height
    assert raw == 71

    engine = conftest.build_power3(fixture)  # default window 5
    engine.run()
    contracted_pairs = set(
        zip(engine.blast["gene1"].to_list(), engine.blast["gene2"].to_list())
    )
    assert engine.blast.height < raw
    # the x-pass: one representative for the gA1_020 tandem run
    assert ("gA1_020", "gB1_020") in contracted_pairs
    assert not any(
        (g1, g2) in contracted_pairs
        for g1 in ("gA1_020",)
        for g2 in ("gB1_021", "gB1_022", "gB1_023", "gB1_024")
    )
    # the y-pass: one representative for the gB1_030 mirrored run
    assert ("gA1_030", "gB1_030") in contracted_pairs
    assert not any(
        (g1, "gB1_030") in contracted_pairs
        for g1 in ("gA1_031", "gA1_032", "gA1_033", "gA1_034")
    )

    engine_off = powercoll.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"]),
        bed2=conftest.to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
        tandem_window=0,
    )
    engine_off.run()
    assert engine_off.blast.height == raw
