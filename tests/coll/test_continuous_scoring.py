#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Continuous similarity scoring for the power3 engine (Syntenator-style).

With ``continuous_scoring`` enabled the rank buckets (50/40/25) are
replaced by ``grading[0] * bitscore / best bitscore of the ranking
group``: the best hit of every query gene still scores exactly
``grading[0]``, but weak runners-up fade with their similarity instead
of sitting one bucket below the top hit. The kept-hit budget
(``repeat_number``) and the score scale are unchanged, so the DP gap
penalties and the p-value normalization keep their meaning. Default off;
the frozen outputs stay byte-stable.
"""

from __future__ import annotations

import polars as pl
import pytest

import conftest
from pancake.coll import power3, powercoll


def _blocks(engine):
    """(chr1, chr2, direction, n_anchors, loc1 span, loc2 span) per block."""
    out = []
    for res in engine.resls:
        for i in range(len(res)):
            loc1, loc2, _p, _s, direct, _d1, _d2 = res.get_coll(i)
            out.append(
                (
                    res.chr1,
                    res.chr2,
                    direct,
                    len(loc1),
                    (int(loc1.min()), int(loc1.max())),
                    (int(loc2.min()), int(loc2.max())),
                )
            )
    return out


def _build(fixture, **kwargs):
    return power3.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"].clone()),
        bed2=conftest.to_power_bed(fixture["bed2_pl"].clone()),
        blast=fixture["blast_pl"].clone(),
        **kwargs,
    )


def test_continuous_grades_formula():
    """grade = grading[0] * bitscore / per-gene best bitscore; the rank
    budget (repeat_number) still decides which hits survive."""
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture, continuous_scoring=True)
    blast = pl.DataFrame(
        {
            "gene1": ["g1", "g1", "g1", "g2", "g2", "g3"],
            "bitscore": [800.0, 400.0, 100.0, 50.0, 25.0, 0.0],
            "_src_row": list(range(6)),
        }
    )
    graded = engine._grade_genomes(blast, rednum=1, repeat_number=2)
    got = {
        (row["gene1"], row["bitscore"]): row["grading"]
        for row in graded.iter_rows(named=True)
    }
    # best hit of g1 scores exactly grading[0]; the runner-up fades 1/2
    assert got[("g1", 800.0)] == pytest.approx(50.0)
    assert got[("g1", 400.0)] == pytest.approx(25.0)
    # rank 2 is beyond repeat_number=2: dropped
    assert ("g1", 100.0) not in got
    # g2's best is weak in absolute terms but still its own maximum
    assert got[("g2", 50.0)] == pytest.approx(50.0)
    assert got[("g2", 25.0)] == pytest.approx(25.0)
    # zero-bitscore guard: never graded, never kept
    assert ("g3", 0.0) not in got


def test_continuous_grades_ties_are_equal():
    """Tied bitscores get identical continuous grades (determinism)."""
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture, continuous_scoring=True)
    blast = pl.DataFrame(
        {
            "gene1": ["g1", "g1", "g1"],
            "bitscore": [300.0, 300.0, 150.0],
            "_src_row": [0, 1, 2],
        }
    )
    graded = engine._grade_genomes(blast, rednum=1, repeat_number=10)
    grades = [row["grading"] for row in graded.sort("_src_row").iter_rows(named=True)]
    assert grades[0] == grades[1] == pytest.approx(50.0)
    assert grades[2] == pytest.approx(25.0)


def test_continuous_scoring_is_a_power3_cli_flag():
    """Both engines run the reference semantics now, so the engine
    accepts continuous scoring; the CLI keeps the flag on the
    improvement preset (power3) only."""
    fixture = conftest.all_fixtures()[0]
    assert _build(fixture).continuous_scoring is False
    from pancake.cli import main

    with pytest.raises(SystemExit, match="--impl power3 only"):
        main(
            [
                "coll",
                "--gff",
                "nope",
                "--blast-file",
                "nope.tsv",
                "--impl",
                "power",
                "--continuous-scoring",
                "--out-prefix",
                "/tmp/never",
            ]
        )
    # the engine itself accepts the flag (reference semantics everywhere)
    engine = powercoll.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"].clone()),
        bed2=conftest.to_power_bed(fixture["bed2_pl"].clone()),
        blast=fixture["blast_pl"].clone(),
        continuous_scoring=True,
    )
    assert engine.continuous_scoring is True


def test_f2_continuous_recovers_designed_duplication_block():
    """Known-solution acceptance: f2 embeds a 25-anchor parallel
    duplication (genes 1..25 <-> 31..55) as every gene's *second*-best
    hit behind the self diagonal. Rank buckets grade those anchors the
    same 40 as the much weaker inverted-decoy hits (210..220 vs 500..525
    against ~1k self hits), and the decoy chain wins the extraction;
    continuous scoring separates them (25.5 vs 10.7) and the true
    duplication block surfaces."""
    fixture = conftest.all_fixtures()[1]  # f2, self-collinearity
    rank = _build(fixture)
    rank.run()
    cont = _build(fixture, continuous_scoring=True)
    cont.run()
    rank_blocks = _blocks(rank)
    cont_blocks = _blocks(cont)

    designed = ("chrA1", "chrA1", "plus", 25, (1, 25), (31, 55))
    assert designed in cont_blocks
    assert designed not in rank_blocks
    # both modes still find the trivial self diagonal (60 anchors)
    assert any(b[3] == 60 for b in rank_blocks)
    assert any(b[3] == 60 for b in cont_blocks)


def test_f1_block_set_comparison():
    """Same-fixture contrast: both scorings agree on the strong block
    structure of f1; continuous scores stay inside [0, 1] p-value range
    and keep the shared numeric core honest."""
    fixture = conftest.all_fixtures()[0]  # f1, cross-genome
    rank = _build(fixture)
    rank.run()
    cont = _build(fixture, continuous_scoring=True)
    cont.run()

    rank_blocks = _blocks(rank)
    cont_blocks = _blocks(cont)
    # same chromosome-pair coverage
    assert {(b[0], b[1]) for b in rank_blocks} == {(b[0], b[1]) for b in cont_blocks}
    # the strong plus block dominates under both scorings
    assert max(b[3] for b in rank_blocks) >= 20
    assert max(b[3] for b in cont_blocks) >= 20
    for res in cont.resls:
        for p in res.pvaluels:
            assert 0.0 <= p <= 1.0


def test_continuous_chromosomes_mode_runs():
    """The chromosome-pair comparison grades continuously within every
    (chr1, chr2, gene2) ranking group."""
    fixture = conftest.all_fixtures()[0]
    engine = _build(fixture, comparison="chromosomes", continuous_scoring=True)
    engine.run()
    assert engine.resls
    assert float(engine.gradings.max()) <= 50.0
    assert float(engine.gradings.min()) > 0.0


def test_continuous_determinism_double_run(tmp_path):
    """Two fresh engines with continuous scoring export identical bytes."""
    fixture = conftest.all_fixtures()[2]  # f3, tie-heavy
    outputs = []
    for tag in ("a", "b"):
        engine = _build(fixture, continuous_scoring=True)
        engine.run()
        engine.export(f"cont_{tag}", tmp_path)
        outputs.append(
            (
                (tmp_path / f"cont_{tag}.coll").read_bytes(),
                (tmp_path / f"cont_{tag}.blockinfo").read_bytes(),
            )
        )
    assert outputs[0] == outputs[1]


def test_continuous_sunset_diagonal_surfaces_as_own_block():
    """A shifted diagonal of weak secondary hits (bitscore 100 against a
    best of 800) is absorbed into the strong chain's DP parents under
    rank buckets and dies anchor-by-anchor at extraction; continuous
    scoring demotes it below the strong chain's reach, so the coherent
    weak structure stands as its own low-score block."""
    n, shift = 30, 8
    bed1 = pl.DataFrame(
        {
            "chrom": ["chrA"] * n,
            "name": [f"gA_{i:03d}" for i in range(1, n + 1)],
            "strand": ["+"] * n,
            "chromStart": [i * 1000 for i in range(n)],
            "chromEnd": [i * 1000 + 900 for i in range(n)],
        }
    )
    bed2 = pl.DataFrame(
        {
            "chrom": ["chrB"] * n,
            "name": [f"gB_{i:03d}" for i in range(1, n + 1)],
            "strand": ["+"] * n,
            "chromStart": [i * 1000 for i in range(n)],
            "chromEnd": [i * 1000 + 900 for i in range(n)],
        }
    )
    pairs = [(f"gA_{i:03d}", f"gB_{i:03d}", 800) for i in range(1, n + 1)]
    pairs += [
        (f"gA_{i:03d}", f"gB_{i + shift:03d}", 100) for i in range(1, n + 1 - shift)
    ]
    pairs.sort()
    blast = pl.DataFrame(
        {
            "gene1": [p[0] for p in pairs],
            "gene2": [p[1] for p in pairs],
            "bitscore": [p[2] for p in pairs],
        }
    )

    def run(cont):
        engine = power3.Collinearity(
            bed1=bed1.clone(),
            bed2=bed2.clone(),
            blast=blast.clone(),
            tandem_window=0,
            continuous_scoring=cont,
        )
        engine.run()
        return _blocks(engine)

    rank_blocks = run(False)
    cont_blocks = run(True)
    # both modes report the strong 30-anchor diagonal
    assert ("chrA", "chrB", "plus", 30, (1, 30), (1, 30)) in rank_blocks
    assert ("chrA", "chrB", "plus", 30, (1, 30), (1, 30)) in cont_blocks
    # only continuous scoring separates the weak shifted diagonal
    weak = ("chrA", "chrB", "plus", n - shift, (1, n - shift), (1 + shift, n))
    assert weak in cont_blocks
    assert weak not in rank_blocks
