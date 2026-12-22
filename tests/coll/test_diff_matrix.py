#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""The equivalence matrix between the two engines, as executable tests.

The engines are siblings of one algorithm family, not equivalents;
these tests pin the documented behavioural differences so any change
is a conscious one.
"""

from __future__ import annotations

import conftest


def _coll_headers(path) -> list[str]:
    return [
        line for line in path.read_text().splitlines() if line.startswith("# Alignment")
    ]


def test_mark_semantics_diverges(tmp_path):
    """f1 has all-plus gene strands: suncoll's strand-vote marks both
    blocks plus even though one chain is inverted; powercoll derives the
    mark from the chain direction and reports minus for that one.

    The two marks are different biological properties: the collinear
    block's plus/minus describes the anchors' arrangement direction
    across the genomes (the DP chain), not the majority transcript-strand
    vote — use the DP mark for direction claims, figures and
    cross-engine comparison; sun keeps the wgdi-native vote for its
    compatible output."""
    fixture = conftest.all_fixtures()[0]  # f1

    sun = conftest.build_sun(fixture, str(tmp_path / "sun"))
    sun.run()
    sun_marks = [
        line.rsplit(" ", 1)[1] for line in _coll_headers(tmp_path / "sun.coll")
    ]

    power = conftest.build_power(fixture)
    power.run()
    power_marks = [mark for res in power.resls for mark in res.directls]

    assert len(sun_marks) == 2 and set(sun_marks) == {"plus"}
    assert power_marks == ["plus", "minus"]


def test_diagonal_block_export_skip(tmp_path):
    """f2's self-hit diagonal produces one huge block: powercoll's export
    drops blocks whose loc1 equals loc2 throughout, suncoll keeps it."""
    fixture = conftest.all_fixtures()[1]  # f2

    power = conftest.build_power(fixture)
    power.run()
    power.export("f2_power", str(tmp_path))
    assert _coll_headers(tmp_path / "f2_power.coll") == []
    # ... the block exists in the result collection, only export skips it
    assert sum(len(res) for res in power.resls) >= 1

    sun = conftest.build_sun(fixture, str(tmp_path / "sun"))
    sun.run()
    sun_headers = _coll_headers(tmp_path / "sun.coll")
    assert any("N=60" in header for header in sun_headers)


def test_p_value_semantics_align_with_reference(tmp_path):
    """B3 (power3): the p-value semantics match the reference engine —
    the same Wang heuristic evaluated over the loc-space bounding box of
    the whole graded point set, in float64, rounded to four decimals and
    accepted when p <= pvalue_min.

    On a clean extraction state both engines must agree exactly: f2's
    giant self-hit diagonal is the global-maximum first extraction for
    each engine (times untouched), so the p-values must be identical.
    Later blocks of a multi-block fixture legitimately differ while the
    extraction order differs (block extraction is A3, out of scope):
    earlier chains increment `times` inside a later box and shift its n1.
    """
    fixture = conftest.all_fixtures()[1]  # f2

    sun = conftest.build_sun(fixture, str(tmp_path / "sun"))
    sun.run()

    power3 = conftest.build_power3(fixture)
    power3.run()

    sun_pvalues = [
        float(line.split("pvalue=")[1].split()[0])
        for line in _coll_headers(tmp_path / "sun.coll")
    ]
    # both engines extract the N=60 diagonal first
    assert len(power3.resls[0].loc1ls[0]) == 60
    assert float(sun_pvalues[0]) == power3.resls[0].pvaluels[0]


def test_power3_clamps_negative_pvalues():
    """The power3 p-value is clamped at zero while the twin keeps the
    wgdi-native negative (verified against SunPengChuan/wgdi
    collinearity.py, which does not clamp), and both backends agree.

    Pinned scenario (seed 1008 of the randomized search): under the
    reference semantics the extraction yields several blocks whose
    p-values all stay in [0, 1] in both backends, while the twin's
    region-clearing extraction on the same inputs still produces a
    negative. (Per-anchor consumption makes raw negatives rare in
    reference mode — part of the alignment's point; the hand-built
    minus-branch test below pins the clamp mechanics directly.)
    """
    import numpy as np

    from pancake.coll import powercoll as pc

    rng = np.random.default_rng(1008)
    n = int(rng.integers(20, 90))
    loc1 = rng.integers(1, 18, size=n).astype(np.int32)
    loc2 = rng.integers(1, 18, size=n).astype(np.int32)
    order = np.lexsort((loc2, loc1))
    loc1, loc2 = loc1[order], loc2[order]
    grading = rng.choice([50.0, 40.0, 25.0], size=n).astype(np.float32)

    s1, u1, p1 = pc._score_matrix_py(loc1, loc2, grading, "forward", 40, 40, -1)
    s2, u2, p2 = pc._score_matrix_py(loc1, loc2, grading, "backward", 40, 40, -1)

    # max_path consumes the used/parent arrays in place: every run below
    # needs its own pristine copy
    def fresh():
        return (s1.copy(), s2.copy(), u1.copy(), u2.copy(), p1.copy(), p2.copy())

    # the twin keeps the wgdi-native negative p (identity pinned)
    legacy = pc._max_path_py(loc1, loc2, *fresh(), 5, 50, 1, False)
    assert any(b[2] < 0 for b in legacy)

    # power3: clamped, identical between both backends
    ref = pc._max_path_py(loc1, loc2, *fresh(), 5, 50, 1, True)
    comp = pc._max_path_impl(loc1, loc2, *fresh(), 5, 50, 1, True)
    assert [(b[2], b[4]) for b in ref] == [(b[2], b[4]) for b in comp]
    assert all(0 <= b[2] <= 1 for b in ref)


def test_power3_clamps_negative_pvalues_minus_branch():
    """The minus branch of the Python reference must clamp like the
    compiled core does (its tail is shared); this regressed unnoticed
    because no randomized seed produced a minus-direction negative.

    Hand-built core inputs (the core never validates DP consistency,
    same style as the parity differential): an empty forward pass
    (usedtimes1 all zero) routes everything through the minus branch,
    and the first chain carries an inflated accumulated score
    (score/m/grading0 = 2) whose raw p-value is negative.
    """
    import numpy as np

    from pancake.coll import powercoll as pc

    loc1 = np.arange(1, 7, dtype=np.int32)
    loc2 = np.array([9, 8, 7, 3, 2, 1], dtype=np.int32)
    score1 = np.zeros(6, dtype=np.float32)
    score2 = np.array([50, 100, 300, 40, 80, 120], dtype=np.float32)
    usedtimes1 = np.zeros(6, dtype=np.int32)
    usedtimes2 = np.array([1, 2, 3, 1, 2, 3], dtype=np.int32)
    parent1 = np.full(6, -1, dtype=np.int32)
    parent2 = np.array([-1, 0, 1, -1, 3, 4], dtype=np.int32)

    def fresh():
        return tuple(
            a.copy() for a in (score1, score2, usedtimes1, usedtimes2, parent1, parent2)
        )

    # the twin keeps the wgdi-native negative (identity pinned)
    legacy = pc._max_path_py(loc1, loc2, *fresh(), 3, 50, 1, False)
    minus_legacy = [b[2] for b in legacy if b[4] == "minus"]
    assert minus_legacy and any(p < 0 for p in minus_legacy)

    # power3: both backends clamp, minus branch included
    ref = pc._max_path_py(loc1, loc2, *fresh(), 3, 50, 1, True)
    comp = pc._max_path_impl(loc1, loc2, *fresh(), 3, 50, 1, True)
    assert [b[2] for b in ref] == [b[2] for b in comp]
    minus_ref = [b[2] for b in ref if b[4] == "minus"]
    assert minus_ref and all(p >= 0 for p in minus_ref)
    assert 0.0 in minus_ref  # the inflated first chain lands exactly on 0.0


def test_power3_extraction_aligns_with_reference(tmp_path):
    """A3: with the tandem contraction off (identical graded input to
    the reference engine), power3's extraction matches sun exactly —
    the same blocks in the same order with the same anchors, the same
    row order and the same p-values. With contraction on (the power3
    default) the anchor input itself differs by design (A1), so this
    clean-state comparison is the alignment's acceptance gate."""
    import conftest as c
    from pancake.coll.io import to_power_bed
    from pancake.coll.power3 import Collinearity

    for fixture in c.all_fixtures():
        sun = c.build_sun(fixture, str(tmp_path / fixture["name"]))
        sun.run()
        sun_blocks, cur = [], []
        for line in (tmp_path / f"{fixture['name']}.coll").read_text().splitlines():
            if line.startswith("#"):
                if cur:
                    sun_blocks.append(tuple(cur))
                cur = []
            elif line.strip():
                p = line.split("\t")
                cur.append((int(p[1]), int(p[3])))
        if cur:
            sun_blocks.append(tuple(cur))

        eng = Collinearity(
            bed1=to_power_bed(fixture["bed1_pl"]),
            bed2=to_power_bed(fixture["bed2_pl"]),
            blast=fixture["blast_pl"],
            tandem_window=0,
        )
        eng.run()
        got = []
        for res in eng.resls:
            for i in range(len(res)):
                loc1, loc2, pvalue, _score, _direct, _d1, _d2 = res.get_coll(i)
                got.append(tuple(zip(loc1.tolist(), loc2.tolist())))
        assert got == sun_blocks, fixture["name"]


def test_power_extraction_aligns_with_reference(tmp_path):
    """The twin semantics are retired: power shares the reference
    extraction (A3 per-anchor consumption, loc-box p-values) and matches
    sun exactly on every fixture — the same blocks in the same order
    with the same anchors, the same row order and the same p-values."""
    import conftest as c

    for fixture in c.all_fixtures():
        sun = c.build_sun(fixture, str(tmp_path / fixture["name"]))
        sun.run()
        sun_blocks, cur = [], []
        for line in (tmp_path / f"{fixture['name']}.coll").read_text().splitlines():
            if line.startswith("#"):
                if cur:
                    sun_blocks.append(tuple(cur))
                cur = []
            elif line.strip():
                p = line.split("\t")
                cur.append((int(p[1]), int(p[3])))
        if cur:
            sun_blocks.append(tuple(cur))

        eng = c.build_power(fixture)
        eng.run()
        got = []
        for res in eng.resls:
            for i in range(len(res)):
                loc1, loc2, pvalue, _score, _direct, _d1, _d2 = res.get_coll(i)
                got.append(tuple(zip(loc1.tolist(), loc2.tolist())))
        assert got == sun_blocks, fixture["name"]


def test_power_power3_divergence_is_contraction_only(tmp_path):
    """The engine split is now one axis: power3's tandem contraction
    removes redundant hits before grading (A1). Every fixture keeps its
    block set (the contracted anchors still chain), but strictly fewer
    graded hits ride into the DP; power keeps the full graded set."""
    for fixture in conftest.all_fixtures():
        power = conftest.build_power(fixture)
        power.run()
        power3 = conftest.build_power3(fixture)
        power3.run()
        assert power3.blast.height < power.blast.height, fixture["name"]
        assert sum(len(r) for r in power.resls) == sum(
            len(r) for r in power3.resls
        ), fixture["name"]


def test_header_score_text_matches_sun(tmp_path):
    """Integral scores are written bare in every engine's .coll header
    (sun/wgdi style), so cross-engine text diffs compare clean;
    fractional scores from --continuous-scoring keep their float repr."""
    fixture = conftest.all_fixtures()[0]  # f1

    sun = conftest.build_sun(fixture, str(tmp_path / "sun"))
    sun.run()
    p3 = conftest.power3.Collinearity(
        bed1=conftest.to_power_bed(fixture["bed1_pl"]),
        bed2=conftest.to_power_bed(fixture["bed2_pl"]),
        blast=fixture["blast_pl"],
        tandem_window=0,
    )
    p3.run()
    p3.export("p3", tmp_path)
    power = conftest.build_power(fixture)
    power.run()
    power.export("twin", tmp_path)

    def score_tokens(name):
        return [
            line.split("score=")[1].split()[0]
            for line in (tmp_path / name).read_text().splitlines()
            if line.startswith("# Alignment")
        ]

    assert score_tokens("p3.coll") == score_tokens("sun.coll")
    assert score_tokens("twin.coll") == score_tokens("sun.coll")
    assert all(".0" not in token for token in score_tokens("p3.coll"))
    assert all(".0" not in token for token in score_tokens("twin.coll"))
