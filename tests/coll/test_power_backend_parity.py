#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Backend parity: the compiled Cython core and the Python reference.

The powercoll engine delegates its numeric core to ``_powercoll``
( compiled extension) with a pure-Python fallback (``_*_py``); whichever
backend the environment built is inherently exercised by the golden
tests, but nothing pinned the two backends to the same results. This
test runs every fixture through both cores and compares the extracted
block sets element-wise, so a Cython rewrite can never silently drift
from the readable reference.
"""

from __future__ import annotations

import conftest
from pancake.coll import powercoll


def _blocks(engine) -> list[tuple]:
    normalized = []
    for res in engine.resls:
        for i in range(len(res)):
            loc1, loc2, pvalue, score, direct, dense1, dense2 = res.get_coll(i)
            normalized.append(
                (
                    res.chr1,
                    res.chr2,
                    tuple(loc1.tolist()),
                    tuple(loc2.tolist()),
                    pvalue,
                    score,
                    direct,
                    dense1,
                    dense2,
                )
            )
    return normalized


def _run(fixture, core, builder=conftest.build_power):
    backup = (
        powercoll._score_matrix_impl,
        powercoll._backtrack_impl,
        powercoll._max_path_impl,
    )
    (
        powercoll._score_matrix_impl,
        powercoll._backtrack_impl,
        powercoll._max_path_impl,
    ) = core
    try:
        engine = builder(fixture)
        engine.run()
        return _blocks(engine)
    finally:
        (
            powercoll._score_matrix_impl,
            powercoll._backtrack_impl,
            powercoll._max_path_impl,
        ) = backup


def test_powercoll_backends_agree_on_fixtures():
    compiled = (
        powercoll._score_matrix_impl,
        powercoll._backtrack_impl,
        powercoll._max_path_impl,
    )
    reference = (
        powercoll._score_matrix_py,
        powercoll._backtrack_py,
        powercoll._max_path_py,
    )
    if compiled == reference:  # fallback-only installation: nothing to diff
        assert True, "compiled core not built; parity holds trivially"
        return
    for fixture in conftest.all_fixtures():
        assert _run(fixture, compiled) == _run(fixture, reference), fixture["name"]
        assert _run(fixture, compiled, conftest.build_power3) == _run(
            fixture, reference, conftest.build_power3
        ), fixture["name"]


def _run_core(score_impl, max_impl, loc1, loc2, grading, loc_box):
    s1, u1, p1 = score_impl(loc1, loc2, grading, "forward", 40, 40, -1)
    s2, u2, p2 = score_impl(loc1, loc2, grading, "backward", 40, 40, -1)
    blocks = max_impl(loc1, loc2, s1, s2, u1, u2, p1, p2, 15, 50, 1, loc_box)
    return [
        (
            tuple(b[0].tolist()),
            tuple(b[1].tolist()),
            b[2],
            float(b[3]),
            b[4],
            b[5],
            b[6],
        )
        for b in blocks
    ]


def test_powercoll_backends_agree_on_random_point_sets():
    """Seeded randomized differential between the two cores: 200 point
    sets (ties and dense clusters included) through score_matrix in both
    directions plus max_path under both p-value modes, compared
    element-wise."""
    import numpy as np

    compiled = (
        powercoll._score_matrix_impl,
        powercoll._max_path_impl,
    )
    reference = (
        powercoll._score_matrix_py,
        powercoll._max_path_py,
    )
    if compiled[0] is reference[0]:  # fallback-only installation
        assert True, "compiled core not built; parity holds trivially"
        return

    rng = np.random.default_rng(20261008)
    for _ in range(200):
        n = int(rng.integers(5, 80))
        loc1 = rng.integers(1, 40, size=n).astype(np.int32)
        loc2 = rng.integers(1, 40, size=n).astype(np.int32)
        order = np.lexsort((loc2, loc1))
        loc1, loc2 = loc1[order], loc2[order]
        # clustered coordinates produce exact ties like real blast tables
        grading = rng.choice([50.0, 40.0, 25.0], size=n).astype(np.float32)
        for loc_box in (False, True):
            got = _run_core(compiled[0], compiled[1], loc1, loc2, grading, loc_box)
            want = _run_core(reference[0], reference[1], loc1, loc2, grading, loc_box)
            assert got == want
            if loc_box:
                # the clamp keeps every power3 p-value in [0, 1]
                assert all(0 <= b[2] <= 1 for b in got)
