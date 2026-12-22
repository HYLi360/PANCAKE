#  Copyright (c) 2026 hyli360
#  Operon (and any official addons) is libre-software, licensed under BSD-2
#  See license file on the repo root
#  SPDX-License-Identifier: BSD-2-Clause
"""Multiple-testing correction for the power3 engine.

The extraction gate ``p <= pvalue_min`` is lossless w.r.t. the q gate
(q >= p for both BH and Bonferroni), so the correction is applied to
the extracted block family and removes blocks whose adjusted p exceeds
q_min. Default ``fdr_method="none"`` keeps every block — the frozen
outputs stay byte-stable.
"""

from __future__ import annotations

import numpy as np

import conftest
from pancake.coll.powercoll import (
    CollRes,
    _bh_qvalues,
    _bonferroni_qvalues,
)


def test_bh_qvalues_known_vectors():
    # hand-computed: raw K/rank scaling, then monotone from the right
    assert np.allclose(_bh_qvalues([0.005, 0.01, 0.03, 0.04]), [0.02, 0.02, 0.04, 0.04])
    # input order must not matter (per-element mapping follows the p)
    assert np.allclose(_bh_qvalues([0.04, 0.01, 0.03, 0.005]), [0.04, 0.02, 0.04, 0.02])
    # monotone enforcement pulls larger ranks down
    assert np.allclose(
        _bh_qvalues([0.001, 0.008, 0.039, 0.04, 0.2]), [0.005, 0.02, 0.05, 0.05, 0.2]
    )
    assert _bh_qvalues([]).size == 0


def test_bonferroni_qvalues():
    assert np.allclose(
        _bonferroni_qvalues([0.01, 0.04, 0.03, 0.005]), [0.04, 0.16, 0.12, 0.02]
    )
    # clipping at 1
    assert np.allclose(_bonferroni_qvalues([0.7, 0.9]), [1.0, 1.0])
    assert _bonferroni_qvalues([]).size == 0


def _engine_with_blocks(pvalues: list[list[float]]):
    """An engine whose resls are replaced by synthetic single-block
    CollRes objects carrying the given p-values (grading not run)."""
    fixture = conftest.all_fixtures()[0]
    engine = conftest.build_power3(fixture)
    engine.resls = []
    for chr_idx, ps in enumerate(pvalues):
        res = CollRes(f"chrA{chr_idx}", f"chrB{chr_idx}")
        for p in ps:
            res.add_coll(
                loc1=np.arange(1, 16, dtype=np.int32),
                loc2=np.arange(1, 16, dtype=np.int32),
                pvalue=p,
                score=700.0,
                direct="plus",
                dense1=1.0,
                dense2=1.0,
            )
        engine.resls.append(res)
    return engine


def test_apply_fdr_bh_keeps_small_family():
    engine = _engine_with_blocks([[0.001, 0.02, 0.2, 0.9]])
    engine.fdr_method = "bh"
    engine.pvalue_min = 0.05
    dropped = engine._apply_fdr()
    assert dropped == 2
    assert engine.resls[0].pvaluels == [0.001, 0.02]


def test_apply_fdr_drops_empty_chr_pairs():
    engine = _engine_with_blocks([[0.001], [0.9], [0.02, 0.4]])
    engine.fdr_method = "bh"
    engine.pvalue_min = 0.05
    # K=4: q = [0.004, 0.9, 0.04, 0.4] -> the middle pair loses everything
    dropped = engine._apply_fdr()
    assert dropped == 2
    assert [res.chr1 for res in engine.resls] == ["chrA0", "chrA2"]
    assert engine.resls[0].pvaluels == [0.001]
    assert engine.resls[1].pvaluels == [0.02]


def test_apply_fdr_bonferroni_matches_min_kp():
    engine = _engine_with_blocks([[0.01, 0.03]])
    engine.fdr_method = "bonferroni"
    engine.pvalue_min = 0.05
    # K=2: q = [0.02, 0.06] -> only the first survives
    assert engine._apply_fdr() == 1
    assert engine.resls[0].pvaluels == [0.01]


def test_engine_fdr_default_none_is_noop():
    fixture = conftest.all_fixtures()[2]  # f3, multi-block
    plain = conftest.build_power3(fixture)
    plain.run()
    noop = conftest.build_power3(fixture)
    noop.fdr_method = "bh"
    noop.pvalue_min = 1.0  # q <= 1 keeps everything
    noop.run()
    assert len(plain.resls) == len(noop.resls)
    assert plain.resls[0].pvaluels == noop.resls[0].pvaluels


def test_engine_fdr_bh_matches_reference_computation():
    """The engine's survivors equal an offline BH over the unfiltered
    run's p-value family at the same q_min."""
    fixture = conftest.all_fixtures()[2]  # f3, multi-block
    unfiltered = conftest.build_power3(fixture)
    unfiltered.run()
    pvalues = [p for res in unfiltered.resls for p in res.pvaluels]

    filtered = conftest.build_power3(fixture)
    filtered.fdr_method = "bh"
    filtered.pvalue_min = 0.05
    filtered.run()
    survivors = [p for res in filtered.resls for p in res.pvaluels]

    q = _bh_qvalues([max(0.0, float(p)) for p in pvalues])
    expected = [p for p, qi in zip(pvalues, q) if qi <= 0.05]
    assert survivors == expected
