#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""NG86 site/difference counting and Jukes-Cantor correction."""

import math

import pytest

from pancake.ks.codons import (
    CODONS,
    STOP_CODONS,
    codon_difference,
    codon_site_counts,
)
from pancake.ks.ng86 import ng86


def test_site_counts_known_codons():
    # TTT: only T<->C at position 3 is synonymous -> 1/3 synonymous sites.
    synonymous, nonsynonymous = codon_site_counts("TTT")
    assert synonymous == pytest.approx(1 / 3)
    assert nonsynonymous == pytest.approx(8 / 3)
    # GCT: all three changes at position 3 are synonymous -> 1 site.
    synonymous, nonsynonymous = codon_site_counts("GCT")
    assert synonymous == pytest.approx(1.0)
    assert nonsynonymous == pytest.approx(2.0)


def test_difference_averages_shortest_paths():
    # TTT -> TCC differs at positions 2 and 3; either order gives one
    # synonymous and one nonsynonymous step.
    synonymous, nonsynonymous = codon_difference("TTT", "TCC")
    assert synonymous == pytest.approx(1.0)
    assert nonsynonymous == pytest.approx(1.0)


def test_difference_paths_sum_to_changed_positions():
    sense = [codon for codon in CODONS if codon not in STOP_CODONS]
    for first in sense:
        for second in sense:
            synonymous, nonsynonymous = codon_difference(first, second)
            if math.isnan(synonymous):
                continue
            changed = sum(a != b for a, b in zip(first, second))
            assert synonymous + nonsynonymous == pytest.approx(changed)


def test_identical_sequences_have_zero_distances():
    result = ng86([("GCT", "GCT")] * 50)
    assert result.ks == 0.0
    assert result.ka == 0.0
    assert result.note == "identical"
    assert result.codons == 50


def test_one_synonymous_change_matches_jukes_cantor():
    # 100 codons, one synonymous change: pS = 1/100.
    result = ng86([("GCT", "GCT")] * 99 + [("GCT", "GCC")])
    expected = -0.75 * math.log(1 - 4 / 3 * 0.01)
    assert result.ks == pytest.approx(expected)
    assert result.ka == 0.0
    assert result.syn_diffs == pytest.approx(1.0)
    assert result.non_diffs == pytest.approx(0.0)


def test_one_nonsynonymous_change_raises_ka_only():
    result = ng86([("GCT", "GCT")] * 99 + [("GCT", "ACT")])
    assert result.ks == 0.0
    assert result.ka > 0.0
    assert result.non_diffs == pytest.approx(1.0)


def test_saturation_is_nan_not_infinite():
    result = ng86([("TTT", "TTC")])
    assert math.isnan(result.ks)
    assert "saturated_ks" in result.note


def test_gap_columns_and_stops_are_removed_pairwise():
    result = ng86(
        [("GCT", None), (None, "GCT"), ("TAA", "TAA")]
        + [("GCT", "GCT")] * 10
    )
    assert result.codons == 10
    assert result.ks == 0.0


def test_empty_alignment_has_no_estimate():
    result = ng86([])
    assert result.codons == 0
    assert math.isnan(result.ks)
    assert result.note == "no_valid_codons"
