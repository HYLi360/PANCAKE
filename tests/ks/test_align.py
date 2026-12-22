#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Codon-preserving alignment: fast path, indels and NW optimality."""

import random

import pytest

from pancake.ks.align import (
    _needleman_wunsch,
    align_codons,
    reverse_complement,
    translate,
)


def test_translate_and_partial_codon():
    assert translate("ATGGCTTAA") == "MA*"
    assert translate("ATGGCT") == "MA"
    assert translate("ATGGCTN") == "MA"
    assert translate("ATGGCTNNA") == "MAX"


def test_reverse_complement():
    assert reverse_complement("ATGGCT") == "AGCCAT"


def test_equal_length_cds_pairs_positionally():
    pairs = align_codons("GCTGCTTAA", "GCTGCTTAC")
    assert pairs == [("GCT", "GCT"), ("GCT", "GCT"), ("TAA", "TAC")]


def test_indel_becomes_codon_gap():
    pairs = align_codons("ATGGCT", "ATGGCTGCT")
    assert [first for first, _ in pairs] == ["ATG", None, "GCT"]
    assert [second for _, second in pairs] == ["ATG", "GCT", "GCT"]

    reverse = align_codons("ATGGCTGCT", "ATGGCT")
    assert [first for first, _ in reverse] == ["ATG", "GCT", "GCT"]
    assert [second for _, second in reverse] == ["ATG", None, "GCT"]


def test_empty_side_returns_no_pairs():
    assert align_codons("", "ATGGCT") == []
    assert align_codons("ATG", "") == []


def _reference_score(
    first: str,
    second: str,
    *,
    match: float = 2.0,
    mismatch: float = -1.0,
    gap: float = -2.0,
) -> float:
    n, m = len(first), len(second)
    table = [[0.0] * (m + 1) for _ in range(n + 1)]
    for row in range(1, n + 1):
        table[row][0] = row * gap
    for column in range(1, m + 1):
        table[0][column] = column * gap
    for row in range(1, n + 1):
        for column in range(1, m + 1):
            score = match if first[row - 1] == second[column - 1] else mismatch
            table[row][column] = max(
                table[row - 1][column - 1] + score,
                table[row - 1][column] + gap,
                table[row][column - 1] + gap,
            )
    return table[n][m]


def _alignment_score(first: str, second: str) -> float:
    total = 0.0
    for left, right in zip(first, second, strict=True):
        if left == "-" or right == "-":
            total += -2.0
        elif left == right:
            total += 2.0
        else:
            total += -1.0
    return total


def test_needleman_wunsch_matches_reference_on_random_sequences():
    random.seed(7)
    alphabet = "ACDEFGHIKLMNPQRSTVWY"
    for _ in range(100):
        first = "".join(
            random.choice(alphabet) for _ in range(random.randint(1, 12))
        )
        second = "".join(
            random.choice(alphabet) for _ in range(random.randint(1, 12))
        )
        aligned_first, aligned_second = _needleman_wunsch(first, second)
        assert len(aligned_first) == len(aligned_second)
        assert (
            _alignment_score(aligned_first, aligned_second)
            == pytest.approx(_reference_score(first, second))
        )


def test_compensating_indels_equal_length_cds_not_skipped():
    """equal-length CDSs with net-zero compensating indels must be
    protein-aligned instead of blindly zipped positionally (which frame-shifts the core)."""
    from pancake.ks.ng86 import ng86, ng86_cds

    # 20 diverse conserved codons (no repeats), with 1 synonymous change (GCT -> GCC)
    core_a = (
        "ATGCGTAACGACTGTCAGGAAGGGCATATCCTGAAAATGTTTCCGAGCACGTGGTACGTG"
    )
    core_b = (
        "ATGCGTAACGACTGTCAGGAAGGGCATATCCTGAAAATGTTTCCGAGCACGTGGTACGTC"
    )  # GTG -> GTC (Val -> Val, pure synonymous!)
    # Compensating 1-codon indels at opposite ends -> EQUAL total length (22 codons each)!
    cds1 = "GCT" + core_a + "TAA"
    cds2 = core_b + "TTT" + "TAA"
    assert len(cds1) == len(cds2)

    pairs = align_codons(cds1, cds2)
    matched = [(a, b) for a, b in pairs if a is not None and b is not None]
    assert len(matched) >= 20  # Core 20 codons + stop aligned, NOT shifted!

    res = ng86_cds(cds1, cds2)
    res_from_pairs = ng86(pairs)
    assert res.codons == res_from_pairs.codons >= 20
    assert res.ka == pytest.approx(0.0, abs=1e-9)
    assert res.ks == pytest.approx(res_from_pairs.ks, rel=1e-9)
    assert 0.0 < res.ks < 0.20  # Without alignment, shifted core inflates Ks >> 1 or NaN!


def test_affine_blosum62_cython_matches_python_reference():
    """Gotoh affine-gap BLOSUM62 Cython kernel matches Python bit-for-bit."""
    from pancake.ks.align import _affine_blosum62_align, _affine_blosum62_align_py

    rng = random.Random(20261219)
    alphabet = "ARNDCQEGHILKMFPSTWYVX*"
    for _ in range(100):
        s1 = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 28)))
        s2 = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 28)))
        assert _affine_blosum62_align(s1, s2) == _affine_blosum62_align_py(s1, s2)

    # Affine gap opening prefers one contiguous 3-aa gap over scattered 1-aa gaps
    a1, a2 = _affine_blosum62_align("MKVLFGTRQWSP", "MKVTRQWSP")
    assert a2.count("-") == 3 and "---" in a2
