#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Backend parity and loud-fallback tests for Cython-accelerated NG86."""

from __future__ import annotations

import importlib
import logging
import math
import random
import sys

import pytest

from pancake.ks.align import _needleman_wunsch, _needleman_wunsch_py, align_codons
from pancake.ks.codons import CODONS, STOP_CODONS
from pancake.ks.io import CdsSource, CollPair
from pancake.ks.ng86 import (
    Ng86Result,
    _count_equal_cds_py,
    _ng86_equal_cds,
    _ng86_py,
    _result_from_counts,
    ng86,
    ng86_cds,
    ng86_cds_batch,
)
from pancake.ks.run import KsConfig, compute_pairs
from pancake.runtime import use_threads

_NG86_MOD = sys.modules["pancake.ks.ng86"]


def _results_equal(left: Ng86Result, right: Ng86Result) -> bool:
    return (
        left.codons == right.codons
        and left.note == right.note
        and left.syn_sites == right.syn_sites
        and left.non_sites == right.non_sites
        and left.syn_diffs == right.syn_diffs
        and left.non_diffs == right.non_diffs
        and (
            (math.isnan(left.ka) and math.isnan(right.ka))
            or left.ka == right.ka
        )
        and (
            (math.isnan(left.ks) and math.isnan(right.ks))
            or left.ks == right.ks
        )
    )


def test_cython_backend_is_active():
    assert _NG86_MOD._BACKEND == "cython"


def test_all_64x64_codon_pairs_match_python_reference():
    for first in CODONS:
        for second in CODONS:
            cy = ng86([(first, second)])
            py = _ng86_py([(first, second)])
            assert _results_equal(cy, py), (first, second, cy, py)


def test_random_and_edge_case_codon_pairs_match_python_reference():
    rng = random.Random(12345)
    extras = [None, "", "AT", "ATCG", "NNN", "gct", "ttt", "TAA", "TGA", "ééé"]
    pool = list(CODONS) + extras

    # Random mixed batches, including generators and non-tuple 2-iterables.
    for _ in range(100):
        length = rng.randint(0, 120)
        pairs = [(rng.choice(pool), rng.choice(pool)) for _ in range(length)]
        cy_list = ng86(pairs)
        cy_gen = ng86(pair for pair in pairs)
        cy_lists = ng86([list(pair) for pair in pairs])
        py = _ng86_py(pairs)
        assert _results_equal(cy_list, py)
        assert _results_equal(cy_gen, py)
        assert _results_equal(cy_lists, py)


def test_zero_synonymous_sites_note_matches_reference():
    # ATG (Met) and TGG (Trp) each have 0 synonymous sites.
    pairs = [("ATG", "ATG"), ("TGG", "TGG"), ("ATG", "TGG")]
    cy = ng86(pairs)
    py = _ng86_py(pairs)
    assert _results_equal(cy, py)
    assert "no_synonymous_sites" in cy.note


def test_invalid_pair_arity_raises_value_error():
    with pytest.raises(ValueError):
        ng86([("GCT",)])  # type: ignore[list-item]
    with pytest.raises(ValueError):
        ng86([("GCT", "GCT", "GCT")])  # type: ignore[list-item]


def test_equal_cds_fast_path_matches_python_reference():
    rng = random.Random(99)
    alphabet = "TCAGtcagN"
    for length in (0, 1, 2, 3, 4, 5, 30, 91, 302):
        seq1 = "".join(rng.choice(alphabet) for _ in range(length))
        seq2 = "".join(rng.choice(alphabet) for _ in range(length))
        cy = _ng86_equal_cds(seq1, seq2)
        py = _result_from_counts(*_count_equal_cds_py(seq1, seq2))
        assert _results_equal(cy, py), (length, cy, py)

    # Trailing 1-2 leftover bases with equal codon counts.
    cy = _ng86_equal_cds("GCTgccA", "GCTgctTT")
    py = _result_from_counts(*_count_equal_cds_py("GCTgccA", "GCTgctTT"))
    assert _results_equal(cy, py)

    with pytest.raises(ValueError, match="equal codon counts"):
        _ng86_equal_cds("GCTGCT", "GCT")


def test_needleman_wunsch_cython_matches_python_reference():
    rng = random.Random(2026)
    alphabet = "ACDEFGHIKLMNPQRSTVWY*X"
    for _ in range(100):
        s1 = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 25)))
        s2 = "".join(rng.choice(alphabet) for _ in range(rng.randint(0, 25)))
        assert _needleman_wunsch(s1, s2) == _needleman_wunsch_py(s1, s2)
        assert _needleman_wunsch(
            s1, s2, match=3.0, mismatch=-2.0, gap=-1.5
        ) == _needleman_wunsch_py(
            s1, s2, match=3.0, mismatch=-2.0, gap=-1.5
        )


def test_loud_cpython_fallback_when_extension_missing(monkeypatch, caplog):
    """When pancake.ks._ng86 cannot be imported, fallback warns loudly."""
    saved_ext = sys.modules.get("pancake.ks._ng86")
    monkeypatch.setitem(sys.modules, "pancake.ks._ng86", None)
    try:
        with (
            caplog.at_level(logging.WARNING, logger="pancake.ks.ng86"),
            pytest.warns(RuntimeWarning, match=r"pancake\.ks\._ng86"),
        ):
            reloaded = importlib.reload(_NG86_MOD)

        assert reloaded._BACKEND == "python"
        assert any(
            "pancake.ks._ng86" in record.message
            and "pure-Python" in record.message
            for record in caplog.records
        )

        # Fallback produces identical results to the compiled path.
        sample = [("GCT", "GCT")] * 49 + [("GCT", "GCC")]
        result = reloaded.ng86(sample)
        expected = -0.75 * math.log(1.0 - 4.0 / 3.0 * (1.0 / 50.0))
        assert result.codons == 50
        assert result.ks == pytest.approx(expected)
        assert result.ka == 0.0

        cds_batch = reloaded.ng86_cds_batch(
            [("GCT" * 50, "GCT" * 49 + "GCC"), ("ATGGCT", "ATGGCTGCT")],
            threads=4,
        )
        assert len(cds_batch) == 2
        assert cds_batch[0].ks == pytest.approx(expected)
    finally:
        if saved_ext is not None:
            sys.modules["pancake.ks._ng86"] = saved_ext
        else:
            sys.modules.pop("pancake.ks._ng86", None)
        importlib.reload(_NG86_MOD)
        assert _NG86_MOD._BACKEND == "cython"


def test_multithreaded_cds_batch_parity_and_determinism():
    rng = random.Random(20261205)
    sense = [c for c in CODONS if c not in STOP_CODONS]
    pairs: list[tuple[str, str]] = [
        ("", "GCTGCT"),
        ("GCT", ""),
        ("gctGCTtaa", "GCTgccTAA"),
        ("ATGGCTNNN", "ATGGCTGCT"),
    ]
    for i in range(60):
        n1 = rng.randint(10, 45)
        n2 = n1 if i % 2 == 0 else max(5, n1 + rng.choice([-4, -2, -1, 1, 3]))
        s1 = "".join(rng.choices(sense, k=n1))
        s2 = "".join(rng.choices(sense, k=n2))
        if i % 5 == 0:
            s1 = s1.lower() + "A"
        pairs.append((s1, s2))

    reference = [_ng86_py(align_codons(a, b)) for a, b in pairs]
    single_cds = [ng86_cds(a, b) for a, b in pairs]
    for got, ref in zip(single_cds, reference, strict=True):
        assert _results_equal(got, ref)

    for threads in (1, 2, 4, 0):
        batch = ng86_cds_batch(pairs, threads=threads)
        assert len(batch) == len(reference)
        for got, ref in zip(batch, reference, strict=True):
            assert _results_equal(got, ref)

    # Respects process-wide thread setting when threads=None.
    with use_threads(3):
        batch_global = ng86_cds_batch(pairs)
    for got, ref in zip(batch_global, reference, strict=True):
        assert _results_equal(got, ref)


def test_compute_pairs_matches_across_thread_counts():
    rng = random.Random(77)
    sense = [c for c in CODONS if c not in STOP_CODONS]
    seqs = {f"g{i}": "".join(rng.choices(sense, k=40 + (i % 4))) for i in range(50)}
    source = CdsSource(sequences=seqs, source="test")
    coll_pairs = [
        CollPair(f"g{i}", f"g{(i + 1) % 50}", "b1") for i in range(50)
    ] + [CollPair("g0", "missing", "b1")]

    r1 = compute_pairs(coll_pairs, source, source, KsConfig(min_codons=30, threads=1))
    r4 = compute_pairs(coll_pairs, source, source, KsConfig(min_codons=30, threads=4))
    assert len(r1) == len(r4) == len(coll_pairs)
    for a, b in zip(r1, r4, strict=True):
        assert a.id1 == b.id1 and a.id2 == b.id2 and a.note == b.note
        assert a.codons == b.codons
        assert (math.isnan(a.ks_NG86) and math.isnan(b.ks_NG86)) or a.ks_NG86 == b.ks_NG86
        assert (math.isnan(a.ka_NG86) and math.isnan(b.ka_NG86)) or a.ka_NG86 == b.ka_NG86
