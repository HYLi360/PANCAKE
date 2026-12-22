#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for ``pancake.multigenome.geometry`` dosage and copy-depth contracts."""

from __future__ import annotations

import pytest

from pancake.multigenome.geometry import (
    COPY_DEPTH_ABOVE_MODEL,
    COPY_DEPTH_SINGLE,
    COPY_DEPTH_UNKNOWN,
    COPY_DEPTH_WITHIN_MODEL,
    EVIDENCE_ABSENT,
    EVIDENCE_PRESENT,
    EVIDENCE_UNKNOWN,
    STRUCTURAL_EVIDENCE_AXES,
    DosageProfile,
    copy_depth_status,
    dosage_by_family,
    dosage_vector,
    evidence_status,
    wgd_invariant,
)


def test_dosage_by_family_reads_the_channel_shape():
    sequences = {
        "sp1": {"c1": ["A1", "A2", "A3"], "c2": ["B1", "B2"]},
        # sp2 is the post-WGD copy: the _c2 suffix must not fold into A1
        "sp2": {"c1": ["A1", "A1_c2", "A2", "A2_c2"], "c2": ["B1", "B1_c2"]},
    }
    dosage = dosage_by_family(sequences)
    assert dosage["sp1"]["A"] == 3
    assert dosage["sp2"]["A"] == 4
    assert dosage_vector(dosage["sp1"]) == (("A", 3), ("B", 2))


def test_dosage_vector_drops_absent_families():
    assert dosage_vector({"A": 2, "B": 0}) == (("A", 2),)


def test_copy_depth_is_unknown_without_an_annotation():
    # absent evidence is not proof of a single copy (ARCHITECTURE §0.1)
    assert copy_depth_status(1) == COPY_DEPTH_UNKNOWN
    assert copy_depth_status(4) == COPY_DEPTH_UNKNOWN


def test_copy_depth_against_a_declared_ploidy_path():
    assert copy_depth_status(1, ["WGD1"]) == COPY_DEPTH_SINGLE
    assert copy_depth_status(2, ["WGD1"]) == COPY_DEPTH_WITHIN_MODEL
    assert copy_depth_status(3, ["WGD1"]) == COPY_DEPTH_ABOVE_MODEL
    # two stacked WGDs allow four copies, not three
    assert copy_depth_status(4, ["WGD1", "WGD2"]) == COPY_DEPTH_WITHIN_MODEL
    assert copy_depth_status(5, ["WGD1", "WGD2"]) == COPY_DEPTH_ABOVE_MODEL


def test_copy_depth_rejects_negative_counts():
    with pytest.raises(ValueError):
        copy_depth_status(-1, ["WGD1"])


def test_shared_ploidy_ratio_is_common_across_families():
    haploid = DosageProfile("sp1", {"A": 3, "B": 2, "C": 4})
    doubled = DosageProfile("sp2", {"A": 6, "B": 4, "C": 8})
    assert doubled.multiples_of(haploid) == pytest.approx(2.0)
    # A mosaic ratio has no common multiple.
    mosaic = DosageProfile("sp3", {"A": 6, "B": 2, "C": 4})
    assert mosaic.multiples_of(haploid) is None


def test_wgd_invariant_channel_predicates():
    assert wgd_invariant("fusion_points")
    assert wgd_invariant("block_adjacency")
    assert not wgd_invariant("counts")
    assert STRUCTURAL_EVIDENCE_AXES == ("telomere", "centromere", "its")


def test_evidence_status_never_turns_a_missing_track_into_absence():
    assert evidence_status(None) == EVIDENCE_UNKNOWN
    assert evidence_status(False) == EVIDENCE_ABSENT
    assert evidence_status(True) == EVIDENCE_PRESENT
