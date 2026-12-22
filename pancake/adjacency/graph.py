#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Directed gene/segment adjacency observations with inversion-safe keys."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass, field

import pandas as pd

from pancake.contracts import (
    STATUS_PARTIAL,
    STATUS_PRESENT,
    STATUS_UNKNOWN,
    AdjacencyRecord,
    EvidenceRef,
    MarkerEnd,
    SegmentRecord,
)


@dataclass(frozen=True)
class SegmentAdjacency:
    """One adjacency between two family-segment extremities."""

    left: SegmentRecord
    right: SegmentRecord
    record: AdjacencyRecord
    status: str
    evidence: tuple[EvidenceRef, ...] = ()


@dataclass
class AdjacencyBuild:
    """Segment adjacencies plus observations that cannot form a clean chain."""

    adjacencies: list[SegmentAdjacency] = field(default_factory=list)
    conflicts: list[dict] = field(default_factory=list)


def _left_gene_end(gene: str, strand: str) -> MarkerEnd:
    if strand not in ("+", "-"):
        raise ValueError(f"gene strand must be '+' or '-', got {strand!r}")
    return MarkerEnd(gene, "h" if strand == "+" else "t")


def _right_gene_end(gene: str, strand: str) -> MarkerEnd:
    return _left_gene_end(gene, strand).flip()


def reverse_adjacency(record: AdjacencyRecord) -> AdjacencyRecord:
    """Reverse a chromosome without changing the biological marker ends."""
    return AdjacencyRecord(
        genome=record.genome,
        chromosome=record.chromosome,
        left=record.right,
        right=record.left,
        coordinate_system=record.coordinate_system,
    )


def canonical_adjacency_key(record: AdjacencyRecord) -> tuple:
    """Content key shared by an adjacency and its whole-chromosome reverse."""
    ends = [
        "" if end is None else f"{end.gene}:{end.end}"
        for end in (record.left, record.right)
    ]
    return record.genome, record.chromosome, tuple(sorted(ends))


def build_gene_adjacencies(
    bed: pd.DataFrame,
    genome: str,
    capped_ends: bool = True,
) -> list[AdjacencyRecord]:
    """Build directed adjacent-gene observations from simplified-GFF order."""
    records: list[AdjacencyRecord] = []
    for chromosome, group in bed.groupby("chr", sort=True):
        genes = list(group.sort_values("order", kind="mergesort").itertuples(index=False))
        if not genes:
            continue
        if capped_ends:
            first = genes[0]
            records.append(
                AdjacencyRecord(
                    genome=genome,
                    chromosome=str(chromosome),
                    left=None,
                    right=_left_gene_end(str(first.gene_id), str(first.strand)),
                )
            )
        for left, right in zip(genes, genes[1:]):
            records.append(
                AdjacencyRecord(
                    genome=genome,
                    chromosome=str(chromosome),
                    left=_right_gene_end(str(left.gene_id), str(left.strand)),
                    right=_left_gene_end(str(right.gene_id), str(right.strand)),
                )
            )
        if capped_ends:
            last = genes[-1]
            records.append(
                AdjacencyRecord(
                    genome=genome,
                    chromosome=str(chromosome),
                    left=_right_gene_end(str(last.gene_id), str(last.strand)),
                    right=None,
                )
            )
    return records


def _segment_end(segment: SegmentRecord, side: str) -> MarkerEnd:
    if segment.orientation not in ("+", "-"):
        raise ValueError(
            f"segment orientation must be '+' or '-', got {segment.orientation!r}"
        )
    if side == "right":
        return MarkerEnd(
            segment.segment_id, "t" if segment.orientation == "+" else "h"
        )
    return MarkerEnd(
        segment.segment_id, "h" if segment.orientation == "+" else "t"
    )


def build_segment_adjacencies(
    segments: list[SegmentRecord],
) -> AdjacencyBuild:
    """Connect consecutive segment ends without resolving overlaps or gaps."""
    build = AdjacencyBuild()
    by_locus: dict[tuple[str, str], list[SegmentRecord]] = defaultdict(list)
    for segment in segments:
        by_locus[(segment.genome, segment.chromosome)].append(segment)
    for locus in sorted(by_locus):
        ordered = sorted(
            by_locus[locus],
            key=lambda segment: (
                segment.start_order,
                segment.end_order,
                segment.segment_id,
            ),
        )
        for left, right in zip(ordered, ordered[1:]):
            if left.end_order >= right.start_order:
                build.conflicts.append(
                    {
                        "genome": locus[0],
                        "chromosome": locus[1],
                        "left_segment_id": left.segment_id,
                        "right_segment_id": right.segment_id,
                        "left_start_order": left.start_order,
                        "left_end_order": left.end_order,
                        "right_start_order": right.start_order,
                        "right_end_order": right.end_order,
                        "reason": "overlapping_segments",
                        "status": STATUS_UNKNOWN,
                    }
                )
                continue
            contiguous = left.end_order + 1 == right.start_order
            if not contiguous:
                status = STATUS_UNKNOWN
            elif STATUS_PARTIAL in (left.status, right.status):
                status = STATUS_PARTIAL
            else:
                status = STATUS_PRESENT
            build.adjacencies.append(
                SegmentAdjacency(
                    left=left,
                    right=right,
                    record=AdjacencyRecord(
                        genome=locus[0],
                        chromosome=locus[1],
                        left=_segment_end(left, "right"),
                        right=_segment_end(right, "left"),
                    ),
                    status=status,
                    evidence=tuple(left.evidence) + tuple(right.evidence),
                )
            )
    return build


__all__ = [
    "AdjacencyBuild",
    "SegmentAdjacency",
    "build_gene_adjacencies",
    "build_segment_adjacencies",
    "canonical_adjacency_key",
    "reverse_adjacency",
]
