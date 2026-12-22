#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Untyped junction records and deterministic TSV serialization."""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict, dataclass, field
from pathlib import Path

from pancake.contracts import EvidenceRef, MarkerEnd


@dataclass(frozen=True)
class JunctionRecord:
    """One observed cross-key junction; no historical event type is asserted."""

    junction_id: str
    genome: str
    chromosome: str
    left_key: str
    right_key: str
    left_end: MarkerEnd | None
    right_end: MarkerEnd | None
    breakpoint_order: int | None
    breakpoint_start: int | None
    breakpoint_end: int | None
    status: str
    order_status: str
    physical_status: str
    key_space: str = "reference_frame"
    left_copy_id: str = "unknown"
    right_copy_id: str = "unknown"
    candidate_types: tuple[str, ...] = ("unknown",)
    evidence: tuple[EvidenceRef, ...] = field(default_factory=tuple)


def stable_junction_id(
    genome: str,
    chromosome: str,
    left_key: str,
    right_key: str,
    left_end: MarkerEnd | None,
    right_end: MarkerEnd | None,
    breakpoint_start: int | None,
    breakpoint_end: int | None,
) -> str:
    """Hash normalized junction content, independent of left/right presentation."""
    end_pair = sorted(
        [
            {"key": left_key, "end": str(left_end) if left_end is not None else None},
            {"key": right_key, "end": str(right_end) if right_end is not None else None},
        ],
        key=lambda item: (item["key"], item["end"] or ""),
    )
    payload = json.dumps(
        {
            "genome": genome,
            "chromosome": chromosome,
            "end_pair": end_pair,
            "breakpoint_start": breakpoint_start,
            "breakpoint_end": breakpoint_end,
        },
        ensure_ascii=False,
        sort_keys=True,
        separators=(",", ":"),
    )
    return "J" + hashlib.sha256(payload.encode("utf-8")).hexdigest()[:16]


JUNCTION_COLUMNS = [
    "junction_id", "genome", "chromosome", "key_space", "left_key",
    "right_key", "left_copy_id", "right_copy_id", "left_marker_end",
    "right_marker_end", "breakpoint_order", "gene_order_system", "order_status",
    "breakpoint_start", "breakpoint_end", "bp_coordinate_system",
    "physical_status", "candidate_types", "status", "evidence_refs",
]


def junction_values(junction: JunctionRecord) -> dict:
    """Serialize junction columns once for report layers."""
    return {
        "junction_id": junction.junction_id,
        "genome": junction.genome,
        "chromosome": junction.chromosome,
        "key_space": junction.key_space,
        "left_key": junction.left_key,
        "right_key": junction.right_key,
        "left_copy_id": junction.left_copy_id,
        "right_copy_id": junction.right_copy_id,
        "left_marker_end": str(junction.left_end) if junction.left_end else "",
        "right_marker_end": str(junction.right_end) if junction.right_end else "",
        "breakpoint_order": junction.breakpoint_order,
        "gene_order_system": "gene_order_1based",
        "order_status": junction.order_status,
        "breakpoint_start": junction.breakpoint_start,
        "breakpoint_end": junction.breakpoint_end,
        "bp_coordinate_system": "bp_0based_halfopen",
        "physical_status": junction.physical_status,
        "candidate_types": ",".join(junction.candidate_types),
        "status": junction.status,
        "evidence_refs": json.dumps(
            [asdict(ref) for ref in junction.evidence],
            ensure_ascii=False,
            sort_keys=True,
            separators=(",", ":"),
        ),
    }


def write_junctions(junctions: list[JunctionRecord], path: str | Path) -> None:
    """Write normalized, untyped junction observations as UTF-8 TSV."""
    lines = ["\t".join(JUNCTION_COLUMNS) + "\n"]
    for junction in junctions:
        values = junction_values(junction)
        lines.append(
            "\t".join("" if values[column] is None else str(values[column]) for column in JUNCTION_COLUMNS)
            + "\n"
        )
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text("".join(lines), encoding="utf-8")


__all__ = [
    "JUNCTION_COLUMNS",
    "JunctionRecord",
    "stable_junction_id",
    "write_junctions",
]
