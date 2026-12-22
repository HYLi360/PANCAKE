#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Dual-channel downstream views for plain skeletons and complete evidence graphs."""

from __future__ import annotations

import copy
import json
import shutil
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

from pancake.multigenome._io import write_json_hashed as _dump_json_hashed

if TYPE_CHECKING:
    from pancake.multigenome.pipeline import MultiGenomeResult


@dataclass(frozen=True)
class SegmentChannel:
    role: str
    complete: bool
    sequences: dict[str, dict[str, list[dict]]]
    unit_count: int


@dataclass(frozen=True)
class DualChannelResult:
    plain: SegmentChannel
    full: SegmentChannel
    partition_violations: dict


class UniquePartitionError(ValueError):
    def __init__(self, violations: dict):
        self.violations = violations
        super().__init__(
            "unique non-overlapping partition is unavailable: "
            + json.dumps(violations, sort_keys=True)
        )


def _unit_entries(sequences):
    for chromosomes in sequences.values():
        for entries in chromosomes.values():
            for entry in entries:
                if entry["kind"] == "atom":
                    yield entry


def _partition_violations(result: MultiGenomeResult) -> dict:
    instances = [
        instance
        for family in result.atoms.families
        for instance in family.instances
    ]
    by_locus = defaultdict(list)
    for instance in instances:
        by_locus[(instance.genome, instance.chromosome)].append(instance)
    overlap_loci = []
    for locus, members in sorted(by_locus.items()):
        members.sort(key=lambda item: (item.start_order, item.end_order))
        furthest = members[0].end_order
        for instance in members[1:]:
            if instance.start_order <= furthest:
                overlap_loci.append(locus)
                break
            furthest = max(furthest, instance.end_order)
    if result.parameters.get("cut_rule") == "backbone":
        # A tandem copy sits next to its column and leaves the instance a
        # signed occurrence of its family; only a column that comes back
        # after other columns breaks the partition.
        repeated = 0
        for instance in instances:
            collapsed = [
                column
                for index, column in enumerate(instance.columns)
                if index == 0 or instance.columns[index - 1] != column
            ]
            repeated += len(collapsed) != len(set(collapsed))
    else:
        repeated = sum(
            any(count > 1 for _column, count in instance.column_multiplicity)
            for instance in instances
        )
    violations = {}
    non_plain = sum(instance.unit_status not in ("segment", "unknown") for instance in instances)
    if non_plain:
        violations["non_plain_instances"] = non_plain
    if repeated:
        violations["repeated_column_instances"] = repeated
    if overlap_loci:
        violations["overlap_loci"] = overlap_loci
    return violations


def _plain_sequences(
    sequences,
    plain_subspans: dict[str, list[dict]] | None = None,
    *,
    clone: bool = True,
):
    subspans = plain_subspans or {}
    plain = {}
    for genome, chromosomes in sequences.items():
        plain[genome] = {}
        for chromosome, entries in chromosomes.items():
            converted = []
            for entry in entries:
                if entry["kind"] == "overlay":
                    # The skeleton carries the partition only.  A nested
                    # overlay lies inside its host atom and one between two
                    # atoms inside a gap that is already ``unknown``.
                    continue
                if entry["kind"] == "atom" and entry["instance_id"] in subspans:
                    items = subspans[entry["instance_id"]]
                    converted.extend(copy.deepcopy(items) if clone else items)
                    continue
                if entry["kind"] != "atom" or entry["unit_status"] == "segment":
                    converted.append(copy.deepcopy(entry) if clone else entry)
                    continue
                converted.append(
                    {
                        "kind": "gap",
                        "status": "unknown",
                        "reason": "non_plain_unit_excluded",
                        "start_order": entry["start_order"],
                        "end_order": entry["end_order"],
                        "covered_by": [entry["atom_id"], entry["instance_id"]],
                        "excluded_unit_status": entry["unit_status"],
                    }
                )
            converted.sort(
                key=lambda entry: (
                    entry["start_order"],
                    entry["end_order"],
                    entry["kind"],
                    entry.get("instance_id", ""),
                )
            )
            plain[genome][chromosome] = converted
    return plain


def dual_channels(
    result: MultiGenomeResult,
    *,
    require_unique_partition: bool = False,
    _clone: bool = True,
) -> DualChannelResult:
    violations = _partition_violations(result)
    if require_unique_partition and violations:
        raise UniquePartitionError(violations)
    full_sequences = copy.deepcopy(result.atoms.sequences) if _clone else result.atoms.sequences
    plain_sequences = _plain_sequences(
        full_sequences, getattr(result.atoms, "plain_subspans", None), clone=_clone
    )
    return DualChannelResult(
        plain=SegmentChannel(
            role="high_confidence_skeleton",
            complete=False,
            sequences=plain_sequences,
            unit_count=sum(1 for _entry in _unit_entries(plain_sequences)),
        ),
        full=SegmentChannel(
            role="complete_evidence_graph",
            complete=True,
            sequences=full_sequences,
            unit_count=sum(1 for _entry in _unit_entries(full_sequences)),
        ),
        partition_violations=violations,
    )


def write_dual_channels(
    result: MultiGenomeResult,
    out: str | Path,
    *,
    full_sequences_source: Path | None = None,
    output_hashes: dict[Path, tuple[str, int]] | None = None,
    gzip_outputs: bool = False,
) -> list[Path]:
    out = Path(out)
    channels = dual_channels(result, _clone=False)
    outputs = []
    suffix = ".gz" if gzip_outputs else ""
    plain_path = out / f"plain_sequences.json{suffix}"
    plain_meta = _dump_json_hashed(
        plain_path, channels.plain.sequences, gzip_output=gzip_outputs
    )
    if output_hashes is not None:
        output_hashes[plain_path] = plain_meta
    outputs.append(plain_path)

    full_path = out / f"full_sequences.json{suffix}"
    if (
        full_sequences_source is not None
        and full_sequences_source.is_file()
        and full_sequences_source != full_path
        and (full_sequences_source.suffix == ".gz") == gzip_outputs
    ):
        shutil.copyfile(full_sequences_source, full_path)
        if output_hashes is not None and full_sequences_source in output_hashes:
            output_hashes[full_path] = output_hashes[full_sequences_source]
    else:
        full_meta = _dump_json_hashed(
            full_path, channels.full.sequences, gzip_output=gzip_outputs
        )
        if output_hashes is not None:
            output_hashes[full_path] = full_meta
    outputs.append(full_path)
    full_statuses = Counter(
        entry["unit_status"] for entry in _unit_entries(channels.full.sequences)
    )
    excluded_statuses = Counter(
        entry["excluded_unit_status"]
        for chromosomes in channels.plain.sequences.values()
        for entries in chromosomes.values()
        for entry in entries
        if entry.get("reason") == "non_plain_unit_excluded"
    )
    plain_subspan_units = sum(
        1 for entry in _unit_entries(channels.plain.sequences) if entry.get("subspan_of")
    )
    unsupported_internal_spans = sum(
        1
        for chromosomes in channels.plain.sequences.values()
        for entries in chromosomes.values()
        for entry in entries
        if entry.get("reason") == "unsupported_internal_span"
    )
    subscale_plain_subspans = sum(
        1
        for chromosomes in channels.plain.sequences.values()
        for entries in chromosomes.values()
        for entry in entries
        if entry.get("reason") == "subscale_plain_subspan"
    )
    manifest = {
        "schema_version": 1,
        "plain": {
            "role": channels.plain.role,
            "complete": channels.plain.complete,
            "units": channels.plain.unit_count,
            "plain_subspans": plain_subspan_units,
            "unsupported_internal_spans": unsupported_internal_spans,
            "subscale_plain_subspans": subscale_plain_subspans,
            "excluded_units_marked_unknown": dict(sorted(excluded_statuses.items())),
        },
        "full": {
            "role": channels.full.role,
            "complete": channels.full.complete,
            "units": channels.full.unit_count,
            "unit_statuses": dict(sorted(full_statuses.items())),
        },
        "unique_partition_required": False,
        "partition_violations": channels.partition_violations,
        "parameters": result.parameters,
    }
    if result.parameters.get("cut_rule") == "backbone":
        overlays = Counter(
            entry["reason"]
            for chromosomes in channels.full.sequences.values()
            for entries in chromosomes.values()
            for entry in entries
            if entry["kind"] == "overlay"
        )
        manifest["full"]["overlays"] = dict(sorted(overlays.items()))
        manifest["plain"]["excluded_overlays"] = dict(sorted(overlays.items()))
    path = out / f"channels_manifest.json{suffix}"
    manifest_meta = _dump_json_hashed(path, manifest, gzip_output=gzip_outputs)
    if output_hashes is not None:
        output_hashes[path] = manifest_meta
    outputs.append(path)
    return outputs
