#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Standard directed extremity adjacency graph export (ARCHITECTURE §2.0, §2.5)."""

from __future__ import annotations

import csv
import hashlib
import json
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Iterable, Mapping

from pancake.adjacency.evidence import (
    JunctionEvidence,
    SequenceEvidenceRecord,
    associate_junctions,
)
from pancake.adjacency.graph import AdjacencyBuild, build_segment_adjacencies
from pancake.adjacency.junctions import JunctionRecord, stable_junction_id
from pancake.multigenome._io import open_hashed_text
from pancake.contracts import (
    COORDINATE_ORDER,
    STATUS_ABSENT,
    STATUS_PARTIAL,
    STATUS_PRESENT,
    STATUS_UNKNOWN,
    EvidenceRef,
    MarkerEnd,
    SegmentRecord,
)
from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import GeneKey

if TYPE_CHECKING:
    from pancake.multigenome.pipeline import MultiGenomeResult


def _digest(prefix: str, payload: object) -> str:
    text = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return prefix + hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _family_end(family_id: str, orientation: str, side: str) -> MarkerEnd:
    if orientation not in ("+", "-"):
        raise ValueError(f"orientation must be '+' or '-', got {orientation!r}")
    end = ("t" if orientation == "+" else "h") if side == "right" else ("h" if orientation == "+" else "t")
    return MarkerEnd(family_id, end)


@dataclass
class AdjacencyExport:
    """Directed extremity adjacency bundle with dual-end corroboration metadata."""

    channel: str
    segments: list[SegmentRecord]
    adjacency_build: AdjacencyBuild
    junctions: list[JunctionRecord]
    junction_evidence: dict[str, JunctionEvidence]
    transitions: list[dict]
    micro_inversions: list[dict]
    unoriented_conflicts: list[dict] = field(default_factory=list)
    summary: dict = field(default_factory=dict)


def _index_assembly_gaps(
    assembly_gaps: Iterable[dict] | None,
) -> tuple[dict[tuple[str, str], list[dict]], set[tuple[str, str]]]:
    if assembly_gaps is None:
        return {}, set()
    by_locus: dict[tuple[str, str], list[dict]] = defaultdict(list)
    covered: set[tuple[str, str]] = set()
    for raw in assembly_gaps:
        locus = (str(raw["genome"]), str(raw["chromosome"]))
        covered.add(locus)
        if raw.get("kind") != "locus_coverage_only":
            by_locus[locus].append(dict(raw))
    return dict(by_locus), covered


def _match_assembly_gaps(
    locus: tuple[str, str],
    left_end_order: int,
    right_start_order: int,
    bp_start: int | None,
    bp_end: int | None,
    physical_status: str,
    gaps_by_locus: dict[tuple[str, str], list[dict]],
    covered_loci: set[tuple[str, str]],
    *,
    has_gap_input: bool,
) -> tuple[str, list[str]]:
    if not has_gap_input or locus not in covered_loci:
        return STATUS_UNKNOWN, []
    matched: list[str] = []
    evaluable = False
    for idx, gap in enumerate(gaps_by_locus.get(locus, ())):
        gid = str(gap.get("gap_id") or f"{locus[0]}:{locus[1]}:gap_{idx + 1}")
        if (
            physical_status == STATUS_PRESENT
            and bp_start is not None
            and bp_end is not None
            and "start" in gap
            and "end" in gap
        ):
            evaluable = True
            if int(gap["start"]) <= bp_end and bp_start <= int(gap["end"]):
                matched.append(gid)
        elif "start_order" in gap and "end_order" in gap:
            evaluable = True
            if int(gap["start_order"]) <= right_start_order and int(gap["end_order"]) >= left_end_order:
                matched.append(gid)
    if matched:
        return STATUS_PRESENT, sorted(set(matched))
    return (STATUS_ABSENT if (physical_status == STATUS_PRESENT or evaluable) else STATUS_UNKNOWN), []


def export_adjacency_graph(
    result: MultiGenomeResult,
    *,
    channel: str = "plain",
    sequence_evidence: Iterable[SequenceEvidenceRecord] | None = None,
    assembly_gaps: Iterable[dict] | None = None,
    physical_coords: Mapping[GeneKey, tuple[int, int]] | None = None,
    max_evidence_distance_bp: int = 500_000,
    require_unique_partition: bool = True,
) -> AdjacencyExport:
    """Export directed segment/extremity adjacencies from a multigenome result."""
    if channel not in ("plain", "full"):
        raise ValueError(f"channel must be 'plain' or 'full', got {channel!r}")
    channels = dual_channels(result, require_unique_partition=require_unique_partition)
    chosen = channels.plain if channel == "plain" else channels.full

    inst_by_id = {inst.instance_id: inst for fam in result.atoms.families for inst in fam.instances}
    panel = result.panel
    coords = dict(physical_coords) if physical_coords is not None else {}

    refined_by_boundary: dict[tuple[str, str, str, str], list[dict]] = defaultdict(list)
    for row in result.atoms.refined_boundaries:
        refined_by_boundary[
            (row["genome"], row["chromosome"], row["left_instance_id"], row["right_instance_id"])
        ].append(row)

    segments: list[SegmentRecord] = []
    unoriented_conflicts: list[dict] = []
    seg_meta: dict[str, dict] = {}
    gap_between_segments: dict[tuple[str, str], list[dict]] = {}

    for genome in sorted(chosen.sequences):
        for chrom in sorted(chosen.sequences[genome]):
            pending_gaps: list[dict] = []
            prev_seg_id: str | None = None
            for entry in chosen.sequences[genome][chrom]:
                kind = entry.get("kind")
                if kind == "gap":
                    pending_gaps.append(entry)
                    continue
                if kind != "atom":
                    continue
                orient = entry.get("orientation", "unknown")
                seg_id, atom_id = str(entry["instance_id"]), str(entry["atom_id"])
                start_order, end_order = int(entry["start_order"]), int(entry["end_order"])
                if orient not in ("+", "-"):
                    unoriented_conflicts.append(
                        {
                            "genome": genome, "chromosome": chrom, "segment_id": seg_id,
                            "family_id": atom_id, "start_order": start_order, "end_order": end_order,
                            "orientation": orient, "reason": "unoriented_segment", "status": STATUS_UNKNOWN,
                        }
                    )
                    pending_gaps, prev_seg_id = [], None
                    continue
                parent_id = str(entry.get("subspan_of") or seg_id)
                parent_inst = inst_by_id.get(parent_id)
                genes = (
                    [g for g in parent_inst.genes if start_order <= panel.gene(g).order <= end_order]
                    if parent_inst is not None else []
                )
                copy_slot_id = str(entry.get("copy_slot_id") or STATUS_UNKNOWN)
                copy_status = str(entry.get("copy_status") or STATUS_UNKNOWN)
                n_genes = int(entry.get("n_genes", len(genes)))
                ev_ref = EvidenceRef(
                    source=f"multigenome:{channel}", block_id=seg_id, genome_a=genome,
                    n_anchors=n_genes, direction=orient,
                    statistic=f"copy_status={copy_status};copy_slot_id={copy_slot_id}",
                )
                segments.append(
                    SegmentRecord(
                        segment_id=seg_id, family_id=atom_id, copy_id=copy_slot_id,
                        genome=genome, chromosome=chrom, start_order=start_order, end_order=end_order,
                        n_genes=n_genes, orientation=orient, coordinate_system=COORDINATE_ORDER,
                        status=STATUS_PRESENT, evidence=[ev_ref], gene_ids=[g[1] for g in genes],
                    )
                )
                seg_meta[seg_id] = {
                    "first_gene": genes[0] if genes else None,
                    "last_gene": genes[-1] if genes else None,
                    "copy_status": copy_status,
                    "source_instance_id": parent_id,
                }
                if prev_seg_id is not None:
                    gap_between_segments[(prev_seg_id, seg_id)] = list(pending_gaps)
                pending_gaps, prev_seg_id = [], seg_id

    adjacency_build = build_segment_adjacencies(segments)
    gaps_by_locus, covered_gap_loci = _index_assembly_gaps(assembly_gaps)
    has_gap_input = assembly_gaps is not None
    seq_records = list(sequence_evidence) if sequence_evidence is not None else []
    has_seq_evidence = sequence_evidence is not None

    junctions: list[JunctionRecord] = []
    junction_extra: dict[str, dict] = {}
    for adj in adjacency_build.adjacencies:
        left, right = adj.left, adj.right
        locus = (left.genome, left.chromosome)
        left_end = _family_end(left.family_id, left.orientation, "right")
        right_end = _family_end(right.family_id, right.orientation, "left")

        left_gene, right_gene = seg_meta[left.segment_id]["last_gene"], seg_meta[right.segment_id]["first_gene"]
        bp_start = bp_end = None
        physical_status = STATUS_UNKNOWN
        if left_gene in coords and right_gene in coords:
            cs, ce = int(coords[left_gene][1]), int(coords[right_gene][0])
            if cs <= ce:
                bp_start, bp_end, physical_status = cs, ce, STATUS_PRESENT

        inter_gaps = gap_between_segments.get((left.segment_id, right.segment_id), ())
        empty_span_cut = any(g.get("reason") == "unsupported_internal_span" for g in inter_gaps)
        lsrc_id = seg_meta[left.segment_id]["source_instance_id"]
        rsrc_id = seg_meta[right.segment_id]["source_instance_id"]
        lsrc, rsrc = inst_by_id.get(lsrc_id), inst_by_id.get(rsrc_id)
        refined_match = None
        if lsrc is not None and rsrc is not None:
            for rec in refined_by_boundary.get((*locus, lsrc_id, rsrc_id), ()):
                if int(rec["raw_left_order"]) != lsrc.end_order or int(rec["raw_right_order"]) != rsrc.start_order:
                    continue
                rl, rr = int(rec["refined_left_order"]), int(rec["refined_right_order"])
                if left.end_order <= rl <= rr <= right.start_order:
                    refined_match = rec
                    break

        gap_status, matched_gap_ids = _match_assembly_gaps(
            locus, left.end_order, right.start_order, bp_start, bp_end, physical_status,
            gaps_by_locus, covered_gap_loci, has_gap_input=has_gap_input,
        )
        gap_genes = max(0, right.start_order - left.end_order - 1)
        ev_refs = [
            EvidenceRef(
                source=f"multigenome:{channel}:adjacency",
                block_id=f"{left.segment_id}->{right.segment_id}",
                genome_a=left.genome,
                direction=f"{left.orientation}/{right.orientation}",
                statistic=f"gap_genes={gap_genes};empty_span_cut={int(empty_span_cut)};assembly_gap={gap_status}",
            )
        ]
        if refined_match is not None:
            rb_id = _digest(
                "RB",
                [
                    refined_match["genome"], refined_match["chromosome"],
                    refined_match["left_instance_id"], refined_match["right_instance_id"],
                    refined_match["raw_left_order"], refined_match["raw_right_order"],
                ],
            )
            ev_refs.append(
                EvidenceRef(
                    source="multigenome:boundary_refinement", block_id=rb_id, genome_a=left.genome,
                    statistic=(
                        f"status={refined_match['refinement_status']};"
                        f"refined={refined_match['refined_left_order']}..{refined_match['refined_right_order']}"
                    ),
                )
            )

        jid = stable_junction_id(
            left.genome, left.chromosome, left.family_id, right.family_id,
            left_end, right_end, bp_start, bp_end,
        )
        if jid in junction_extra:
            jid = _digest("J", [jid, left.segment_id, right.segment_id, left.end_order, right.start_order])
        junctions.append(
            JunctionRecord(
                junction_id=jid, genome=left.genome, chromosome=left.chromosome,
                left_key=left.family_id, right_key=right.family_id,
                left_end=left_end, right_end=right_end,
                breakpoint_order=right.start_order, breakpoint_start=bp_start, breakpoint_end=bp_end,
                status=STATUS_PRESENT if physical_status == STATUS_PRESENT else STATUS_PARTIAL,
                order_status=STATUS_PRESENT, physical_status=physical_status,
                key_space=f"multigenome:{channel}", left_copy_id=left.copy_id, right_copy_id=right.copy_id,
                candidate_types=("empty_span_cut",) if empty_span_cut else (STATUS_UNKNOWN,),
                evidence=tuple(ev_refs),
            )
        )
        junction_extra[jid] = {
            "left_segment_id": left.segment_id, "right_segment_id": right.segment_id,
            "gap_genes": gap_genes, "empty_span_cut": empty_span_cut,
            "assembly_gap_status": gap_status, "assembly_gap_ids": matched_gap_ids,
            "refined_boundary": refined_match,
        }

    if seq_records:
        junction_evidence = {
            item.junction_id: item
            for item in associate_junctions(junctions, seq_records, max_distance_bp=max_evidence_distance_bp)
        }
    else:
        junction_evidence = {
            j.junction_id: JunctionEvidence(junction_id=j.junction_id, status=STATUS_UNKNOWN)
            for j in junctions
        }

    end_partners: dict[str, set[str]] = defaultdict(set)
    grouped_trans: dict[tuple[str, str], list[JunctionRecord]] = defaultdict(list)
    for j in junctions:
        assert j.left_end is not None and j.right_end is not None
        ea, eb = sorted((str(j.left_end), str(j.right_end)))
        end_partners[ea].add(eb)
        end_partners[eb].add(ea)
        grouped_trans[(ea, eb)].append(j)

    species_tree = getattr(result, "species_tree", None)
    transitions: list[dict] = []
    for (ea, eb), members in sorted(grouped_trans.items()):
        genomes = sorted({m.genome for m in members})
        indep_clades = (
            len(species_tree.independent_clades(set(genomes)))
            if species_tree is not None else len(genomes)
        )
        multi_lineage = indep_clades >= 2
        deg_a, deg_b = len(end_partners[ea]), len(end_partners[eb])
        dual_end_prefilter = deg_a >= 2 and deg_b >= 2

        occ_rows, refined_intervals = [], []
        seq_ev_present = False
        gap_statuses: set[str] = set()
        copy_slot_pairs: set[tuple[str, str]] = set()
        for m in sorted(
            members, key=lambda x: (x.genome, x.chromosome, x.breakpoint_order or 0, x.junction_id)
        ):
            ex = junction_extra[m.junction_id]
            jev = junction_evidence[m.junction_id]
            ev_kinds = [
                k for k, items in (
                    ("its_candidate", jev.its),
                    ("centromere_candidate", jev.centromeres),
                    ("telomere_terminal", jev.telomeres),
                )
                if items
            ]
            if ev_kinds:
                seq_ev_present = True
            gap_statuses.add(ex["assembly_gap_status"])
            copy_slot_pairs.add((m.left_copy_id, m.right_copy_id))
            if (rb := ex["refined_boundary"]) is not None:
                refined_intervals.append(
                    {
                        "genome": m.genome, "chromosome": m.chromosome,
                        "refined_start_order": rb["refined_left_order"],
                        "refined_end_order": rb["refined_right_order"],
                        "status": rb["refinement_status"],
                    }
                )
            occ_rows.append(
                {
                    "genome": m.genome, "chromosome": m.chromosome, "junction_id": m.junction_id,
                    "left_segment_id": ex["left_segment_id"], "right_segment_id": ex["right_segment_id"],
                    "gap_genes": ex["gap_genes"], "empty_span_cut": ex["empty_span_cut"],
                    "left_copy_id": m.left_copy_id, "right_copy_id": m.right_copy_id,
                    "physical_status": m.physical_status,
                    "assembly_gap_status": ex["assembly_gap_status"],
                    "assembly_gap_ids": ex["assembly_gap_ids"],
                    "sequence_evidence_kinds": ev_kinds,
                }
            )
        trans_gap_status = (
            STATUS_PRESENT if STATUS_PRESENT in gap_statuses
            else STATUS_ABSENT if gap_statuses == {STATUS_ABSENT}
            else STATUS_UNKNOWN
        )
        transitions.append(
            {
                "transition_id": _digest("TR", [channel, ea, eb]),
                "end_a": ea, "end_b": eb, "support_genomes": genomes,
                "n_support_genomes": len(genomes), "independent_clades": indep_clades,
                "multi_lineage_supported": multi_lineage, "end_a_degree": deg_a, "end_b_degree": deg_b,
                "dual_end_structural_prefilter": dual_end_prefilter,
                "dual_end_status": STATUS_UNKNOWN,
                "copy_slot_pairs": [list(p) for p in sorted(copy_slot_pairs)],
                "junction_ids": [m.junction_id for m in members],
                "refined_intervals": refined_intervals,
                "sequence_evidence_status": STATUS_PRESENT if seq_ev_present else STATUS_UNKNOWN,
                "assembly_gap_status": trans_gap_status,
                "occurrences": occ_rows,
            }
        )

    segs_by_locus: dict[tuple[str, str], list[SegmentRecord]] = defaultdict(list)
    for seg in segments:
        segs_by_locus[(seg.genome, seg.chromosome)].append(seg)
    micro_inversions: list[dict] = []
    for ov in sorted(
        result.atoms.overlays,
        key=lambda x: (x["genome"], x["chromosome"], int(x["start_order"]), int(x["end_order"]), str(x.get("overlay_id") or "")),
    ):
        if ov.get("micro_event") != "micro_inversion":
            continue
        ov_g, ov_c, ov_s, ov_e = str(ov["genome"]), str(ov["chromosome"]), int(ov["start_order"]), int(ov["end_order"])
        host_seg = next(
            (s for s in segs_by_locus.get((ov_g, ov_c), ()) if s.start_order <= ov_s and ov_e <= s.end_order),
            None,
        )
        ov_id = str(ov.get("overlay_id") or _digest("OV", [ov_g, ov_c, ov_s, ov_e, "micro_inversion"]))
        host_atom = ov.get("host_atom_id")
        if not host_atom or host_atom == "none":
            host_atom = STATUS_UNKNOWN
        micro_inversions.append(
            {
                "overlay_id": ov_id, "genome": ov_g, "chromosome": ov_c,
                "start_order": ov_s, "end_order": ov_e,
                "n_genes": int(ov.get("n_genes", len(ov.get("genes", ())))),
                "host_segment_id": host_seg.segment_id if host_seg else STATUS_UNKNOWN,
                "host_family_id": host_seg.family_id if host_seg else str(host_atom),
                "host_copy_slot_id": host_seg.copy_id if host_seg else STATUS_UNKNOWN,
                "host_orientation": host_seg.orientation if host_seg else STATUS_UNKNOWN,
                "coordinate_system": COORDINATE_ORDER,
            }
        )

    copy_counts = Counter(
        "single" if s.copy_id == "single" else STATUS_UNKNOWN if s.copy_id == STATUS_UNKNOWN else "phased"
        for s in segments
    )
    summary = {
        "channel": channel,
        "segments_count": len(segments),
        "adjacencies_count": len(adjacency_build.adjacencies),
        "adjacency_conflicts_count": len(adjacency_build.conflicts),
        "unoriented_conflicts_count": len(unoriented_conflicts),
        "junctions_count": len(junctions),
        "transitions_count": len(transitions),
        "multi_lineage_transitions": sum(t["multi_lineage_supported"] for t in transitions),
        "dual_end_structural_prefilter_transitions": sum(t["dual_end_structural_prefilter"] for t in transitions),
        "multi_lineage_and_dual_end_transitions": sum(
            t["multi_lineage_supported"] and t["dual_end_structural_prefilter"] for t in transitions
        ),
        "dual_end_status": STATUS_UNKNOWN,
        "micro_inversions_count": len(micro_inversions),
        "segment_copy_states": dict(sorted(copy_counts.items())),
        "sequence_evidence_input": STATUS_PRESENT if has_seq_evidence else STATUS_UNKNOWN,
        "assembly_gap_input": STATUS_PRESENT if has_gap_input else STATUS_UNKNOWN,
    }
    return AdjacencyExport(
        channel=channel, segments=segments, adjacency_build=adjacency_build,
        junctions=junctions, junction_evidence=junction_evidence,
        transitions=transitions, micro_inversions=micro_inversions,
        unoriented_conflicts=unoriented_conflicts, summary=summary,
    )


def _write_tsv(
    path: Path, header: list[str], rows: Iterable[list], *, gzip_output: bool = False
) -> str:
    if gzip_output:
        with open_hashed_text(path, gzip_output=True) as (handle, _):
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)
    else:
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(header)
            writer.writerows(rows)
    return path.name


def write_adjacency_export(
    export: AdjacencyExport, outdir: Path | str, *, gzip_outputs: bool = False
) -> list[str]:
    """Write deterministic TSV and JSON files for an :class:`AdjacencyExport`."""
    out = Path(outdir)
    out.mkdir(parents=True, exist_ok=True)
    suffix = ".gz" if gzip_outputs else ""
    written = [
        _write_tsv(
            out / f"segments.tsv{suffix}",
            ["segment_id", "family_id", "copy_id", "genome", "chromosome", "start_order", "end_order", "n_genes", "orientation", "coordinate_system", "status"],
            [
                [s.segment_id, s.family_id, s.copy_id, s.genome, s.chromosome, s.start_order, s.end_order, s.n_genes, s.orientation, s.coordinate_system, s.status]
                for s in export.segments
            ],
            gzip_output=gzip_outputs,
        ),
        _write_tsv(
            out / f"junctions.tsv{suffix}",
            ["junction_id", "genome", "chromosome", "left_key", "right_key", "left_end", "right_end", "left_copy_id", "right_copy_id", "breakpoint_order", "breakpoint_start", "breakpoint_end", "status", "order_status", "physical_status", "candidate_types", "sequence_evidence_status"],
            [
                [
                    j.junction_id, j.genome, j.chromosome, j.left_key, j.right_key,
                    str(j.left_end) if j.left_end is not None else "",
                    str(j.right_end) if j.right_end is not None else "",
                    j.left_copy_id, j.right_copy_id,
                    "" if j.breakpoint_order is None else j.breakpoint_order,
                    "" if j.breakpoint_start is None else j.breakpoint_start,
                    "" if j.breakpoint_end is None else j.breakpoint_end,
                    j.status, j.order_status, j.physical_status,
                    ",".join(j.candidate_types), export.junction_evidence[j.junction_id].status,
                ]
                for j in export.junctions
            ],
            gzip_output=gzip_outputs,
        ),
        _write_tsv(
            out / f"extremity_transitions.tsv{suffix}",
            ["transition_id", "end_a", "end_b", "n_support_genomes", "independent_clades", "multi_lineage_supported", "end_a_degree", "end_b_degree", "dual_end_structural_prefilter", "sequence_evidence_status", "assembly_gap_status", "support_genomes", "junction_ids"],
            [
                [
                    tr["transition_id"], tr["end_a"], tr["end_b"], tr["n_support_genomes"],
                    tr["independent_clades"], int(tr["multi_lineage_supported"]),
                    tr["end_a_degree"], tr["end_b_degree"], int(tr["dual_end_structural_prefilter"]),
                    tr["sequence_evidence_status"], tr["assembly_gap_status"],
                    ",".join(tr["support_genomes"]), ",".join(tr["junction_ids"]),
                ]
                for tr in export.transitions
            ],
            gzip_output=gzip_outputs,
        ),
        _write_tsv(
            out / f"micro_inversions.tsv{suffix}",
            ["overlay_id", "genome", "chromosome", "start_order", "end_order", "n_genes", "host_segment_id", "host_family_id", "host_copy_slot_id", "host_orientation", "coordinate_system"],
            [
                [
                    r["overlay_id"], r["genome"], r["chromosome"], r["start_order"], r["end_order"],
                    r["n_genes"], r["host_segment_id"], r["host_family_id"],
                    r["host_copy_slot_id"], r["host_orientation"], r["coordinate_system"],
                ]
                for r in export.micro_inversions
            ],
            gzip_output=gzip_outputs,
        ),
    ]
    json_path = out / f"adjacency_export.json{suffix}"
    payload = json.dumps(
        {
            "summary": export.summary,
            "transitions": export.transitions,
            "micro_inversions": export.micro_inversions,
            "adjacency_conflicts": export.adjacency_build.conflicts,
            "unoriented_conflicts": export.unoriented_conflicts,
        },
        indent=2,
        sort_keys=True,
    )
    if gzip_outputs:
        with open_hashed_text(json_path, gzip_output=True) as (handle, _):
            handle.write(payload)
    else:
        json_path.write_text(payload, encoding="utf-8")
    written.append(json_path.name)
    return written


__all__ = ["AdjacencyExport", "export_adjacency_graph", "write_adjacency_export"]
