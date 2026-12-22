#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Self-contained anchor-block atlas for the multigenome backbone rule.

Consumes the standard outputs of ``run_multigenome(cut_rule="backbone")`` and
writes one offline HTML page for manual inspection:

- every chromosome as an anchor-block track, with demoted overlays beneath;
- the family x genome matrix, so a block that is shared across genomes is
  visible as one row;
- a canonical-order alignment of every instance of one family;
- demotion reasons and the round-by-round convergence audit.

The atlas describes the partition only.  It does not measure correctness and
must not be used to tune the rule on a real panel.
"""

from __future__ import annotations

import csv
import datetime
import json
import statistics
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass
from pathlib import Path

from pancake.multigenome._io import read_json_auto, read_tsv_auto, resolve_output_path
from pancake.multigenome.assembly_qc import (
    assess_genome_assembly_qc,
    sequences_from_full_sequences,
)
from pancake.multigenome.tree import SpeciesTree
from pancake.report.templates import embed_payload, read_template

REASONS = (
    "column_defect",
    "minority_short_run",
    "subscale_run",
    "nonlinear_occurrence",
    "subscale_instance",
    "breakpoint_region",
    "weak_link",
)


def _json(value: str) -> object:
    return json.loads(value)


def _distinct(sequence: list[str]) -> list[str]:
    seen: set[str] = set()
    kept = []
    for column in sequence:
        if column not in seen:
            seen.add(column)
            kept.append(column)
    return kept


def _merge_canonical(sequences: list[list[str]]) -> list[str]:
    """A superset column order that keeps every input monotone."""
    sequences = [sequence for sequence in sequences if sequence]
    if not sequences:
        return []
    canonical = list(max(sequences, key=len))
    index = {column: position for position, column in enumerate(canonical)}
    for sequence in sorted(sequences, key=len, reverse=True):
        for position, column in enumerate(sequence):
            if column in index:
                continue
            previous = next(
                (sequence[item] for item in range(position - 1, -1, -1)
                 if sequence[item] in index),
                None,
            )
            following = next(
                (sequence[item] for item in range(position + 1, len(sequence))
                 if sequence[item] in index),
                None,
            )
            if previous is not None and following is not None:
                low = index[previous]
                high = index[following]
                slot = high if low < high else low + 1
            elif previous is not None:
                slot = index[previous] + 1
            elif following is not None:
                slot = index[following]
            else:
                slot = len(canonical)
            canonical.insert(slot, column)
            index = {
                item: offset for offset, item in enumerate(canonical)
            }
    return canonical


def _union_length(intervals: list[tuple[int, int]]) -> int:
    if not intervals:
        return 0
    ordered = sorted(intervals)
    total = 0
    low, high = ordered[0]
    for left, right in ordered[1:]:
        if left <= high + 1:
            high = max(high, right)
        else:
            total += high - low + 1
            low, high = left, right
    return total + high - low + 1


def _panel_genes(panel_root: Path | None) -> tuple[dict, dict, dict]:
    """Gene -> locus/order, locus order -> physical span, and gene totals."""
    if panel_root is None:
        return {}, {}, {}
    roots = [panel_root / "beds_main", panel_root / "beds"]
    bed_root = next((path for path in roots if path.is_dir()), None)
    if bed_root is None:
        return {}, {}, {}
    gene_locus: dict[tuple[str, str], tuple[str, int]] = {}
    order_phys: dict[tuple[str, str], dict[int, tuple[int, int]]] = defaultdict(dict)
    totals: dict[str, int] = Counter()
    for path in sorted(bed_root.glob("*.bed")):
        genome = path.stem
        with path.open(encoding="utf-8") as handle:
            for row in csv.DictReader(handle, delimiter="\t"):
                key = (genome, row["gene_id"])
                locus = (genome, row["chr"])
                order = int(row["order"])
                gene_locus[key] = (row["chr"], order)
                totals[genome] += 1
                if row.get("start") and row.get("end"):
                    order_phys[locus][order] = (
                        int(row["start"]),
                        int(row["end"]),
                    )
    return gene_locus, dict(order_phys), dict(totals)


def _median(values: list[int]) -> float:
    return float(statistics.median(values)) if values else 0.0


def _n50(values: list[int]) -> int:
    total = sum(values)
    running = 0
    for value in sorted(values, reverse=True):
        running += value
        if 2 * running >= total:
            return value
    return 0


def _histogram(values: list[int], edges: list[int]) -> list[dict]:
    counts = Counter()
    for value in values:
        for low, high in zip(edges, edges[1:]):
            if low <= value < high:
                counts[f"{low}-{high - 1}"] += 1
                break
        else:
            counts[f"{edges[-1]}+"] += 1
    labels = [f"{low}-{high - 1}" for low, high in zip(edges, edges[1:])]
    labels.append(f"{edges[-1]}+")
    return [{"label": label, "count": counts[label]} for label in labels]


def _read_rows(path: Path) -> list[dict]:
    return read_tsv_auto(path)


@dataclass
class AtlasData:
    payload: dict
    summary: dict
    gaps: list


def build_atlas(run_dir: Path) -> AtlasData:
    manifest = read_json_auto(run_dir / "run_manifest.json")
    meta_path = resolve_output_path(run_dir / "atlas_meta.json")
    run_meta = read_json_auto(meta_path) if meta_path is not None else {}
    backbone = read_json_auto(run_dir / "backbone.json")
    sequences = read_json_auto(run_dir / "full_sequences.json")
    plain_seq_path = resolve_output_path(run_dir / "plain_sequences.json")
    plain_sequences = (
        read_json_auto(plain_seq_path) if plain_seq_path is not None else sequences
    )
    channels = read_json_auto(run_dir / "channels_manifest.json")
    atom_rows = _read_rows(run_dir / "atoms.tsv")
    overlay_rows = _read_rows(run_dir / "overlays.tsv")
    column_rows = _read_rows(run_dir / "columns.tsv")
    empty_span_rows = (
        _read_rows(run_dir / "empty_spans.tsv")
        if resolve_output_path(run_dir / "empty_spans.tsv") is not None
        else []
    )
    copy_slot_rows = (
        _read_rows(run_dir / "copy_slots.tsv")
        if resolve_output_path(run_dir / "copy_slots.tsv") is not None
        else None
    )
    hier_path = resolve_output_path(run_dir / "hierarchical_blocks.json")
    hierarchical_raw = read_json_auto(hier_path) if hier_path is not None else None
    adj_path = resolve_output_path(
        run_dir / "adjacency_plain" / "adjacency_export.json"
    )
    adjacency_raw = read_json_auto(adj_path) if adj_path is not None else None
    panel_root = Path(run_meta["panel"]) if run_meta.get("panel") else None
    gene_locus, order_phys, genome_totals = _panel_genes(panel_root)
    placed_by_genome: dict[str, set] = defaultdict(set)
    anchor_support: dict[str, Counter] = defaultdict(Counter)
    multi_member: Counter = Counter()
    multi_columns: Counter = Counter()
    max_multiplicity: Counter = Counter()
    snowball_ge12 = 0
    max_column_members = 0
    for row in column_rows:
        n_members = int(row["n_members"])
        if n_members >= 12:
            snowball_ge12 += 1
        if n_members > max_column_members:
            max_column_members = n_members
        support = len(_json(row["genomes"]))
        for genome, genes in _json(row["members"]).items():
            placed_by_genome[genome].update(tuple(gene) for gene in genes)
            anchor_support[genome][support] += len(genes)
            if len(genes) > 1:
                multi_member[genome] += len(genes)
                multi_columns[genome] += 1
                max_multiplicity[genome] = max(
                    max_multiplicity[genome], len(genes)
                )

    families: dict[str, dict] = {}
    for row in atom_rows:
        columns = _distinct(_json(row["column_ids"]))
        genes = _json(row["genes"])
        family = families.setdefault(
            row["atom_id"],
            {"id": row["atom_id"], "instances": [], "columns": []},
        )
        family["instances"].append(
            {
                "genome": row["genome"],
                "chromosome": row["chromosome"],
                "instance_id": row["instance_id"],
                "start": int(row["start_order"]),
                "end": int(row["end_order"]),
                "n_columns": len(columns),
                "n_genes": len(genes),
                "columns": columns,
                "orientation": row["orientation"],
                "copy_index": int(row["copy_index"]),
                "copy_status": row["copy_status"],
                "copy_slot_id": row.get("copy_slot_id", "unknown"),
                "unit_status": row["unit_status"],
                "status": row["status"],
                "ambiguity_reasons": _json(row["ambiguity_reasons"]),
            }
        )

    for family in families.values():
        family["instances"].sort(
            key=lambda item: (
                item["genome"],
                item["chromosome"],
                item["start"],
                item["instance_id"],
            )
        )
        canonical = _merge_canonical(
            [instance["columns"] for instance in family["instances"]]
        )
        family["columns"] = canonical
        position = {column: index for index, column in enumerate(canonical)}
        for instance in family["instances"]:
            instance["positions"] = sorted(
                {position[column] for column in instance["columns"] if column in position}
            )
            instance["orientation_code"] = (
                1 if instance["orientation"] == "+"
                else -1 if instance["orientation"] == "-"
                else 0
            )
        family["n_columns"] = len(canonical)
        family["support"] = sorted({item["genome"] for item in family["instances"]})
        family["n_instances"] = len(family["instances"])
        family["median_span"] = _median(
            [item["end"] - item["start"] + 1 for item in family["instances"]]
        )
        family["median_columns"] = _median(
            [item["n_columns"] for item in family["instances"]]
        )
        family["orientations"] = dict(
            sorted(Counter(item["orientation"] for item in family["instances"]).items())
        )
        family["copies_per_genome"] = dict(
            sorted(
                Counter(item["genome"] for item in family["instances"]).items()
            )
        )

    order = sorted(
        families,
        key=lambda atom_id: (
            -len(families[atom_id]["support"]),
            -families[atom_id]["n_columns"],
            atom_id,
        ),
    )
    index_of = {atom_id: index for index, atom_id in enumerate(order)}
    instance_index = {}
    for atom_id in order:
        for number, instance in enumerate(families[atom_id]["instances"]):
            instance_index[(atom_id, instance["instance_id"])] = number
    family_payload = []
    for atom_id in order:
        family = families[atom_id]
        family_payload.append(
            {
                "id": atom_id,
                "short": atom_id[:7],
                "order": index_of[atom_id],
                "n_columns": family["n_columns"],
                "support": family["support"],
                "n_instances": family["n_instances"],
                "median_span": family["median_span"],
                "median_columns": family["median_columns"],
                "orientations": family["orientations"],
                "copies_per_genome": family["copies_per_genome"],
                "instances": [
                    {
                        "genome": item["genome"],
                        "chromosome": item["chromosome"],
                        "start": item["start"],
                        "end": item["end"],
                        "n_columns": item["n_columns"],
                        "n_genes": item["n_genes"],
                        "orientation": item["orientation"],
                        "copy_index": item["copy_index"],
                        "copy_status": item["copy_status"],
                        "copy_slot_id": item["copy_slot_id"],
                        "unit_status": item["unit_status"],
                        "status": item["status"],
                        "ambiguity_reasons": item["ambiguity_reasons"],
                        "positions": item["positions"],
                    }
                    for item in family["instances"]
                ],
            }
        )

    family_index = {family["id"]: family["order"] for family in family_payload}
    instance_lookup = instance_index

    tracks = {}
    loci = []
    overlay_bins = {}
    reason_index = {reason: index for index, reason in enumerate(REASONS)}
    hidden_loci = Counter()
    for genome in sorted(sequences):
        tracks[genome] = {}
        for chromosome in sorted(sequences[genome]):
            entries = sequences[genome][chromosome]
            atoms = [entry for entry in entries if entry["kind"] == "atom"]
            maximum = max(entry["end_order"] for entry in entries)
            if not atoms:
                hidden_loci[genome] += 1
                continue
            compact = []
            bins: dict[int, Counter] = defaultdict(Counter)
            overlay_stretches = 0
            overlay_columns = 0
            for entry in entries:
                if entry["kind"] == "atom":
                    atom_id = entry["atom_id"]
                    number = instance_lookup[(atom_id, entry["instance_id"])]
                    compact.append(
                        [
                            "a",
                            family_index[atom_id],
                            number,
                            entry["start_order"],
                            entry["end_order"],
                            entry["n_columns"],
                            (
                                1 if entry["orientation"] == "+"
                                else -1 if entry["orientation"] == "-"
                                else 0
                            ),
                            entry["copy_index"],
                            1 if entry["unit_status"] == "segment" else 0,
                        ]
                    )
                elif entry["kind"] == "gap":
                    compact.append(["g", entry["start_order"], entry["end_order"]])
                else:
                    overlay_stretches += 1
                    overlay_columns += entry["n_columns"]
                    slot = int(
                        99
                        * (entry["start_order"] - 1)
                        / max(1, maximum - 1)
                    )
                    bins[slot][entry["reason"]] += 1
            tracks[genome][chromosome] = {
                "max_order": maximum,
                "entries": compact,
            }
            if bins:
                overlay_bins[f"{genome}|{chromosome}"] = {
                    "max_order": maximum,
                    "bins": [
                        [
                            slot,
                            [
                                [reason_index[reason], count]
                                for reason, count in sorted(counts.items())
                            ],
                        ]
                        for slot, counts in sorted(bins.items())
                    ],
                    "stretches": overlay_stretches,
                    "columns": overlay_columns,
                }
            atom_spans = sum(
                entry["end_order"] - entry["start_order"] + 1 for entry in atoms
            )
            loci.append(
                {
                    "genome": genome,
                    "chromosome": chromosome,
                    "genes": maximum,
                    "atoms": len(atoms),
                    "atom_columns": sum(entry["n_columns"] for entry in atoms),
                    "atom_span_genes": atom_spans,
                    "overlay_stretches": overlay_stretches,
                    "overlay_columns": overlay_columns,
                }
            )

    instance_rows = [
        instance
        for family in families.values()
        for instance in family["instances"]
    ]
    placed = backbone.get("placed_genes", 0)
    demoted = backbone.get("demoted_genes", 0)
    total_genes = (
        sum(genome_totals.values())
        if genome_totals
        else sum(
            max(entry["end_order"] for entry in entries)
            for genome in sequences
            for entries in sequences[genome].values()
        )
    )
    covered = sum(
        locus["atom_span_genes"] for locus in loci
    )
    atom_intervals: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    plain_atom_intervals: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    plain_units_by_genome: Counter = Counter()
    gap_intervals: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for genome, chromosomes in sequences.items():
        for chromosome, entries in chromosomes.items():
            for entry in entries:
                if entry["kind"] == "atom":
                    atom_intervals[(genome, chromosome)].append(
                        (entry["start_order"], entry["end_order"])
                    )
                elif entry["kind"] == "gap":
                    gap_intervals[(genome, chromosome)].append(
                        (entry["start_order"], entry["end_order"])
                    )
    for genome, chromosomes in plain_sequences.items():
        for chromosome, entries in chromosomes.items():
            for entry in entries:
                if entry["kind"] == "atom":
                    plain_atom_intervals[(genome, chromosome)].append(
                        (entry["start_order"], entry["end_order"])
                    )
                    plain_units_by_genome[genome] += 1
    overlay_intervals: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
    for row in overlay_rows:
        overlay_intervals[(row["genome"], row["chromosome"])].append(
            (int(row["start_order"]), int(row["end_order"]))
        )
    anchored_orders: dict[tuple[str, str], list[int]] = {}
    for genome, genes in placed_by_genome.items():
        by_locus: dict[str, list[int]] = defaultdict(list)
        for gene in genes:
            location = gene_locus.get(gene)
            if location is not None:
                by_locus[location[0]].append(location[1])
        for chromosome, orders in by_locus.items():
            anchored_orders[(genome, chromosome)] = sorted(orders)
    statuses = Counter(instance["unit_status"] for instance in instance_rows)
    widths = [instance["n_columns"] for instance in instance_rows]
    spans = [
        instance["end"] - instance["start"] + 1 for instance in instance_rows
    ]
    support_hist = Counter(len(family["support"]) for family in families.values())
    demoted_reason = Counter(
        row["reason"] for row in overlay_rows
    )
    demoted_genes = Counter()
    relation = Counter(row["relation"] for row in overlay_rows)
    micro_event_stretches: Counter = Counter()
    micro_event_genes: Counter = Counter()
    has_micro_event = any("micro_event" in row and row["micro_event"] for row in overlay_rows)
    round_reason: dict[int, Counter] = defaultdict(Counter)
    for row in overlay_rows:
        genes = len(_json(row["genes"]))
        demoted_genes[row["reason"]] += genes
        round_reason[int(row["round"])][row["reason"]] += genes
        if has_micro_event:
            ev = row.get("micro_event") or "unclassified"
            micro_event_stretches[ev] += 1
            micro_event_genes[ev] += genes

    copy_status_counts = dict(
        sorted(Counter(instance["copy_status"] for instance in instance_rows).items())
    )
    copy_slots_summary = None
    if copy_slot_rows is not None:
        grouped_slots: dict[tuple[str, str], dict] = {}
        for row in copy_slot_rows:
            key = (row["genome"], row.get("parent_genome") or "unknown")
            bucket = grouped_slots.setdefault(
                key,
                {
                    "genome": key[0],
                    "parent_genome": key[1],
                    "slots": 0,
                    "instances": 0,
                    "chromosomes": set(),
                },
            )
            bucket["slots"] += 1
            bucket["instances"] += int(row["n_instances"])
            for chrom in _json(row["chromosomes"]):
                bucket["chromosomes"].add(chrom)
        by_gp = [
            {
                "genome": item["genome"],
                "parent_genome": item["parent_genome"],
                "slots": item["slots"],
                "instances": item["instances"],
                "chromosomes": len(item["chromosomes"]),
            }
            for item in sorted(
                grouped_slots.values(),
                key=lambda x: (x["genome"], -x["instances"], x["parent_genome"]),
            )
        ]
        copy_slots_summary = {
            "n_slots": len(copy_slot_rows),
            "by_genome_parent": by_gp,
        }
    hierarchical_summary = (
        hierarchical_raw.get("summary") if hierarchical_raw else None
    )
    adjacency_summary = (
        adjacency_raw.get("summary") if adjacency_raw else None
    )

    empty_span_by_genome = Counter(row["genome"] for row in empty_span_rows)
    empty_span_by_reason = Counter(row["reason"] for row in empty_span_rows)
    empty_span_top = []
    for row in sorted(
        empty_span_rows,
        key=lambda item: (
            -int(item["empty_genes"]),
            item["genome"],
            item["chromosome"],
            int(item["start_order"]),
        ),
    )[:200]:
        continuations = (
            _json(row["continuation_blocks"])
            if row.get("continuation_blocks")
            else []
        )
        empty_span_top.append(
            {
                "genome": row["genome"],
                "chromosome": row["chromosome"],
                "start_order": int(row["start_order"]),
                "end_order": int(row["end_order"]),
                "empty_genes": int(row["empty_genes"]),
                "allowed_empty_genes": int(row["allowed_empty_genes"]),
                "continuations": len(continuations),
                "reason": row["reason"],
            }
        )
    empty_span_summary = {
        "policy": (backbone.get("empty_spans") or {}).get("policy"),
        "count": len(empty_span_rows),
        "genes": sum(int(row["empty_genes"]) for row in empty_span_rows),
        "max_empty_genes": max(
            (int(row["empty_genes"]) for row in empty_span_rows), default=0
        ),
        "max_no_anchor_gap": max(
            (
                int(row.get("max_no_anchor_gap") or row["empty_genes"])
                for row in empty_span_rows
            ),
            default=0,
        ),
        "allowed_max": max(
            (int(row["allowed_empty_genes"]) for row in empty_span_rows),
            default=0,
        ),
        "unknown_instances": len(
            {row["instance_id"] for row in empty_span_rows}
        ),
        "plain_subspans": (backbone.get("empty_spans") or {}).get(
            "plain_subspans", 0
        ),
        "subscale_flanks": (backbone.get("empty_spans") or {}).get(
            "subscale_flanks", 0
        ),
        "by_genome": dict(sorted(empty_span_by_genome.items())),
        "by_reason": dict(sorted(empty_span_by_reason.items())),
        "top": empty_span_top,
    }

    # Compute per-genome structural assembly QC (private-breakpoint rate and
    # conserved-block inter-chromosomal scatter rate) to flag misassembled
    # pseudo-chromosome draft assemblies that bypass L95 scaffold thresholds.
    qc_exclude: set[str] = set()
    tree_nwk = manifest.get("parameters", {}).get("tree_newick")
    if tree_nwk:
        try:
            qc_exclude = set(
                SpeciesTree.from_newick(tree_nwk, manifest["genomes"]).basal_outgroup_leaves()
            )
        except ValueError:
            qc_exclude = set()
    qc_polyploids: set[str] = set()
    copy_epochs = manifest.get("parameters", {}).get("copy_epochs") or {}
    if isinstance(copy_epochs, dict):
        qc_polyploids.update(
            str(g) for g, epochs in copy_epochs.items() if epochs and str(g) in manifest["genomes"]
        )
    for g in manifest["genomes"]:
        placed_g = len(placed_by_genome.get(g, ()))
        if placed_g and (multi_member.get(g, 0) / placed_g) >= 0.15 and max_multiplicity.get(g, 0) >= 2:
            qc_polyploids.add(g)
    qc_scaffolds: set[str] = set()
    for g in manifest["genomes"]:
        chr_cols: Counter[str] = Counter()
        for locus_item in loci:
            if locus_item["genome"] == g:
                chr_cols[locus_item["chromosome"]] += locus_item["atom_columns"]
        tot_c = sum(chr_cols.values())
        l95 = 0
        cum = 0
        for idx_c, (_, val_c) in enumerate(chr_cols.most_common(), start=1):
            cum += val_c
            if cum >= 0.95 * tot_c:
                l95 = idx_c
                break
        if l95 >= 55 and len(chr_cols) >= 55:
            qc_scaffolds.add(g)
    assembly_qc = assess_genome_assembly_qc(
        sequences_from_full_sequences(sequences),
        exclude_genomes=qc_exclude,
        polyploid_genomes=qc_polyploids,
        scaffold_genomes=qc_scaffolds,
    )

    per_genome = []
    for genome in manifest["genomes"]:
        members = [item for item in instance_rows if item["genome"] == genome]
        genome_loci = [item for item in loci if item["genome"] == genome]
        genome_total = genome_totals.get(genome) or sum(
            max(entry["end_order"] for entry in entries)
            for entries in sequences[genome].values()
        )
        span_genes = sum(
            _union_length(atom_intervals[(genome, chromosome)])
            for chromosome in sequences[genome]
        )
        plain_span_genes = sum(
            _union_length(plain_atom_intervals[(genome, chromosome)])
            for chromosome in sequences[genome]
        )
        full_only_span_genes = max(0, span_genes - plain_span_genes)
        full_span_genes = sum(
            _union_length(
                atom_intervals[(genome, chromosome)]
                + overlay_intervals[(genome, chromosome)]
            )
            for chromosome in sequences[genome]
        )
        gap_genes = gap_no_anchor = gap_demoted = 0
        for (locus_genome, chromosome), gaps in gap_intervals.items():
            if locus_genome != genome:
                continue
            orders = anchored_orders.get((genome, chromosome), [])
            for low, high in gaps:
                gap_genes += high - low + 1
                inside = (
                    bisect_right(orders, high) - bisect_left(orders, low)
                )
                gap_demoted += inside
                gap_no_anchor += high - low + 1 - inside
        retained = sum(
            len(_json(row["genes"]))
            for row in atom_rows
            if row["genome"] == genome
        )
        placed_count = len(placed_by_genome.get(genome, ()))
        support_counts = anchor_support.get(genome, Counter())
        per_genome.append(
            {
                "genome": genome,
                "loci": len(genome_loci),
                "atoms": len(members),
                "anchor_support": {
                    str(number): support_counts.get(number, 0)
                    for number in range(1, len(manifest["genomes"]) + 1)
                },
                "anchor_support_fractions": {
                    str(number): round(
                        support_counts.get(number, 0) / placed_count, 4
                    )
                    for number in range(1, len(manifest["genomes"]) + 1)
                }
                if placed_count
                else {},
                "multi_member": multi_member.get(genome, 0),
                "multi_member_fraction": round(
                    multi_member.get(genome, 0) / placed_count, 4
                )
                if placed_count
                else None,
                "multi_columns": multi_columns.get(genome, 0),
                "max_multiplicity": max_multiplicity.get(genome, 0),
                "genes_total": genome_total,
                "placed": placed_count,
                "placed_fraction": round(placed_count / genome_total, 4),
                "retained": retained,
                "retained_fraction": round(retained / placed_count, 4)
                if placed_count
                else None,
                "span_genes": span_genes,
                "span_fraction": round(span_genes / genome_total, 4),
                "plain_span_genes": plain_span_genes,
                "plain_span_fraction": round(plain_span_genes / genome_total, 4),
                "full_only_span_genes": full_only_span_genes,
                "full_only_span_fraction": round(
                    full_only_span_genes / genome_total, 4
                ),
                "plain_units": plain_units_by_genome.get(genome, 0),
                "full_span_genes": full_span_genes,
                "full_span_fraction": round(full_span_genes / genome_total, 4),
                "gap_genes": gap_genes,
                "gap_no_anchor": gap_no_anchor,
                "gap_demoted": gap_demoted,
                "gap_no_anchor_fraction": round(gap_no_anchor / genome_total, 4),
                "gap_demoted_fraction": round(gap_demoted / genome_total, 4),
                "overlay_stretches": sum(
                    row["genome"] == genome for row in overlay_rows
                ),
                "overlay_genes": sum(
                    len(_json(row["genes"]))
                    for row in overlay_rows
                    if row["genome"] == genome
                ),
                "overlay_columns": sum(
                    int(row["n_columns"])
                    for row in overlay_rows
                    if row["genome"] == genome
                ),
                "hidden_loci": hidden_loci[genome],
                "private_breakpoint_rate": assembly_qc["per_genome"]
                .get(genome, {})
                .get("private_breakpoint_rate"),
                "conserved_break_rate": assembly_qc["per_genome"]
                .get(genome, {})
                .get("conserved_break_rate"),
                "conserved_scatter_rate": assembly_qc["per_genome"]
                .get(genome, {})
                .get("conserved_scatter_rate"),
                "assembly_qc_status": assembly_qc["per_genome"]
                .get(genome, {})
                .get("assembly_qc_status", "unknown"),
            }
        )

    all_low_gaps = []
    for (genome, chromosome), gaps in gap_intervals.items():
        orders = anchored_orders.get((genome, chromosome), [])
        phys = order_phys.get((genome, chromosome), {})
        phys_orders = sorted(phys)
        locus_max = phys_orders[-1] if phys_orders else 0
        for low, high in gaps:
            genes = high - low + 1
            inside = bisect_right(orders, high) - bisect_left(orders, low)
            no_anchor_genes = genes - inside
            if genes < 50 and inside and not no_anchor_genes:
                continue
            first = bisect_left(phys_orders, low)
            last = bisect_right(phys_orders, high)
            starts = [phys[order][0] for order in phys_orders[first:last]]
            ends = [phys[order][1] for order in phys_orders[first:last]]
            physical = max(ends) - min(starts) if starts else 0
            if inside == 0:
                status = "no_raw_anchor"
            elif no_anchor_genes:
                status = "mixed"
            else:
                status = "demoted_only"
            all_low_gaps.append(
                {
                    "genome": genome,
                    "chromosome": chromosome,
                    "start_order": low,
                    "end_order": high,
                    "genes": genes,
                    "raw_anchors": inside,
                    "demoted_anchors": inside,
                    "no_anchor_genes": no_anchor_genes,
                    "physical_mb": round(physical / 1e6, 3)
                    if physical
                    else None,
                    "genes_per_mb": round(genes / (physical / 1e6), 2)
                    if physical
                    else None,
                    "terminal": bool(
                        low == 1 or (locus_max and high == locus_max)
                    ),
                    "status": status,
                    "low_evidence": no_anchor_genes > 0,
                }
            )
    low_evidence_genes = sum(row["no_anchor_genes"] for row in all_low_gaps)
    low_evidence_count = sum(row["low_evidence"] for row in all_low_gaps)
    pure_count = sum(row["status"] == "no_raw_anchor" for row in all_low_gaps)
    mixed_count = sum(row["status"] == "mixed" for row in all_low_gaps)
    pure_genes = sum(
        row["genes"] for row in all_low_gaps if row["status"] == "no_raw_anchor"
    )
    mixed_genes = sum(
        row["no_anchor_genes"] for row in all_low_gaps if row["status"] == "mixed"
    )
    def gap_sort(row):
        return (
            -row["no_anchor_genes"],
            -row["demoted_anchors"],
            row["genome"],
            row["chromosome"],
            row["start_order"],
        )
    no_anchor_gaps = sorted(
        (row for row in all_low_gaps if row["no_anchor_genes"]), key=gap_sort
    )[:200]
    demoted_gaps = sorted(
        (row for row in all_low_gaps if row["demoted_anchors"]), key=gap_sort
    )[:200]
    selected_gaps = sorted(
        {id(row): row for row in no_anchor_gaps + demoted_gaps}.values(),
        key=gap_sort,
    )

    plain_covered = sum(row["plain_span_genes"] for row in per_genome)
    full_only_covered = sum(row["full_only_span_genes"] for row in per_genome)
    summary = {
        "dataset": run_meta.get("dataset", run_dir.name),
        "genomes": manifest["genomes"],
        "run_id": manifest.get("run_id"),
        "parameters": manifest["parameters"],
        "ks_status": manifest.get("parameters", {}).get("ks_status", "unknown"),
        "cds_status": run_meta.get("cds_status", "unknown"),
        "tree_status": run_meta.get(
            "tree_status",
            "loaded" if manifest.get("parameters", {}).get("tree_newick") else "unknown",
        ),
        "ploidy_status": run_meta.get(
            "ploidy_status",
            "loaded" if manifest.get("parameters", {}).get("copy_epochs") else "unknown",
        ),
        "partition_violations": channels.get("partition_violations", {}),
        "scale": backbone.get("min_segment_columns"),
        "converged": backbone.get("converged"),
        "rounds": len(backbone.get("rounds", [])),
        "families": len(families),
        "instances": len(instance_rows),
        "placed_genes": placed,
        "demoted_genes": demoted,
        "backbone_gene_fraction": backbone.get("backbone_gene_fraction"),
        "anchored_in_instances_fraction": (
            round(
                sum(len(_json(row["genes"])) for row in atom_rows) / placed, 4
            )
            if placed
            else None
        ),
        "atom_span_coverage": round(covered / total_genes, 4) if total_genes else None,
        "plain_span_coverage": (
            round(plain_covered / total_genes, 4) if total_genes else None
        ),
        "full_only_span_coverage": (
            round(full_only_covered / total_genes, 4) if total_genes else None
        ),
        "raw_anchor_coverage": round(placed / total_genes, 4) if total_genes else None,
        "full_span_coverage": (
            round(
                sum(row["full_span_genes"] for row in per_genome) / total_genes, 4
            )
            if total_genes
            else None
        ),
        "plain_fraction": round(
            statuses.get("segment", 0) / max(1, len(instance_rows)), 4
        ),
        "orientation_consistent_fraction": round(
            sum(
                1
                for family in families.values()
                if len(
                    {
                        instance["orientation"]
                        for instance in family["instances"]
                        if instance["orientation"] in ("+", "-")
                    }
                )
                <= 1
            )
            / max(1, len(families)),
            4,
        ),
        "copy_ambiguous_instances": sum(
            1 for instance in instance_rows if instance["copy_status"] == "ambiguous"
        ),
        "copy_status_counts": copy_status_counts,
        "copy_slots": copy_slots_summary,
        "column_model_summary": {
            "total_columns": len(column_rows),
            "snowball_ge12": snowball_ge12,
            "max_members": max_column_members,
        },
        "overlay_micro_events": (
            {
                "stretches": dict(sorted(micro_event_stretches.items())),
                "genes": dict(sorted(micro_event_genes.items())),
            }
            if has_micro_event
            else None
        ),
        "boundary_refinement": backbone.get("boundary_refinement"),
        "hierarchical_blocks": hierarchical_summary,
        "adjacency_export": adjacency_summary,
        "median_columns": _median(widths),
        "median_genes_per_column": _median(
            [span / max(1, width) for span, width in zip(spans, widths)]
        ),
        "span_n50_genes": _n50(spans),
        "support_hist": dict(sorted(support_hist.items())),
        "boundaries": backbone.get("boundaries", {}),
        "refinement": backbone.get("refinement", {}),
        "demoted_by_reason": backbone.get("demoted_by_reason", {}),
        "overlay_summary": backbone.get("overlays", {}),
        "overlay_reasons": dict(sorted(demoted_reason.items())),
        "overlay_genes_by_reason": dict(sorted(demoted_genes.items())),
        "overlay_relations": dict(sorted(relation.items())),
        "rounds_audit": backbone.get("rounds", []),
        "round_genes": {
            str(number): dict(sorted(counts.items()))
            for number, counts in sorted(round_reason.items())
        },
        "width_hist": _histogram(
            widths, [1, 2, 3, 5, 9, 17, 33, 65, 129]
        ),
        "support_bars": [
            {"label": f"{number} genomes", "count": support_hist.get(number, 0)}
            for number in range(1, len(manifest["genomes"]) + 1)
        ],
        "per_genome": per_genome,
        "loci": sorted(
            loci, key=lambda item: (-item["genes"], item["genome"], item["chromosome"])
        ),
        "hidden_loci": dict(sorted(hidden_loci.items())),
        "low_evidence_gaps": selected_gaps,
        "low_evidence_genes": low_evidence_genes,
        "low_evidence_gap_count": low_evidence_count,
        "pure_no_anchor_gap_count": pure_count,
        "mixed_gap_count": mixed_count,
        "pure_no_anchor_genes": pure_genes,
        "mixed_no_anchor_genes": mixed_genes,
        "empty_spans": empty_span_summary,
        "assembly_qc": assembly_qc,
        "plain_channel": channels.get("plain", {}),
        "full_channel": channels.get("full", {}),
    }

    payload = {
        "meta": summary,
        "families": family_payload,
        "tracks": tracks,
        "overlay_bins": overlay_bins,
        "reasons": list(REASONS),
        "genomes": manifest["genomes"],
        "total_genes": total_genes,
        "hidden_loci": dict(sorted(hidden_loci.items())),
    }
    return AtlasData(payload=payload, summary=summary, gaps=all_low_gaps)


def render_atlas(
    run_dir: str | Path,
    out: str | Path,
    *,
    template: str | Path | None = None,
) -> dict:
    """Render a backbone QC atlas and its companion summary/gap tables."""
    run_dir = Path(run_dir)
    out = Path(out)
    data = build_atlas(run_dir)
    data.summary["generated"] = datetime.datetime.now().isoformat(
        timespec="seconds"
    )
    text = (
        Path(template).read_text(encoding="utf-8")
        if template is not None
        else read_template("atlas.html")
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(
        embed_payload(text, "__ATLAS_DATA__", data.payload), encoding="utf-8"
    )
    summary_path = out.with_suffix(".summary.json")
    summary_path.write_text(
        json.dumps(data.summary, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    gaps = data.gaps
    if gaps:
        columns = [
            "genome",
            "chromosome",
            "start_order",
            "end_order",
            "genes",
            "raw_anchors",
            "demoted_anchors",
            "physical_mb",
            "genes_per_mb",
            "terminal",
            "status",
            "low_evidence",
        ]
        lines = ["\t".join(columns)]
        for row in gaps:
            lines.append(
                "\t".join(
                    str(row.get(column, ""))
                    for column in columns
                )
            )
        out.with_suffix(".coverage_gaps.tsv").write_text(
            "\n".join(lines) + "\n", encoding="utf-8"
        )
    return data.summary

