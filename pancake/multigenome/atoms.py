#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Recomputable atoms and signed chromosome sequences (ARCHITECTURE §0.5)."""

from __future__ import annotations

import hashlib
import json
import logging
import math
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Iterable

from pancake.multigenome.backbone import CONSENSUS_REFUTED, PROJECTED, build_backbone
from pancake.multigenome.hierarchical import build_hierarchical_blocks
from pancake.multigenome.junctions import order_cuts
from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import GeneKey, Panel, RawBlock, block_loci
from pancake.multigenome.phasing import phase_copy_slots
from pancake.multigenome.profile import ColumnModel
from pancake.multigenome.tree import SpeciesTree

logger = logging.getLogger(__name__)

EMPTY_SPAN_EXCEEDS_LOCAL_SCALE = "empty_span_exceeds_local_scale"
MICRO_INVERSION = "micro_inversion"
TRANSPOSED_INSERTION = "transposed_insertion"
PARALOG_SHADOW = "paralog_shadow"
BREAKPOINT_REGION_RESIDUE = "breakpoint_region_residue"
UNCLASSIFIED_OVERLAY = "unclassified_overlay"


def _digest(prefix: str, payload: object) -> str:
    text = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return prefix + hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _fmt_counts(counts: Counter) -> str:
    """Compact ``key:value`` rendering of a counter for one-line debug logs."""
    return ",".join(f"{key}:{value}" for key, value in sorted(counts.items())) or "-"


@dataclass
class AtomInstance:
    instance_id: str
    atom_id: str
    genome: str
    chromosome: str
    start_order: int
    end_order: int
    columns: tuple[int, ...]
    genes: tuple[GeneKey, ...]
    orientation: str = "ambiguous"
    copy_id: str = "unknown"
    copy_index: int = 0
    copy_status: str = "unknown"
    copy_slot_id: str = "unknown"
    copy_slot_evidence: tuple[str, ...] = ()
    epoch: str = "unknown"
    epoch_path: tuple[str, ...] = ()
    copy_model_status: str = "unknown"
    coordinate_system: str = "gene_order"
    status: str = "present"
    boundary_evidence: tuple[dict, ...] = ()
    conflict_status: str = "unknown"
    unit_status: str = "unknown"
    repeat_profile_id: str = "unknown"
    column_multiplicity: tuple[tuple[str, int], ...] = ()
    partition_reasons: tuple[str, ...] | None = None

    @property
    def ambiguity_reasons(self) -> tuple[str, ...]:
        if self.partition_reasons is not None:
            return self.partition_reasons
        reasons = []
        if len(self.columns) >= 2:
            if len(self.columns) != len(set(self.columns)):
                reasons.append("duplicate_columns")
            elif self.orientation == "ambiguous":
                reasons.append("order_conflict")
        if self.copy_status == "ambiguous":
            reasons.append("copy_state")
        return tuple(reasons)


@dataclass
class AtomFamily:
    atom_id: str
    column_ids: frozenset[str]
    canonical_column_ids: tuple[str, ...]
    instances: list[AtomInstance] = field(default_factory=list)

    @property
    def support_genomes(self) -> tuple[str, ...]:
        return tuple(sorted({i.genome for i in self.instances}))

    @property
    def copy_counts(self) -> dict[str, int]:
        return {g: sum(i.genome == g for i in self.instances) for g in self.support_genomes}

    @property
    def repeat_profile_ids(self) -> tuple[str, ...]:
        return tuple(sorted({i.repeat_profile_id for i in self.instances}))


@dataclass
class Atomization:
    families: list[AtomFamily]
    cuts: dict[frozenset[int], tuple[str, ...]]
    sequences: dict[str, dict[str, list[dict]]]
    conflicts: list[dict]
    unknown_cuts: dict[frozenset[int], tuple[str, ...]] = field(default_factory=dict)
    junctions: list[dict] = field(default_factory=list)
    local_continuations: dict[tuple[str, str], dict[frozenset[int], set[str]]] = field(default_factory=dict)
    overlays: list[dict] = field(default_factory=list)
    backbone: dict = field(default_factory=dict)
    empty_spans: list[dict] = field(default_factory=list)
    plain_subspans: dict[str, list[dict]] = field(default_factory=dict)
    refined_boundaries: list[dict] = field(default_factory=list)
    hierarchical_blocks: dict | None = None
    copy_phasing: dict | None = None


def _placed_sequences(
    panel: Panel, model: ColumnModel
) -> dict[tuple[str, str], list[tuple[int, GeneKey, int]]]:
    return {
        locus: [(model.gene_column[g.key], g.key, g.order) for g in genes if g.key in model.gene_column]
        for locus, genes in panel.chromosomes.items()
    }


def _collapse(columns: tuple[int, ...]) -> tuple[int, ...]:
    out: list[int] = []
    for c in columns:
        if not out or out[-1] != c:
            out.append(c)
    return tuple(out)


def _canonical_order(instances: list[AtomInstance], model: ColumnModel) -> tuple[str, ...]:
    lineages = [_collapse(i.columns) for i in instances]
    longest = max(len(lin) for lin in lineages)
    cands = []
    for lin in lineages:
        if len(lin) == longest:
            fwd = tuple(model.columns[c].column_id for c in lin)
            cands.extend((fwd, fwd[::-1]))
    return min(cands)


def _is_subsequence(seq: tuple[str, ...], order: tuple[str, ...]) -> bool:
    pos = 0
    for cid in order:
        if pos < len(seq) and seq[pos] == cid:
            pos += 1
    return pos == len(seq)


def _subsequence_orientation(instance: AtomInstance, canonical: tuple[str, ...], model: ColumnModel) -> str:
    lin = _collapse(instance.columns)
    if len(lin) < 2:
        return "ambiguous"
    fwd = tuple(model.columns[c].column_id for c in lin)
    plus, minus = _is_subsequence(fwd, canonical), _is_subsequence(fwd, canonical[::-1])
    return "ambiguous" if plus == minus else ("+" if plus else "-")


def _cluster_families(
    grouped: dict[frozenset[int], list[AtomInstance]],
    model: ColumnModel,
    min_overlap: float,
    conflicts: list[dict],
) -> list[tuple[frozenset[int], list[AtomInstance]]]:
    entries = sorted(grouped.items(), key=lambda x: (-len(x[0]), sorted(x[0])))
    if len(entries) < 2:
        return entries
    parent = list(range(len(entries)))

    def find(idx: int) -> int:
        while parent[idx] != idx:
            parent[idx] = parent[parent[idx]]
            idx = parent[idx]
        return idx

    containing: dict[int, list[int]] = defaultdict(list)
    for idx, (cols, _) in enumerate(entries):
        for col in cols:
            containing[col].append(idx)
    shared: Counter = Counter()
    for idxs in containing.values():
        for pos, left in enumerate(idxs):
            for right in idxs[pos + 1 :]:
                shared[(left, right)] += 1
    lineages = [_collapse(max((i.columns for i in insts), key=len)) for _, insts in entries]
    for (left, right), count in shared.items():
        smaller = min(len(entries[left][0]), len(entries[right][0]))
        if (count == 1 and smaller > 1) or count < min_overlap * smaller:
            continue
        if smaller == 1 or lineages[left] == lineages[right][::-1]:
            parent[find(left)] = find(right)
            continue
        common = set(lineages[left]) & set(lineages[right])
        lv = [c for c in lineages[left] if c in common]
        rv = [c for c in lineages[right] if c in common]
        if lv != rv and lv != rv[::-1]:
            conflicts.append(
                {
                    "type": "order_inconsistent_overlap",
                    "column_ids": sorted(model.columns[c].column_id for c in entries[left][0] & entries[right][0]),
                }
            )
            continue
        parent[find(left)] = find(right)
    clusters: dict[int, list[int]] = defaultdict(list)
    for idx in range(len(entries)):
        clusters[find(idx)].append(idx)
    fams = []
    for members in clusters.values():
        cols_set: set[int] = set()
        insts: list[AtomInstance] = []
        for idx in members:
            cols_set |= entries[idx][0]
            insts.extend(entries[idx][1])
        fams.append((frozenset(cols_set), insts))
    fams.sort(key=lambda f: (-len(f[0]), sorted(f[0])))
    return fams


def _sequence_report(
    panel: Panel, families: list[AtomFamily], min_marker_genes: int, overlays: Iterable[dict] = ()
) -> dict[str, dict[str, list[dict]]]:
    ov_by_locus: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in overlays:
        ov_by_locus[(row["genome"], row["chromosome"])].append(
            {
                "kind": "overlay", "status": "present", "unit_status": "overlay",
                "reason": row["reason"], "round": row["round"], "relation": row["relation"],
                "micro_event": row.get("micro_event", UNCLASSIFIED_OVERLAY),
                "host_atom_id": row["host_atom_id"], "host_instance_id": row["host_instance_id"],
                "home_atom_ids": row["home_atom_ids"], "start_order": row["start_order"],
                "end_order": row["end_order"], "n_columns": row["n_columns"],
            }
        )
    by_locus: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    for fam in families:
        for inst in fam.instances:
            if len(inst.columns) >= min_marker_genes:
                by_locus[(inst.genome, inst.chromosome)].append(inst)
    report: dict[str, dict[str, list[dict]]] = {g: {} for g in panel.genomes}
    for locus, genes in panel.chromosomes.items():
        entries = []
        cursor = genes[0].order
        insts = sorted(by_locus.get(locus, ()), key=lambda i: (i.start_order, i.end_order, i.instance_id))
        for inst in insts:
            if cursor < inst.start_order:
                entries.append({"kind": "gap", "status": "unknown", "start_order": cursor, "end_order": inst.start_order - 1})
            entries.append(
                {
                    "kind": "atom", "atom_id": inst.atom_id, "instance_id": inst.instance_id,
                    "orientation": inst.orientation, "copy_id": inst.copy_id, "copy_index": inst.copy_index,
                    "copy_status": inst.copy_status, "copy_slot_id": inst.copy_slot_id,
                    "epoch": inst.epoch, "epoch_path": inst.epoch_path, "copy_model_status": inst.copy_model_status,
                    "status": inst.status, "unit_status": inst.unit_status, "conflict_status": inst.conflict_status,
                    "repeat_profile_id": inst.repeat_profile_id, "column_multiplicity": inst.column_multiplicity,
                    "ambiguity_reasons": inst.ambiguity_reasons, "start_order": inst.start_order,
                    "end_order": inst.end_order, "n_columns": len(inst.columns),
                    "n_unplaced_within": inst.end_order - inst.start_order + 1 - len(inst.genes),
                }
            )
            cursor = inst.end_order + 1
        if cursor <= genes[-1].order:
            entries.append({"kind": "gap", "status": "unknown", "start_order": cursor, "end_order": genes[-1].order})
        if locus in ov_by_locus:
            entries.extend(ov_by_locus[locus])
            entries.sort(key=lambda e: (e["start_order"], e["kind"] == "overlay", e["end_order"]))
        report[locus[0]][locus[1]] = entries
    return report


def _split_runs(placed: list[tuple[int, GeneKey, int]], cuts: dict[frozenset[int], tuple[str, ...]]) -> list[list[tuple[int, GeneKey, int]]]:
    runs: list[list[tuple[int, GeneKey, int]]] = [[]]
    for item in placed:
        if runs[-1] and frozenset((runs[-1][-1][0], item[0])) in cuts:
            runs.append([])
        runs[-1].append(item)
    return runs


def _epoch_path_max_copies(path: tuple[str, ...]) -> int:
    """Multiplicative copy bound implied by a root-to-leaf epoch path."""
    prod = 1
    for ep in path:
        low = ep.lower()
        if any(tok in low for tok in ("octoploid", "2xwgd", "2x_wgd", "4x")):
            prod *= 4
        elif any(tok in low for tok in ("wgt", "hexaploid", "triplication", "3x")):
            prod *= 3
        else:
            prod *= 2
    return prod


def _assign_copies(
    family: AtomFamily,
    epoch_paths: dict[str, tuple[str, ...]],
    conflicts: list[dict],
    genome_copies: dict[str, int] | None = None,
) -> None:
    for genome in family.support_genomes:
        copies = [i for i in family.instances if i.genome == genome]
        path = epoch_paths.get(genome, ())
        epoch = ">".join(path) if path else "unknown"
        declared_max: int | None = None
        if genome_copies is not None and genome in genome_copies and (path or genome_copies[genome] > 1):
            declared_max = max(1, int(genome_copies[genome]))
        elif path:
            declared_max = _epoch_path_max_copies(path)
        model_status = (
            "unknown" if declared_max is None
            else "within_annotated_ploidy" if len(copies) <= declared_max
            else "exceeds_annotated_ploidy"
        )
        for idx, inst in enumerate(copies, start=1):
            inst.copy_id = _digest("SC", [inst.instance_id])
            inst.copy_index = idx
            inst.copy_status = "single" if len(copies) == 1 else "ambiguous"
            inst.epoch_path = path
            inst.epoch = epoch
            inst.copy_model_status = model_status
        if copies and model_status == "exceeds_annotated_ploidy":
            conflicts.append(
                {
                    "type": "copy_number_exceeds_epoch_model", "atom_id": family.atom_id,
                    "genome": genome, "n_copies": len(copies), "epoch_path": path, "max_copies": declared_max,
                }
            )


def _masked_stretches(sequences: dict[tuple[str, str], list[tuple[int, GeneKey, int]]], masked: dict[GeneKey, tuple[str, int]]):
    for locus in sorted(sequences):
        stretch: list[tuple[int, GeneKey, int]] = []
        label: tuple[str, int] | None = None
        for item in sequences[locus]:
            cur = masked.get(item[1])
            if cur is None or cur != label:
                if stretch:
                    yield locus, label, stretch
                stretch, label = [], cur
            if cur is not None:
                stretch.append(item)
        if stretch:
            yield locus, label, stretch


def _overlays(
    model: ColumnModel,
    sequences: dict[tuple[str, str], list[tuple[int, GeneKey, int]]],
    masked: dict[GeneKey, tuple[str, int]],
    families: list[AtomFamily],
) -> list[dict]:
    order_of = {gene: order for placed in sequences.values() for _, gene, order in placed}
    number_of = {col.column_id: num for num, col in model.columns.items()}
    home: dict[str, str] = {}
    family_by_id: dict[str, AtomFamily] = {}
    family_ranks: dict[str, dict[str, int]] = {}
    hosts: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    host_anchor_ranks: dict[str, list[tuple[int, int]]] = {}
    retained_cols: dict[str, set[int]] = defaultdict(set)
    carried_fams: dict[str, set[str]] = defaultdict(set)
    for fam in families:
        family_by_id[fam.atom_id] = fam
        rank = {cid: idx for idx, cid in enumerate(fam.canonical_column_ids)}
        family_ranks[fam.atom_id] = rank
        for cid in fam.column_ids:
            home[cid] = fam.atom_id
        for inst in fam.instances:
            hosts[(inst.genome, inst.chromosome)].append(inst)
            retained_cols[inst.genome].update(inst.columns)
            carried_fams[inst.genome].add(fam.atom_id)
            host_anchor_ranks[inst.instance_id] = sorted(
                (order_of[g], rank[model.columns[c].column_id])
                for c, g in zip(inst.columns, inst.genes)
                if model.columns[c].column_id in rank
            )

    def _classify(genome: str, reason: str, relation: str, start: int, end: int, host: AtomInstance | None, col_ids: list[str], home_ids: list[str]) -> str:
        if reason == "breakpoint_region":
            return BREAKPOINT_REGION_RESIDUE
        folded: list[str] = []
        for cid in col_ids:
            if not folded or folded[-1] != cid:
                folded.append(cid)
        distinct_cids = set(folded)
        distinct_nums = {number_of[cid] for cid in distinct_cids}
        if relation == "nested" and host is not None and host.orientation in ("+", "-") and len(folded) >= 2 and len(folded) == len(distinct_cids):
            hf = family_by_id[host.atom_id]
            if all(cid in hf.column_ids for cid in distinct_cids) and not (distinct_nums & set(host.columns)):
                places = [family_ranks[host.atom_id][cid] for cid in folded]
                opp = (
                    all(a > b for a, b in zip(places, places[1:]))
                    if host.orientation == "+" else all(a < b for a, b in zip(places, places[1:]))
                )
                if opp:
                    anchors = host_anchor_ranks.get(host.instance_id, ())
                    pr = next((r for o, r in reversed(anchors) if o < start), None)
                    nr = next((r for o, r in anchors if o > end), None)
                    if pr is not None and nr is not None:
                        lo_r, hi_r = (pr, nr) if pr < nr else (nr, pr)
                        if all(lo_r < pl < hi_r for pl in places):
                            return MICRO_INVERSION
        if relation == "nested" and host is not None and home_ids == [host.atom_id] and (distinct_nums & set(host.columns)):
            return PARALOG_SHADOW
        if distinct_nums and all(len(model.columns[n].members.get(genome, ())) > 1 for n in distinct_nums):
            if any(n in retained_cols[genome] for n in distinct_nums) or any(a in carried_fams[genome] for a in home_ids):
                return PARALOG_SHADOW
        if relation == "nested" and host is not None and len(home_ids) == 1 and home_ids[0] != host.atom_id:
            home_f, host_f = family_by_id[home_ids[0]], family_by_id[host.atom_id]
            if (
                all(cid in home_f.column_ids for cid in distinct_cids)
                and any(i.genome != genome and (distinct_nums & set(i.columns)) for i in home_f.instances)
                and any(i.genome != genome for i in host_f.instances)
            ):
                return TRANSPOSED_INSERTION
        return UNCLASSIFIED_OVERLAY

    records = []
    for locus, label, stretch in _masked_stretches(sequences, masked):
        assert label is not None
        start, end = stretch[0][2], stretch[-1][2]
        host = next(
            (i for i in sorted(hosts.get(locus, ()), key=lambda x: x.start_order) if i.start_order < start and end < i.end_order),
            None,
        )
        col_ids = [model.columns[item[0]].column_id for item in stretch]
        relation = "nested" if host is not None else "between"
        home_ids = sorted({home[cid] for cid in col_ids if cid in home})
        records.append(
            {
                "genome": locus[0], "chromosome": locus[1], "start_order": start, "end_order": end,
                "coordinate_system": "gene_order", "n_columns": len(set(col_ids)),
                "column_ids": col_ids, "genes": [item[1] for item in stretch],
                "reason": label[0], "round": label[1], "relation": relation,
                "micro_event": _classify(locus[0], label[0], relation, start, end, host, col_ids, home_ids),
                "host_atom_id": host.atom_id if host is not None else "none",
                "host_instance_id": host.instance_id if host is not None else "none",
                "home_atom_ids": home_ids,
            }
        )
    return records


def _refine_boundaries(
    blocks: list[RawBlock],
    sequences: dict[tuple[str, str], list[tuple[int, GeneKey, int]]],
    masked: dict[GeneKey, tuple[str, int]],
    families: list[AtomFamily],
    *,
    min_block_anchors: int,
) -> list[dict]:
    retained_atom_of: dict[GeneKey, str] = {}
    by_locus: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    for fam in families:
        for inst in fam.instances:
            by_locus[(inst.genome, inst.chromosome)].append(inst)
            for gene in inst.genes:
                retained_atom_of[gene] = fam.atom_id

    bp_by_locus: dict[tuple[str, str], list[tuple[int, int, GeneKey]]] = defaultdict(list)
    bp_genes: set[GeneKey] = set()
    for locus, placed in sequences.items():
        for col, gene, order in placed:
            lbl = masked.get(gene)
            if lbl is not None and lbl[0] == "breakpoint_region":
                bp_by_locus[locus].append((order, col, gene))
                bp_genes.add(gene)
    if not bp_genes:
        return []

    comp_atoms: dict[GeneKey, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for block in sorted(blocks, key=lambda b: b.block_id):
        if block.n_anchors < min_block_anchors or block.genome1 == block.genome2:
            continue
        for a in block.anchors:
            if a.gene1 in bp_genes and a.gene2 in retained_atom_of:
                comp_atoms[a.gene1][retained_atom_of[a.gene2]].add(block.block_id)
            if a.gene2 in bp_genes and a.gene1 in retained_atom_of:
                comp_atoms[a.gene2][retained_atom_of[a.gene1]].add(block.block_id)

    records: list[dict] = []
    for locus in sorted(by_locus):
        band = bp_by_locus.get(locus)
        if not band:
            continue
        insts = sorted(by_locus[locus], key=lambda x: (x.start_order, x.end_order, x.instance_id))
        for left, right in zip(insts, insts[1:]):
            inside = [it for it in band if left.end_order < it[0] < right.start_order]
            if not inside:
                continue
            end_ev = next((b for b in left.boundary_evidence if b["boundary"] == "end"), None)
            start_ev = next((b for b in right.boundary_evidence if b["boundary"] == "start"), None)
            sides: list[tuple[int, str, set[str]]] = []
            for order, _, gene in inside:
                comp = comp_atoms.get(gene, {})
                lb, rb = comp.get(left.atom_id, set()), comp.get(right.atom_id, set())
                if lb and not rb:
                    sides.append((order, "left", set(lb)))
                elif rb and not lb:
                    sides.append((order, "right", set(rb)))
                else:
                    sides.append((order, "ambiguous", set()))
            left_orders = [o for o, s, _ in sides if s == "left"]
            right_orders = [o for o, s, _ in sides if s == "right"]
            raw_l, raw_r = left.end_order, right.start_order
            raw_w = max(0, raw_r - raw_l - 1)
            sup_blocks: set[str] = set()
            if left_orders and right_orders and max(left_orders) >= min(right_orders):
                ref_l, ref_r, ref_w, ref_status = raw_l, raw_r, raw_w, "conflict"
            else:
                ref_l, ref_r = raw_l, raw_r
                for o, s, blks in sides:
                    if s != "left":
                        break
                    ref_l = o
                    sup_blocks.update(blks)
                for o, s, blks in reversed(sides):
                    if s != "right" or o <= ref_l:
                        break
                    ref_r = o
                    sup_blocks.update(blks)
                ref_w = max(0, ref_r - ref_l - 1)
                ref_status = "tightened" if ref_w < raw_w else "unchanged"
            records.append(
                {
                    "genome": locus[0], "chromosome": locus[1],
                    "left_atom_id": left.atom_id, "right_atom_id": right.atom_id,
                    "left_instance_id": left.instance_id, "right_instance_id": right.instance_id,
                    "boundary_status": end_ev["status"] if end_ev is not None else "unknown",
                    "coordinate_system": "gene_order",
                    "raw_left_order": raw_l, "raw_right_order": raw_r, "raw_width": raw_w,
                    "refined_left_order": ref_l, "refined_right_order": ref_r, "refined_width": ref_w,
                    "n_region_genes": len(inside),
                    "n_assigned_left": len(left_orders), "n_assigned_right": len(right_orders),
                    "n_ambiguous": sum(s == "ambiguous" for _, s, _ in sides),
                    "supporting_blocks": sorted(sup_blocks), "refinement_status": ref_status,
                }
            )
            summary_iv = {
                "raw_left_order": raw_l, "raw_right_order": raw_r,
                "refined_left_order": ref_l, "refined_right_order": ref_r,
                "raw_width": raw_w, "refined_width": ref_w,
                "refinement_status": ref_status, "coordinate_system": "gene_order",
            }
            if end_ev is not None:
                end_ev["refined_interval"] = summary_iv
            if start_ev is not None:
                start_ev["refined_interval"] = summary_iv
    records.sort(key=lambda r: (r["genome"], r["chromosome"], r["raw_left_order"], r["raw_right_order"]))
    return records


def _adaptive_empty_limit(sequences, scale: int, atom_gap: int) -> int:
    steps = sorted(r[2] - lv[2] for lv, r in zip(sequences, sequences[1:]) if r[2] > lv[2])
    if len(steps) < scale:
        return scale * atom_gap
    trim = max(1, int(len(steps) * 0.05)) if len(steps) > 2 else 0
    core = steps[:-trim] if 0 < trim < len(steps) else steps
    return max(atom_gap, math.ceil(scale * (sum(core) / len(core))))


def _raw_continuations(blocks: list[RawBlock], panel: Panel, model: ColumnModel, min_block_anchors: int):
    spans = defaultdict(lambda: defaultdict(set))
    for block in sorted(blocks, key=lambda b: b.block_id):
        if block.n_anchors < min_block_anchors:
            continue
        for side, locus in enumerate(block_loci(block)):
            anchors = sorted(block.anchors, key=lambda a: panel.gene(a.gene1 if side == 0 else a.gene2).order)
            for l_a, r_a in zip(anchors, anchors[1:]):
                c1 = model.gene_column[l_a.gene1 if side == 0 else l_a.gene2]
                c2 = model.gene_column[r_a.gene1 if side == 0 else r_a.gene2]
                if c1 != c2:
                    spans[locus][frozenset((c1, c2))].add(block.block_id)
    return spans


def _empty_span_records(
    instance: AtomInstance,
    anchors: list[tuple[int, int, GeneKey]],
    allowed: int,
    raw_orders: list[int],
    continuations: dict[frozenset[int], set[str]],
) -> tuple[list[dict], list[tuple[int, dict]]]:
    records, splits = [], []
    for idx, (left, right) in enumerate(zip(anchors, anchors[1:])):
        empty = right[0] - left[0] - 1
        if empty <= allowed:
            continue
        s_ord, e_ord = left[0] + 1, right[0] - 1
        inside = raw_orders[bisect_left(raw_orders, s_ord) : bisect_right(raw_orders, e_ord)]
        pts = [left[0], *inside, right[0]]
        max_gap = max(b - a - 1 for a, b in zip(pts, pts[1:]))
        cont = tuple(sorted(continuations.get(frozenset((left[1], right[1])), ())))
        if cont and inside and max_gap <= allowed:
            continue
        rec = {
            "atom_id": instance.atom_id, "instance_id": instance.instance_id,
            "genome": instance.genome, "chromosome": instance.chromosome,
            "start_order": s_ord, "end_order": e_ord, "coordinate_system": "gene_order",
            "empty_genes": empty, "allowed_empty_genes": allowed,
            "max_no_anchor_gap": max_gap, "nested_raw_anchors": len(inside),
            "continuation_blocks": list(cont), "reason": EMPTY_SPAN_EXCEEDS_LOCAL_SCALE,
        }
        records.append(rec)
        splits.append((idx, rec))
    return records, splits


def _plain_subspan_entries(
    instance: AtomInstance,
    anchors: list[tuple[int, int, GeneKey]],
    splits: list[tuple[int, dict]],
    min_segment_columns: int,
    model: ColumnModel,
) -> list[dict]:
    entries: list[dict] = []
    cursor = 0
    chunks: list[tuple[list[tuple[int, int, GeneKey]], dict | None]] = []
    for split_idx, rec in splits:
        chunks.append((anchors[cursor : split_idx + 1], rec))
        cursor = split_idx + 1
    chunks.append((anchors[cursor:], None))
    for chunk, gap_rec in chunks:
        if chunk:
            s_ord, e_ord = chunk[0][0], chunk[-1][0]
            sub_cols = [c for _, c, _ in chunk]
            sub_genes = [g for _, _, g in chunk]
            n_dist = len(set(sub_cols))
            if n_dist >= min_segment_columns and instance.status == "present":
                counts = Counter(sub_cols)
                mult = tuple(sorted((model.columns[c].column_id, counts[c]) for c in counts))
                entries.append(
                    {
                        "kind": "atom", "atom_id": instance.atom_id,
                        "instance_id": _digest("SIP", [instance.instance_id, s_ord, e_ord, sorted(sub_genes)]),
                        "subspan_of": instance.instance_id, "orientation": instance.orientation,
                        "copy_id": instance.copy_id, "copy_index": instance.copy_index,
                        "copy_status": instance.copy_status, "copy_slot_id": instance.copy_slot_id,
                        "epoch": instance.epoch, "epoch_path": instance.epoch_path,
                        "copy_model_status": instance.copy_model_status,
                        "status": instance.status, "unit_status": "segment",
                        "conflict_status": instance.conflict_status,
                        "repeat_profile_id": _digest("SR", mult), "column_multiplicity": mult,
                        "ambiguity_reasons": (), "start_order": s_ord, "end_order": e_ord,
                        "n_columns": len(sub_cols), "n_distinct_columns": n_dist,
                        "n_genes": len(sub_genes), "n_unplaced_within": e_ord - s_ord + 1 - len(sub_genes),
                    }
                )
            else:
                entries.append(
                    {
                        "kind": "gap", "status": "unknown", "reason": "subscale_plain_subspan",
                        "start_order": s_ord, "end_order": e_ord,
                        "covered_by": [instance.atom_id, instance.instance_id], "n_distinct_columns": n_dist,
                    }
                )
        if gap_rec is not None:
            entries.append(
                {
                    "kind": "gap", "status": "unknown", "reason": "unsupported_internal_span",
                    "start_order": gap_rec["start_order"], "end_order": gap_rec["end_order"],
                    "covered_by": [instance.atom_id, instance.instance_id],
                    "empty_genes": gap_rec["empty_genes"], "allowed_empty_genes": gap_rec["allowed_empty_genes"],
                }
            )
    return entries


def _atomize_backbone(
    panel: Panel,
    model: ColumnModel,
    blocks: list[RawBlock],
    sequences: dict[tuple[str, str], list[tuple[int, GeneKey, int]]],
    *,
    min_block_anchors: int,
    atom_gap: int,
    min_refuters: int,
    min_segment_columns: int,
    backbone_max_rounds: int,
    min_marker_genes: int,
    epoch_paths: dict[str, tuple[str, ...]],
    genome_copies: dict[str, int] | None = None,
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "off",
    hierarchy_tree: SpeciesTree | None = None,
    isolated_outgroups: frozenset[str] = frozenset(),
    filter_spanned_ends: bool = False,
) -> Atomization:
    backbone = build_backbone(
        panel, model, blocks, sequences,
        min_segment_columns=min_segment_columns, min_block_anchors=min_block_anchors,
        atom_gap=atom_gap, min_refuters=min_refuters, max_rounds=backbone_max_rounds,
        species_tree=species_tree, tree_weighting=tree_weighting if species_tree is not None else "off",
        isolated_outgroups=isolated_outgroups,
        filter_spanned_ends=filter_spanned_ends,
    )
    order, layout = backbone.order, backbone.layout
    partners = {b.block_id: block_loci(b) for b in blocks}
    refuting: dict[frozenset[str], set[tuple[str, str]]] = defaultdict(set)
    for row in order.junctions:
        if row["status"] in ("breakpoint", "clade_specific_synteny"):
            pids = frozenset((row["left_column_id"], row["right_column_id"]))
            for ref in row["refuters"]:
                g, c = ref.split(":", 1)
                refuting[pids].add((g, c))

    in_locus: dict[tuple[str, str], list] = defaultdict(list)
    for member in backbone.families:
        for piece in member.pieces:
            in_locus[piece.locus].append(piece)
    evidence: dict[int, list[dict]] = defaultdict(list)
    for locus, pieces in in_locus.items():
        pieces.sort(key=lambda p: p.positions[0])
        occs = layout.sequence[locus]
        spans = order.local_continuations.get(locus, {})
        for left, right in zip(pieces, pieces[1:]):
            sources, continuation, contradicting = set(), set(), set()
            for pos in range(left.positions[-1], right.positions[0]):
                pair = frozenset((occs[pos].column, occs[pos + 1].column))
                sources.update(order.cuts.get(pair, ()))
                if (locus, pos) in backbone.forced:
                    sources.add(CONSENSUS_REFUTED)
                crossing = spans.get(pair, ())
                continuation.update(crossing)
                refs = refuting.get(frozenset(model.columns[c].column_id for c in pair), ())
                for bid in crossing:
                    first, second = partners[bid]
                    other = second if first == locus else first
                    if other in refs or (other[0], "*") in refs:
                        contradicting.add(bid)
            rec = {
                "columns": sorted((model.columns[occs[left.positions[-1]].column].column_id, model.columns[occs[right.positions[0]].column].column_id)),
                "sources": tuple(sorted(sources)) if sources else (PROJECTED,),
                "status": "observed" if sources else "projected",
                "continuation_blocks": tuple(sorted(continuation)),
                "contradicting_blocks": tuple(sorted(contradicting)),
                "conflict_status": "contested" if contradicting else "uncontested",
            }
            evidence[id(left)].append({"boundary": "end", **rec})
            evidence[id(right)].append({"boundary": "start", **rec})

    conflicts: list[dict] = []
    families: list[AtomFamily] = []
    for member in backbone.families:
        carried = {layout.sequence[p.locus][pos].column for p in member.pieces for pos in p.positions}
        fwd = tuple(model.columns[c].column_id for c in member.columns if c in carried)
        flipped = fwd[::-1] < fwd
        atom_id = _digest("S", sorted(fwd))
        fam = AtomFamily(atom_id, frozenset(fwd), fwd[::-1] if flipped else fwd)
        for piece in member.pieces:
            locus = piece.locus
            run = [layout.sequence[locus][pos] for pos in piece.positions]
            cols = tuple(o.column for o in run for _ in o.genes)
            genes = tuple(g for o in run for g in o.genes)
            orient = ("-" if piece.orientation == "+" else "+") if flipped else piece.orientation
            bev = tuple(sorted(evidence[id(piece)], key=lambda r: r["boundary"], reverse=True))
            statuses = {b["conflict_status"] for b in bev}
            counts = Counter(cols)
            mult = tuple(sorted((model.columns[c].column_id, counts[c]) for c in counts))
            partial = any(model.member_source[g] != "block" for g in genes)
            fam.instances.append(
                AtomInstance(
                    instance_id=_digest("SI", [atom_id, locus[0], locus[1], run[0].start_order, run[-1].end_order, sorted(genes)]),
                    atom_id=atom_id, genome=locus[0], chromosome=locus[1],
                    start_order=run[0].start_order, end_order=run[-1].end_order,
                    columns=cols, genes=genes, orientation=orient,
                    status="partial" if partial else "present", boundary_evidence=bev,
                    conflict_status="contested" if "contested" in statuses else "uncontested" if "uncontested" in statuses else "unknown",
                    repeat_profile_id=_digest("SR", mult), column_multiplicity=mult,
                    partition_reasons=(), unit_status="partial" if partial else "segment",
                )
            )
        fam.instances.sort(key=lambda i: (i.genome, i.chromosome, i.start_order, i.instance_id))
        _assign_copies(fam, epoch_paths, conflicts, genome_copies=genome_copies)
        families.append(fam)
    families.sort(key=lambda f: f.atom_id)
    # Release layout/support tables once families and boundary evidence are built.
    order.layout = None
    order.support = {}
    order.support_genomes = {}
    order.clade_support = {}
    order.pd_support = {}
    del layout, evidence, in_locus, refuting, partners

    raw_cont = _raw_continuations(blocks, panel, model, min_block_anchors)
    raw_orders = {loc: sorted({it[2] for it in pl}) for loc, pl in sequences.items()}
    allowed_by_locus = {loc: _adaptive_empty_limit(pl, min_segment_columns, atom_gap) for loc, pl in sequences.items()}
    copy_phasing = phase_copy_slots(panel, model, blocks, families, allowed_by_locus=allowed_by_locus, min_block_anchors=min_block_anchors)

    empty_spans, plain_subspans = [], {}
    plain_subspan_count = subscale_flank_count = 0
    for fam in families:
        for inst in fam.instances:
            locus = (inst.genome, inst.chromosome)
            anchors = sorted(((panel.gene(g).order, c, g) for c, g in zip(inst.columns, inst.genes)), key=lambda x: (x[0], x[1], x[2]))
            recs, splits = _empty_span_records(inst, anchors, allowed_by_locus[locus], raw_orders.get(locus, []), raw_cont.get(locus, {}))
            if recs:
                inst.unit_status = "unknown"
                inst.partition_reasons = tuple(dict.fromkeys([*(inst.partition_reasons or ()), EMPTY_SPAN_EXCEEDS_LOCAL_SCALE]))
                empty_spans.extend(recs)
                proj = _plain_subspan_entries(inst, anchors, splits, min_segment_columns, model)
                plain_subspans[inst.instance_id] = proj
                plain_subspan_count += sum(e["kind"] == "atom" for e in proj)
                subscale_flank_count += sum(e.get("reason") == "subscale_plain_subspan" for e in proj)
    empty_spans.sort(key=lambda r: (r["genome"], r["chromosome"], r["start_order"], r["end_order"], r["instance_id"]))
    del raw_cont, raw_orders

    reasons_count = Counter(r for r, _ in backbone.masked.values())
    placed = sum(len(pl) for pl in sequences.values())
    boundary_counts = Counter(
        (b["status"], b["conflict_status"])
        for f in families for i in f.instances for b in i.boundary_evidence if b["boundary"] == "end"
    )
    overlays = _overlays(model, sequences, backbone.masked, families)
    refined = _refine_boundaries(blocks, sequences, backbone.masked, families, min_block_anchors=min_block_anchors)
    covered = [g for r in overlays for g in r["genes"]]
    overlay_coverage = {
        "stretches": len(overlays), "genes": len(covered), "unique_genes": len(set(covered)),
        "demoted_genes": len(backbone.masked),
        "distinct_columns": len({cid for r in overlays for cid in r["column_ids"]}),
        "by_reason": dict(sorted(Counter(r["reason"] for r in overlays).items())),
        "by_relation": dict(sorted(Counter(r["relation"] for r in overlays).items())),
        "by_micro_event": dict(sorted(Counter(r["micro_event"] for r in overlays).items())),
        "genes_by_micro_event": dict(sorted((ev, sum(len(r["genes"]) for r in overlays if r["micro_event"] == ev)) for ev in {r["micro_event"] for r in overlays})),
        "complete": len(covered) == len(set(covered)) == len(backbone.masked) and set(covered) == set(backbone.masked),
    }
    refinement_summary = {
        "regions": len(refined),
        "by_status": dict(sorted(Counter(r["refinement_status"] for r in refined).items())),
        "raw_width_total": sum(r["raw_width"] for r in refined),
        "refined_width_total": sum(r["refined_width"] for r in refined),
    }
    empty_summary = {
        "policy": "local_k_trimmed_mean_split_v3",
        "unknown_instances": len({r["instance_id"] for r in empty_spans}),
        "unknown_gaps": len(empty_spans),
        "plain_subspans": plain_subspan_count,
        "subscale_flanks": subscale_flank_count,
        "by_genome": dict(sorted(Counter(r["genome"] for r in empty_spans).items())),
    }
    tree_evidence = (
        {
            "weighting": "pd_v1" if tree_weighting == "pd" else "root_clade_v1",
            "root_clades": [list(c) for c in sorted({tuple(sorted(species_tree.root_clade(g))) for g in panel.genomes})],
            "clade_specific_junctions": len(order.clade_specific),
        }
        if species_tree is not None else {}
    )
    outgroup_isolation = (
        {
            "policy": "basal_outgroup_isolation_v1",
            "isolated_outgroups": sorted(isolated_outgroups),
            "outgroup_only_refutations": sum(
                row["status"] == "outgroup_only_refutation" for row in order.junctions
            ),
        }
        if isolated_outgroups else {}
    )
    family_instances = sum(len(f.instances) for f in families)
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "stage4 backbone atoms: families=%d instances=%d placed=%d demoted=%d "
            "demoted_by_reason=%s gene_fraction=%.3f boundaries=%s",
            len(families), family_instances, placed, len(backbone.masked),
            _fmt_counts(reasons_count),
            (placed - len(backbone.masked)) / placed if placed else 0.0,
            ",".join(f"{s}_{c}:{n}" for (s, c), n in sorted(boundary_counts.items())) or "-",
        )
        logger.debug(
            "stage4 backbone extras: overlays=%d by_reason=%s micro_events=%s "
            "empty_gaps=%d unknown_instances=%d plain_subspans=%d subscale_flanks=%d "
            "refined=%d refined_status=%s copy_slots=%d",
            overlay_coverage["stretches"],
            _fmt_counts(Counter(overlay_coverage["by_reason"])),
            _fmt_counts(Counter(overlay_coverage["by_micro_event"])),
            empty_summary["unknown_gaps"], empty_summary["unknown_instances"],
            empty_summary["plain_subspans"], empty_summary["subscale_flanks"],
            refinement_summary["regions"],
            _fmt_counts(Counter(refinement_summary["by_status"])),
            len(copy_phasing.get("slots") or ()),
        )
    if probe.enabled:
        probe.sample(
            "atoms:backbone:post", overlays=len(overlays), empty_spans=len(empty_spans),
            refined=len(refined), copy_slots=len(copy_phasing.get("slots") or ()),
        )
    atomization = Atomization(
        families=families, cuts=dict(order.cuts),
        sequences=_sequence_report(panel, families, min_marker_genes, overlays),
        conflicts=conflicts, unknown_cuts=order.unknown, junctions=order.junctions,
        local_continuations=order.local_continuations, overlays=overlays,
        empty_spans=empty_spans, plain_subspans=plain_subspans,
        refined_boundaries=refined, copy_phasing=copy_phasing,
        backbone={
            "min_segment_columns": min_segment_columns, "max_rounds": backbone_max_rounds,
            "converged": backbone.converged, "warnings": list(backbone.warnings),
            "rounds": backbone.rounds, "refinement": backbone.refinement,
            "placed_genes": placed, "demoted_genes": len(backbone.masked),
            "demoted_by_reason": dict(sorted(reasons_count.items())),
            "backbone_gene_fraction": (placed - len(backbone.masked)) / placed if placed else 0.0,
            "boundaries": {f"{s}_{c}": n for (s, c), n in sorted(boundary_counts.items())},
            "boundary_refinement": refinement_summary,
            "copy_phasing": {k: v for k, v in copy_phasing.items() if k not in ("slots", "conflicts")},
            "overlays": overlay_coverage, "empty_spans": empty_summary,
            **({"tree": tree_evidence} if species_tree is not None else {}),
            **({"outgroup_isolation": outgroup_isolation} if isolated_outgroups else {}),
        },
    )
    resolved_tree = hierarchy_tree if hierarchy_tree is not None else species_tree
    if resolved_tree is not None:
        hierarchical = build_hierarchical_blocks(atomization, resolved_tree)
        atomization.hierarchical_blocks = hierarchical
        atomization.backbone["hierarchical_blocks"] = hierarchical["summary"]
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug("stage4 hierarchical blocks: %s", hierarchical["summary"])
    return atomization


def atomize(
    panel: Panel,
    model: ColumnModel,
    blocks: Iterable[RawBlock],
    *,
    min_block_anchors: int = 8,
    atom_gap: int = 6,
    min_marker_genes: int = 1,
    copy_epochs: dict[str, str | Iterable[str]] | None = None,
    genome_copies: dict[str, int] | None = None,
    cut_rule: str = "order",
    min_refuters: int = 1,
    split_unknown: bool = False,
    family_min_overlap: float = 0.5,
    min_segment_columns: int = 8,
    backbone_max_rounds: int = 100,
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "off",
    hierarchy_tree: SpeciesTree | None = None,
    isolated_outgroups: Iterable[str] = (),
    filter_spanned_ends: bool = False,
) -> Atomization:
    if cut_rule not in ("order", "backbone"):
        raise ValueError(f"unknown cut rule: {cut_rule}")
    if min_refuters < 1:
        raise ValueError("min_refuters must be at least one")
    if not 0 < family_min_overlap <= 1:
        raise ValueError("family_min_overlap must be in (0, 1]")
    blocks = list(blocks)
    isolated = frozenset(isolated_outgroups)
    epoch_paths = {g: (v,) if isinstance(v, str) else tuple(v) for g, v in (copy_epochs or {}).items()}
    sequences = _placed_sequences(panel, model)
    if cut_rule == "backbone":
        return _atomize_backbone(
            panel, model, blocks, sequences,
            min_block_anchors=min_block_anchors, atom_gap=atom_gap, min_refuters=min_refuters,
            min_segment_columns=min_segment_columns, backbone_max_rounds=backbone_max_rounds,
            min_marker_genes=min_marker_genes, epoch_paths=epoch_paths,
            genome_copies=genome_copies,
            species_tree=species_tree, tree_weighting=tree_weighting, hierarchy_tree=hierarchy_tree,
            isolated_outgroups=isolated,
            filter_spanned_ends=filter_spanned_ends,
        )
    order = order_cuts(
        panel, model, blocks, sequences,
        min_block_anchors=min_block_anchors, atom_gap=atom_gap, min_refuters=min_refuters,
        species_tree=species_tree, tree_weighting=tree_weighting if species_tree is not None else "off",
        isolated_outgroups=isolated,
    )
    cuts = dict(order.cuts)
    unknown_cuts = order.unknown
    if split_unknown:
        cuts.update(unknown_cuts)
    confirmed, continuations = set(order.cuts), order.continuations
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "stage4 order cuts: confirmed=%d unknown=%d continuations=%d junctions=%d "
            "junction_status=%s split_unknown=%s loci=%d placed_columns=%d",
            len(cuts), len(unknown_cuts), len(continuations), len(order.junctions),
            _fmt_counts(Counter(r["status"] for r in order.junctions)),
            split_unknown, len(sequences), sum(len(p) for p in sequences.values()),
        )
    if probe.enabled:
        probe.sample(
            "atoms:order_cuts", cuts=len(cuts), unknown_cuts=len(unknown_cuts),
            loci=len(sequences), placed=sum(len(p) for p in sequences.values()),
        )
    grouped: dict[frozenset[int], list[AtomInstance]] = {}
    block_loci_of = {b.block_id: block_loci(b) for b in blocks}
    conflicts: list[dict] = []
    for locus, placed in sequences.items():
        if not placed:
            continue
        runs = _split_runs(placed, cuts)
        for idx, run in enumerate(runs):
            if not run:
                continue
            cols = tuple(it[0] for it in run)
            genes = tuple(it[1] for it in run)
            bnds = []
            if idx > 0:
                bnds.append(("start", runs[idx - 1][-1][0], run[0][0]))
            if idx + 1 < len(runs):
                bnds.append(("end", run[-1][0], runs[idx + 1][0][0]))
            bev = []
            for bnd, lc, rc in bnds:
                pair = frozenset((lc, rc))
                obs = pair in confirmed
                bev.append(
                    {
                        "boundary": bnd,
                        "columns": sorted((model.columns[lc].column_id, model.columns[rc].column_id)),
                        "sources": tuple(sorted(cuts.get(pair, ()))),
                        "status": "observed" if obs else "unknown",
                        "continuation_blocks": tuple(sorted(bid for bid in continuations.get(pair, set()) if locus in block_loci_of.get(bid, ()))),
                        "conflict_status": "uncontested" if obs else "unknown",
                    }
                )
            partial = any(model.member_source[g] != "block" for g in genes)
            counts = Counter(cols)
            mult = tuple(sorted((model.columns[c].column_id, counts[c]) for c in counts))
            grouped.setdefault(frozenset(cols), []).append(
                AtomInstance(
                    instance_id="", atom_id="", genome=locus[0], chromosome=locus[1],
                    start_order=run[0][2], end_order=run[-1][2], columns=cols, genes=genes,
                    status="partial" if partial else "present", boundary_evidence=tuple(bev),
                    conflict_status="uncontested" if any(b["conflict_status"] == "uncontested" for b in bev) else "unknown",
                    repeat_profile_id=_digest("SR", mult), column_multiplicity=mult,
                )
            )

    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "stage4 instances: groups=%d instances=%d partial=%d",
            len(grouped), sum(len(v) for v in grouped.values()),
            sum(1 for insts in grouped.values() for inst in insts if inst.status == "partial"),
        )
    conflicts_before_families = len(conflicts)
    families = []
    for cols_set, insts in _cluster_families(grouped, model, family_min_overlap, conflicts):
        cids = frozenset(model.columns[c].column_id for c in cols_set)
        atom_id = _digest("S", sorted(cids))
        canonical = _canonical_order(insts, model)
        fam = AtomFamily(atom_id, cids, canonical, insts)
        for inst in insts:
            inst.atom_id = atom_id
            inst.orientation = _subsequence_orientation(inst, canonical, model)
            if len(inst.columns) >= 2 and inst.orientation == "ambiguous":
                conflicts.append(
                    {"type": "nonlinear_atom_instance", "atom_id": atom_id, "genome": inst.genome, "chromosome": inst.chromosome, "start_order": inst.start_order, "end_order": inst.end_order}
                )
            inst.instance_id = _digest("SI", [atom_id, inst.genome, inst.chromosome, inst.start_order, inst.end_order, sorted(inst.genes)])
        insts.sort(key=lambda i: (i.genome, i.chromosome, i.start_order, i.instance_id))
        _assign_copies(fam, epoch_paths, conflicts, genome_copies=genome_copies)
        for inst in insts:
            inst.unit_status = (
                "fragment" if len(inst.columns) < 2
                else "partial" if inst.status == "partial"
                else "ambiguous" if inst.ambiguity_reasons
                else "segment"
            )
        families.append(fam)
    family_instances = sum(len(f.instances) for f in families)
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "stage4 families: families=%d instances=%d nonlinear=%d unit_status=%s "
            "copy_status=%s instances_per_family=%s",
            len(families), family_instances, len(conflicts) - conflicts_before_families,
            _fmt_counts(Counter(i.unit_status for f in families for i in f.instances)),
            _fmt_counts(Counter(i.copy_status for f in families for i in f.instances)),
            _fmt_counts(Counter(len(f.instances) for f in families)),
        )
    if probe.enabled:
        probe.sample("atoms:families", families=len(families), instances=family_instances)
    families.sort(key=lambda f: f.atom_id)
    return Atomization(
        families=families, cuts=cuts, sequences=_sequence_report(panel, families, min_marker_genes),
        conflicts=conflicts, unknown_cuts=unknown_cuts, junctions=order.junctions, local_continuations=order.local_continuations,
    )


def _lineage_evidence(families: Iterable[AtomFamily]) -> list[dict]:
    records = {
        json.dumps(
            {
                "atom_id": f.atom_id, "instance_id": i.instance_id, "genome": i.genome, "chromosome": i.chromosome,
                "boundary": b["boundary"], "columns": list(b["columns"]), "sources": list(b["sources"]),
                "status": b["status"], "continuation_blocks": list(b["continuation_blocks"]), "conflict_status": b["conflict_status"],
            },
            sort_keys=True, separators=(",", ":"),
        )
        for f in families for i in f.instances for b in i.boundary_evidence if b["sources"]
    }
    return [json.loads(r) for r in sorted(records)]


def _lineage_conflict_status(evidence: list[dict]) -> str:
    return "unknown" if not evidence else ("contested" if any(r["conflict_status"] == "contested" for r in evidence) else "uncontested")


def diff_atoms(previous: Iterable[AtomFamily], current: Iterable[AtomFamily]) -> list[dict]:
    old = {f.atom_id: f for f in previous}
    new = {f.atom_id: f for f in current}
    events = []
    for atom_id, fam in sorted(old.items()):
        if atom_id in new:
            cur = new[atom_id]
            if fam.repeat_profile_ids != cur.repeat_profile_ids:
                bev = _lineage_evidence((cur,))
                events.append(
                    {
                        "event": "multiplicity_changed", "old": [atom_id], "new": [atom_id],
                        "evidence": [{"rule": "repeat_profile_content", "atom_id": atom_id, "old": list(fam.repeat_profile_ids), "new": list(cur.repeat_profile_ids)}, *bev],
                        "status": "observed", "conflict_status": _lineage_conflict_status(bev),
                    }
                )
            else:
                events.append(
                    {"event": "unchanged", "old": [atom_id], "new": [atom_id], "evidence": [{"rule": "content_identity", "atom_id": atom_id}], "status": "observed", "conflict_status": "uncontested"}
                )
            continue
        desc = [c for c in new.values() if c.column_ids < fam.column_ids]
        union = frozenset().union(*(c.column_ids for c in desc)) if desc else frozenset()
        ev = "split" if len(desc) > 1 and union == fam.column_ids else ("revised" if desc else "removed")
        evidence = _lineage_evidence(desc) if desc else []
        events.append(
            {
                "event": ev, "old": [atom_id], "new": sorted(c.atom_id for c in desc),
                "evidence": evidence, "status": "observed" if evidence else "unknown",
                "conflict_status": _lineage_conflict_status(evidence),
            }
        )
    old_cols = frozenset().union(*(f.column_ids for f in old.values())) if old else frozenset()
    represented = {nid for e in events for nid in e["new"]}
    for atom_id, fam in sorted(new.items()):
        if atom_id not in represented and not fam.column_ids <= old_cols:
            evidence = _lineage_evidence((fam,))
            events.append(
                {"event": "added", "old": [], "new": [atom_id], "evidence": evidence, "status": "observed" if evidence else "unknown", "conflict_status": _lineage_conflict_status(evidence)}
            )
    return sorted(events, key=lambda e: (e["event"], e["old"], e["new"]))
