#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Deterministic polyploid homologous copy-slot phasing (ARCHITECTURE §2.4)."""

from __future__ import annotations

import hashlib
import json
import statistics
from collections import Counter, defaultdict
from typing import TYPE_CHECKING, Iterable

from pancake.multigenome.model import GeneKey, Panel, RawBlock

if TYPE_CHECKING:
    from pancake.multigenome.atoms import AtomFamily, AtomInstance
    from pancake.multigenome.profile import ColumnModel


def _digest(prefix: str, payload: object) -> str:
    text = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return prefix + hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


def _reference_genomes(genome: str, families: list[AtomFamily]) -> list[str]:
    total, single = Counter(), Counter()
    for fam in families:
        if genome not in fam.copy_counts:
            continue
        for other, cnt in fam.copy_counts.items():
            if other != genome:
                total[other] += 1
                if cnt == 1:
                    single[other] += 1
    return [o for o in sorted(total) if total[o] >= 1 and single[o] / total[o] >= 0.8]


def phase_copy_slots(
    panel: Panel,
    model: ColumnModel,
    blocks: Iterable[RawBlock],
    families: list[AtomFamily],
    *,
    allowed_by_locus: dict[tuple[str, str], int],
    min_block_anchors: int = 8,
) -> dict:
    """Assign conflict-free chromosome-local copy_slot_id and copy_status."""
    blocks = list(blocks)
    inst_by_id: dict[str, AtomInstance] = {}
    gene_to_inst: dict[GeneKey, AtomInstance] = {}
    by_genome: dict[str, list[AtomInstance]] = defaultdict(list)
    by_locus: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    family_copies: dict[tuple[str, str], list[AtomInstance]] = defaultdict(list)
    for fam in families:
        for inst in fam.instances:
            if inst.copy_status == "single":
                inst.copy_slot_id, inst.copy_slot_evidence = "single", ("single_copy",)
            else:
                inst.copy_slot_id, inst.copy_slot_evidence = "unknown", ()
            inst_by_id[inst.instance_id] = inst
            by_genome[inst.genome].append(inst)
            by_locus[(inst.genome, inst.chromosome)].append(inst)
            family_copies[(inst.genome, fam.atom_id)].append(inst)
            for gene in inst.genes:
                gene_to_inst[gene] = inst
    for insts in by_locus.values():
        insts.sort(key=lambda x: (x.start_order, x.end_order, x.instance_id))

    ks_index = getattr(model, "ks_index", None) or {}
    inst_ref_genes: dict[tuple[str, str], set[GeneKey]] = defaultdict(set)
    inst_ref_ks: dict[tuple[str, str], list[float]] = defaultdict(list)
    raw_bridged: set[frozenset[str]] = set()
    for block in sorted(blocks, key=lambda b: b.block_id):
        if block.n_anchors < min_block_anchors:
            continue
        for side in (0, 1):
            seen = sorted(
                (panel.gene(g).order, inst.instance_id)
                for a in block.anchors
                for g in (a.gene1 if side == 0 else a.gene2,)
                if (inst := gene_to_inst.get(g)) is not None
            )
            ordered_ids: list[str] = []
            for _, iid in seen:
                if not ordered_ids or ordered_ids[-1] != iid:
                    ordered_ids.append(iid)
            for lid, rid in zip(ordered_ids, ordered_ids[1:]):
                raw_bridged.add(frozenset((lid, rid)))
        if block.genome1 == block.genome2:
            continue
        for a in block.anchors:
            g1, g2 = a.gene1, a.gene2
            i1, i2 = gene_to_inst.get(g1), gene_to_inst.get(g2)
            ks_val = ks_index.get(tuple(sorted((g1, g2))))
            for inst, gene, other_g in ((i1, g1, g2[0]), (i2, g2, g1[0])):
                if inst is not None:
                    inst_ref_genes[(inst.instance_id, other_g)].add(gene)
                    if ks_val is not None:
                        inst_ref_ks[(inst.instance_id, other_g)].append(ks_val)

    ref_triples_by_ends: dict[tuple[str, str], dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for (ref_g, _), insts in by_locus.items():
        for a, b, c in zip(insts, insts[1:], insts[2:]):
            if len({a.atom_id, b.atom_id, c.atom_id}) == 3:
                ref_triples_by_ends[(a.atom_id, c.atom_id)][b.atom_id].add(ref_g)
                ref_triples_by_ends[(c.atom_id, a.atom_id)][b.atom_id].add(ref_g)

    slot_records, conflicts = [], []
    edges_by_ev: Counter = Counter()
    phased_total = ambiguous_total = single_total = 0

    for genome in sorted(by_genome):
        g_insts = by_genome[genome]
        multi_insts = [i for i in g_insts if len(family_copies[(genome, i.atom_id)]) >= 2]
        single_total += len(g_insts) - len(multi_insts)
        if not multi_insts:
            continue
        multi_ids = {i.instance_id for i in multi_insts}
        refs = _reference_genomes(genome, families)

        parent_label: dict[str, tuple[str, str]] = {}
        if len(refs) >= 2:
            for inst in multi_insts:
                n_genes = max(1, len(inst.genes))
                ks_scores = sorted(
                    (float(statistics.median(vals)), ref)
                    for ref in refs
                    if len(vals := inst_ref_ks.get((inst.instance_id, ref), ())) >= 3
                )
                if len(ks_scores) >= 2 and ks_scores[1][0] >= 2.0 * max(ks_scores[0][0], 1e-4) and (ks_scores[1][0] - ks_scores[0][0]) >= 0.03:
                    parent_label[inst.instance_id] = (ks_scores[0][1], "parental_ks_affinity")
                    continue
                dens = sorted(
                    ((len(gs := inst_ref_genes.get((inst.instance_id, r), ())) / n_genes, len(gs), r) for r in refs),
                    key=lambda x: (-x[0], -x[1], x[2]),
                )
                if len(dens) >= 2 and dens[0][1] >= 4 and dens[0][0] >= 0.5 and (dens[0][0] - dens[1][0]) >= 0.25:
                    parent_label[inst.instance_id] = (dens[0][2], "parental_anchor_affinity")

        by_fp: dict[tuple[str, str], list[str]] = defaultdict(list)
        for iid, (ref, _) in parent_label.items():
            by_fp[(inst_by_id[iid].atom_id, ref)].append(iid)
        for (atom_id, ref), iids in sorted(by_fp.items()):
            if len(iids) > 1:
                conflicts.append({"type": "duplicate_parental_affinity", "genome": genome, "atom_id": atom_id, "parent_genome": ref, "instance_ids": sorted(iids)})
                for iid in iids:
                    parent_label.pop(iid, None)

        cannot_link = {
            frozenset((copies[idx].instance_id, right.instance_id))
            for (g, _), copies in family_copies.items()
            if g == genome and len(copies) >= 2
            for idx in range(len(copies))
            for right in copies[idx + 1 :]
        }
        cand_edges: list[tuple[int, tuple, str, str, str]] = []
        by_lp: dict[tuple[str, str], list[tuple[str, str]]] = defaultdict(list)
        for iid in sorted(parent_label):
            ref, ev = parent_label[iid]
            by_lp[(inst_by_id[iid].chromosome, ref)].append((iid, ev))
        for (chrom, ref), members in sorted(by_lp.items()):
            members.sort()
            for idx, (u, ev_u) in enumerate(members):
                for v, ev_v in members[idx + 1 :]:
                    ev = "parental_ks_affinity" if "parental_ks_affinity" in (ev_u, ev_v) else "parental_anchor_affinity"
                    cand_edges.append((0 if ev == "parental_ks_affinity" else 3, (ref, chrom, u, v), u, v, ev))

        refs_set = set(refs)
        for locus in sorted(loc for loc in by_locus if loc[0] == genome):
            insts, allowed = by_locus[locus], allowed_by_locus.get(locus, 8)
            for left, right in zip(insts, insts[1:]):
                if left.instance_id not in multi_ids or right.instance_id not in multi_ids or left.atom_id == right.atom_id:
                    continue
                if left.orientation not in ("+", "-") or right.orientation not in ("+", "-"):
                    continue
                end_ev = next((b for b in left.boundary_evidence if b["boundary"] == "end"), None)
                if end_ev is not None and end_ev.get("conflict_status") == "contested":
                    continue
                gap = max(0, right.start_order - left.end_order - 1)
                bridged = frozenset((left.instance_id, right.instance_id)) in raw_bridged
                if gap <= allowed or (bridged and gap <= 2 * allowed):
                    cand_edges.append((1, (0 if bridged else 1, gap, left.instance_id, right.instance_id), left.instance_id, right.instance_id, "cis_collinear"))
                    continue
                if gap <= 3 * allowed:
                    mids = ref_triples_by_ends.get((left.atom_id, right.atom_id))
                    if mids:
                        for mid_atom, ref_set in sorted(mids.items()):
                            if not (ref_set & refs_set):
                                continue
                            sisters = [m for m in family_copies.get((genome, mid_atom), ()) if m.chromosome != locus[1]]
                            if sisters:
                                cand_edges.append((2, (gap, left.instance_id, right.instance_id, mid_atom), left.instance_id, right.instance_id, "complementary_fractionation"))
                                for sis in sisters:
                                    cannot_link.add(frozenset((left.instance_id, sis.instance_id)))
                                    cannot_link.add(frozenset((right.instance_id, sis.instance_id)))
                                break

        parent_uf = {iid: iid for iid in sorted(multi_ids)}
        comp_members = {iid: {iid} for iid in sorted(multi_ids)}
        comp_fams = {iid: {inst_by_id[iid].atom_id} for iid in sorted(multi_ids)}
        comp_parent = {iid: (parent_label[iid][0] if iid in parent_label else None) for iid in sorted(multi_ids)}
        comp_ev = {iid: ({parent_label[iid][1]} if iid in parent_label else set()) for iid in sorted(multi_ids)}

        def find(node: str) -> str:
            while parent_uf[node] != node:
                parent_uf[node] = parent_uf[parent_uf[node]]
                node = parent_uf[node]
            return node

        for _, _, u, v, ev in sorted(cand_edges, key=lambda x: (x[0], x[1])):
            ru, rv = find(u), find(v)
            if ru == rv:
                comp_ev[ru].add(ev)
                continue
            if comp_parent[ru] is not None and comp_parent[rv] is not None and comp_parent[ru] != comp_parent[rv]:
                conflicts.append({"type": "copy_slot_parent_conflict", "genome": genome, "left_instance_id": u, "right_instance_id": v, "evidence": ev, "parents": sorted((comp_parent[ru], comp_parent[rv]))})
                continue
            if comp_fams[ru] & comp_fams[rv]:
                conflicts.append({"type": "copy_slot_family_collision", "genome": genome, "left_instance_id": u, "right_instance_id": v, "evidence": ev, "shared_atoms": sorted(comp_fams[ru] & comp_fams[rv])})
                continue
            if any(frozenset((a, b)) in cannot_link for a in comp_members[ru] for b in comp_members[rv]):
                conflicts.append({"type": "copy_slot_cannot_link_conflict", "genome": genome, "left_instance_id": u, "right_instance_id": v, "evidence": ev})
                continue
            root, other = sorted((ru, rv))
            parent_uf[other] = root
            comp_members[root].update(comp_members.pop(other))
            comp_fams[root].update(comp_fams.pop(other))
            if comp_parent[root] is None:
                comp_parent[root] = comp_parent[other]
            comp_parent.pop(other)
            comp_ev[root].update(comp_ev.pop(other))
            comp_ev[root].add(ev)
            edges_by_ev[ev] += 1

        for root in sorted(comp_members):
            members, fams, p_ref, evs = sorted(comp_members[root]), sorted(comp_fams[root]), comp_parent[root], tuple(sorted(comp_ev[root]))
            if p_ref is None and len(fams) < 2:
                ambiguous_total += len(members)
                continue
            chroms = sorted({inst_by_id[iid].chromosome for iid in members})
            if len(chroms) != 1:
                raise RuntimeError("copy slot escaped its chromosome")
            slot_id = _digest("CS", [genome, chroms[0], p_ref or "", members])
            phased_total += len(members)
            for iid in members:
                inst = inst_by_id[iid]
                inst.copy_slot_id, inst.copy_status, inst.copy_slot_evidence = slot_id, "phased", evs
            slot_records.append(
                {
                    "copy_slot_id": slot_id, "scope": "chromosome", "genome": genome, "chromosome": chroms[0],
                    "parent_genome": p_ref or "unknown", "n_instances": len(members), "n_families": len(fams),
                    "chromosomes": chroms, "evidence": list(evs), "instance_ids": members, "atom_ids": fams,
                }
            )

    slot_records.sort(key=lambda r: (r["genome"], -r["n_instances"], r["copy_slot_id"]))
    return {
        "policy": "copy_slot_graph_v2_chromosome_local",
        "single_copy_instances": single_total, "phased_instances": phased_total,
        "ambiguous_instances": ambiguous_total, "slots_count": len(slot_records),
        "edges_by_evidence": dict(sorted(edges_by_ev.items())),
        "conflicts_count": len(conflicts),
        "conflicts_by_type": dict(sorted(Counter(r["type"] for r in conflicts).items())),
        "slots": slot_records, "conflicts": conflicts,
    }


__all__ = ["phase_copy_slots"]
