#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Evaluate PANCAKE ancestral karyotype reconstructions on Ren et al. (2019) legumes.

Metrics cover four orthogonal axes (avoiding CAR-count-only evaluation):
1. Ancestral CAR counts & graph invariants across all 8 internal nodes (A1-A8).
2. Block & CAR purity (extant diploid chromosome purity, Table S1/S2 marker
   integrity & cross-clade ortholog co-assignment, and certified ancestral
   segment purity / ARI / homogeneity / completeness).
3. Signed & unsigned ancestral block adjacency recovery and model-side
   corroboration against parsimony-certified multi-branch Table S1 adjacencies
   at every internal node A1-A8.
4. Table S1 / S2 gene survival across pipeline stages and WGD / branch events.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import re
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

PAPER_CAR_COUNTS = {
    "A8": 9,
    "A7": 9,
    "A6": 9,
    "A5": 9,
    "A4": 10,
    "A3": 9,
    "A2": 9,
    "A1": 10,
}

SLOT_TO_GENOME = {
    "Pv": "Phaseolus_vulgaris",
    "Ad": "Arachis_duranensis",
    "Ai": "Arachis_ipaensis",
    "Cc": "Cajanus_cajan",
    "Ca": "Cicer_arietinum",
    "Lj": "Lotus_japonicus",
    "Mt": "Medicago_truncatula",
    "Vr": "Vigna_radiata",
    "Gm1": "Glycine_max",
    "Gm2": "Glycine_max",
    "Pp": "Prunus_persica",
}

DIPLOID_LEGUME_SLOTS = ("Pv", "Ad", "Ai", "Cc", "Ca", "Lj", "Mt", "Vr")
CLADE_OF_SLOT = {
    "Ad": "Dalbergieae",
    "Ai": "Dalbergieae",
    "Pv": "Phaseoleae",
    "Vr": "Phaseoleae",
    "Cc": "Phaseoleae",
    "Gm1": "Phaseoleae",
    "Gm2": "Phaseoleae",
    "Mt": "Hologalegina",
    "Ca": "Hologalegina",
    "Lj": "Hologalegina",
    "Pp": "Outgroup",
}


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def write_tsv(path: Path, fields: list[str], rows: list[dict]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def _adj_str(adj) -> str:
    return "~".join(f"{b}:{e}" for b, e in adj)


def build_bed_crosswalk(bed_dir: Path) -> dict[str, dict]:
    """Index BED genes per species for exact ID and genomic-interval crosswalk."""
    out: dict[str, dict] = {}
    for bed_path in sorted(bed_dir.glob("*.bed")):
        sp = bed_path.stem
        rows = read_tsv(bed_path)
        id_map: dict[str, str] = {}
        by_chr: dict[str, list[tuple[int, int, str, int]]] = defaultdict(list)
        gene_meta: dict[str, dict] = {}
        for r in rows:
            gid = r["gene_id"]
            st, en, order = int(r["start"]), int(r["end"]), int(r["order"])
            gene_meta[gid] = {"chr": r["chr"], "start": st, "end": en, "order": order, "strand": r["strand"]}
            id_map[gid] = gid
            stem = re.sub(r"\.\d+$", "", gid)
            id_map.setdefault(stem, gid)
            id_map.setdefault(gid.replace("_", "."), gid)
            id_map.setdefault(stem.replace("_", "."), gid)
            by_chr[r["chr"]].append((st, en, gid, order))
        out[sp] = {"id_map": id_map, "by_chr": by_chr, "meta": gene_meta}
    return out


def map_s1_gene(sp_idx: dict, raw_gid: str, chrom: str, st: int, en: int) -> str | None:
    id_map = sp_idx["id_map"]
    stem = re.sub(r"\.\d+$", "", raw_gid)
    for cand in (raw_gid, stem, raw_gid.replace("_", "."), stem.replace("_", ".")):
        if cand in id_map:
            return id_map[cand]
    best = None
    best_ov = 0
    for s, e, gid, _order in sp_idx["by_chr"].get(chrom, ()):
        ov = min(e, en) - max(s, st)
        if ov > best_ov:
            best_ov = ov
            best = gid
    return best


def load_table_s1_data(inputs_dir: Path, bed_idx: dict[str, dict]) -> tuple[list[dict], list[dict]]:
    markers = read_tsv(inputs_dir / "paper_table_s1_markers.tsv")
    genes = read_tsv(inputs_dir / "paper_table_s1_genes.tsv")
    mapped_genes = []
    for g in genes:
        rec = {"marker_id": g["marker_id"], "marker_index": int(g["marker_index"]), "slots": {}}
        for slot, sp in SLOT_TO_GENOME.items():
            gid = g[f"{slot}_gene_id"]
            if gid == "NA":
                continue
            chrom = g[f"{slot}_chr"]
            st, en = int(g[f"{slot}_start"]), int(g[f"{slot}_end"])
            bed_gid = map_s1_gene(bed_idx[sp], gid, chrom, st, en)
            rec["slots"][slot] = {
                "genome": sp,
                "chr": chrom,
                "raw_gene_id": gid,
                "bed_gene_id": bed_gid,
                "start": st,
                "end": en,
                "ori": g[f"{slot}_ori"],
            }
        mapped_genes.append(rec)
    return markers, mapped_genes


def build_s1_extant_marker_orders(markers: list[dict]) -> dict[str, dict[str, list[tuple[str, str]]]]:
    """Build exact Ren 2019 MLGO-rule (>=50% genes retained) signed marker orders per genome."""
    # genome -> chrom -> [(start_pos, marker_id, ori)]
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    for m in markers:
        mid = m["marker_id"]
        pv_n = max(1, int(m["Pv_n_genes"]))
        raw["Phaseolus_vulgaris"][m["Pv_chr"]].append((int(m["Pv_start"]), mid, "+"))
        for slot, sp in SLOT_TO_GENOME.items():
            if slot == "Pv":
                continue
            chrom = m[f"{slot}_chr"]
            if chrom == "NA":
                continue
            ng = int(m[f"{slot}_n_genes"])
            if ng / pv_n < 0.5:
                continue
            ori = m[f"{slot}_ori"]
            if ori not in {"+", "-"}:
                continue
            raw[sp][chrom].append((int(m[f"{slot}_start"]), mid, ori))

    orders: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for sp, chrs in raw.items():
        orders[sp] = {}
        for chrom, items in chrs.items():
            items.sort(key=lambda x: (x[0], x[1]))
            # Deduplicate same marker if Gm1 & Gm2 ever collided on same chr
            seq = [(mid, ori) for _, mid, ori in items]
            orders[sp][chrom] = seq
    return orders


def directed_adjacencies_from_marker_orders(
    orders: dict[str, dict[str, list[tuple[str, str]]]]
) -> dict[str, set[tuple[tuple[str, str], tuple[str, str]]]]:
    """Extract canonical signed marker-pair adjacencies per extant species."""
    by_sp: dict[str, set] = {}
    for sp, chrs in orders.items():
        adjs: set = set()
        for seq in chrs.values():
            for (m1, o1), (m2, o2) in zip(seq, seq[1:]):
                if m1 == m2:
                    continue
                e1 = (m1, "t" if o1 == "+" else "h")
                e2 = (m2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
        by_sp[sp] = adjs
    return by_sp


def certified_ancestral_marker_adjacencies(
    tree_root: TreeNode,
    sp_adjs: dict[str, set],
) -> dict[str, set]:
    """For each internal node N, return signed marker adjacencies present in >=2
    independent branches incident to N (left child clade, right child clade,
    and/or complement outgroup clade). Under Dollo/Fitch/2-break parsimony,
    any adjacency present on >=2 independent branches around N is ancestral at N.
    """
    all_leaves = {lf.name for lf in tree_root.iter_leaves()}
    certified: dict[str, set] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf() or node.name == "Root":
            continue
        branch_sets: list[set[str]] = [
            {lf.name for lf in ch.iter_leaves()} for ch in node.children
        ]
        node_leaves = set().union(*branch_sets)
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)

        adj_branch_count: Counter = Counter()
        for b_leaves in branch_sets:
            b_adjs = set()
            for lf in b_leaves:
                b_adjs |= sp_adjs.get(lf, set())
            for adj in b_adjs:
                adj_branch_count[adj] += 1
        raw_cert = {adj for adj, cnt in adj_branch_count.items() if cnt >= 2}
        # Remove endpoint conflicts caused by missing-marker shortcuts so every
        # certified reference adjacency is mutually consistent (degree 1 at both ends).
        end_deg: Counter = Counter()
        for e1, e2 in raw_cert:
            end_deg[e1] += 1
            end_deg[e2] += 1
        certified[node.name] = {
            (e1, e2) for e1, e2 in raw_cert if end_deg[e1] == 1 and end_deg[e2] == 1
        }
    return certified


def build_certified_components(certified_adjs: set) -> dict[str, str]:
    """Build non-branching connected components of certified signed marker adjacencies."""
    # Endpoint degree check: only include edges whose endpoints have degree 1
    end_deg: Counter = Counter()
    for e1, e2 in certified_adjs:
        end_deg[e1] += 1
        end_deg[e2] += 1
    clean_edges = [
        (e1, e2) for e1, e2 in certified_adjs if end_deg[e1] == 1 and end_deg[e2] == 1
    ]
    nbrs: dict[str, set[str]] = defaultdict(set)
    nodes: set[str] = set()
    for (m1, _), (m2, _) in clean_edges:
        nbrs[m1].add(m2)
        nbrs[m2].add(m1)
        nodes.add(m1)
        nodes.add(m2)
    comp_of: dict[str, str] = {}
    visited: set[str] = set()
    comps: list[list[str]] = []
    for m in sorted(nodes):
        if m in visited:
            continue
        stack = [m]
        comp = []
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.append(u)
            stack.extend(nbrs[u] - visited)
        comps.append(sorted(comp))
    comps.sort(key=lambda c: (-len(c), c[0]))
    for idx, comp in enumerate(comps, start=1):
        cid = f"SEG{idx:02d}"
        for m in comp:
            comp_of[m] = cid
    return comp_of


def load_model_occurrences(result, run_dir: Path) -> tuple[dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    atom_to_block = {
        atom_id: rec["msu_id"]
        for rec in result.msus
        for atom_id in rec["atom_ids"]
    }
    atom_rank = {
        rec["msu_id"]: {atom_id: rank for rank, atom_id in enumerate(rec["atom_ids"])}
        for rec in result.msus
    }
    occ: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in read_tsv(run_dir / "atoms.tsv"):
        bid = atom_to_block.get(row["atom_id"], "unknown")
        for g_pair in json.loads(row["genes"]):
            occ[(g_pair[0], g_pair[1])].append({
                "atom_id": row["atom_id"],
                "block_id": bid,
                "orientation": row["orientation"],
            })
    return occ, atom_rank


def adjusted_rand_index(labels_true: list[str], labels_pred: list[str]) -> float:
    n = len(labels_true)
    if n < 2:
        return 0.0
    comb2 = lambda k: k * (k - 1) / 2.0
    nij: Counter = Counter(zip(labels_true, labels_pred))
    ai = Counter(labels_true)
    bj = Counter(labels_pred)
    sum_nij = sum(comb2(v) for v in nij.values())
    sum_ai = sum(comb2(v) for v in ai.values())
    sum_bj = sum(comb2(v) for v in bj.values())
    total = comb2(n)
    if total == 0:
        return 0.0
    expected = (sum_ai * sum_bj) / total
    max_idx = 0.5 * (sum_ai + sum_bj)
    denom = max_idx - expected
    return round((sum_nij - expected) / denom, 6) if denom != 0 else 0.0


def homogeneity_completeness(labels_true: list[str], labels_pred: list[str]) -> tuple[float, float]:
    n = len(labels_true)
    if n == 0:
        return 0.0, 0.0
    c_true = Counter(labels_true)
    c_pred = Counter(labels_pred)
    c_joint = Counter(zip(labels_true, labels_pred))
    h_true = -sum((v / n) * math.log(v / n) for v in c_true.values())
    h_pred = -sum((v / n) * math.log(v / n) for v in c_pred.values())
    mi = sum(
        (v / n) * math.log((v * n) / (c_true[t] * c_pred[p]))
        for (t, p), v in c_joint.items()
    )
    hom = mi / h_true if h_true > 0 else 1.0
    comp = mi / h_pred if h_pred > 0 else 1.0
    return round(hom, 6), round(comp, 6)


def compute_node_metrics(
    node_id: str,
    result,
    markers: list[dict],
    mapped_genes: list[dict],
    occ: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs_node: set,
    all_extant_adjs_by_sp: dict[str, set],
) -> tuple[dict, list[dict], list[dict], list[dict]]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}
    block_to_ori_in_car: dict[str, str] = {}
    for ch in node.chromosomes:
        orientations = getattr(ch, "msu_orientations", None) or []
        for b, o in zip(ch.msu_order, orientations):
            block_to_ori_in_car[b] = o

    # Graph invariant check: edges implied by state.oriented_chromosomes vs state.directed_adjacencies
    is_directed = bool(getattr(state, "directed_adjacencies", None)) or bool(
        getattr(state, "oriented_chromosomes", None)
    )
    car_edges = set()
    if is_directed:
        for och in state.oriented_chromosomes:
            for (b1, o1), (b2, o2) in zip(och, och[1:]):
                e1 = (b1, "t" if o1 == "+" else "h")
                e2 = (b2, "h" if o2 == "+" else "t")
                car_edges.add(canonical_directed_adjacency(e1, e2))
        accepted_edges = set(state.directed_adjacencies)
        proposed_edges = set(getattr(state, "proposed_directed_adjacencies", accepted_edges))
        conflicts = list(getattr(state, "adjacency_conflicts", ()))
        car_edge_mismatch = len(car_edges ^ accepted_edges)
    else:
        accepted_edges = set()
        proposed_edges = set()
        conflicts = []
        car_edge_mismatch = -1

    # Map each Table S1 marker to PANCAKE block(s) & orientation using diploid legume genes
    marker_block_votes: dict[str, Counter] = defaultdict(Counter)
    marker_car_votes: dict[str, Counter] = defaultdict(Counter)
    marker_ori_votes: dict[str, Counter] = defaultdict(Counter)  # (marker, block) -> Counter(+/-)
    block_sp_chr_votes: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    car_sp_chr_votes: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))

    # For within-block rank ordering of markers
    marker_atom_ranks: dict[tuple[str, str], list[int]] = defaultdict(list)

    # Also track per-marker gene-level cross-clade pairs
    cross_clade_pairs_total = 0
    cross_clade_same_block = 0
    cross_clade_same_car = 0
    same_marker_gene_blocks: dict[str, list[tuple[str, str, str]]] = defaultdict(list)  # mid -> [(clade, block, car)]

    marker_by_id = {m["marker_id"]: m for m in markers}
    for g in mapped_genes:
        mid = g["marker_id"]
        m_row = marker_by_id[mid]
        for slot in DIPLOID_LEGUME_SLOTS:
            srec = g["slots"].get(slot)
            if not srec or not srec["bed_gene_id"]:
                continue
            sp = srec["genome"]
            key = (sp, srec["bed_gene_id"])
            obs_occs = [o for o in occ.get(key, ()) if o["block_id"] in node_blocks]
            obs_blocks = {o["block_id"] for o in obs_occs}
            if len(obs_blocks) != 1:
                continue
            bid = next(iter(obs_blocks))
            cid = block_to_car[bid]
            marker_block_votes[mid][bid] += 1
            marker_car_votes[mid][cid] += 1
            block_sp_chr_votes[bid][slot][srec["chr"]] += 1
            car_sp_chr_votes[cid][slot][srec["chr"]] += 1
            same_marker_gene_blocks[mid].append((CLADE_OF_SLOT[slot], bid, cid))

            # Track atom ranks for marker relative ordering within block
            ranks = {atom_rank[bid][o["atom_id"]] for o in obs_occs if o["atom_id"] in atom_rank.get(bid, {})}
            if len(ranks) == 1:
                marker_atom_ranks[(mid, bid)].append(next(iter(ranks)))

    # Cross-clade ortholog co-assignment within Table S1 markers
    car_gene_counts: Counter = Counter()
    for mid, items in same_marker_gene_blocks.items():
        for _cl, _b, c in items:
            car_gene_counts[c] += 1
        # Deduplicate per clade? Or all cross-clade gene pairs inside this marker row
        by_clade: dict[str, list[tuple[str, str]]] = defaultdict(list)
        for cl, b, c in items:
            by_clade[cl].append((b, c))
        clades = sorted(by_clade)
        for c1, c2 in itertools.combinations(clades, 2):
            for b1, car1 in by_clade[c1]:
                for b2, car2 in by_clade[c2]:
                    cross_clade_pairs_total += 1
                    if b1 == b2:
                        cross_clade_same_block += 1
                    if car1 == car2:
                        cross_clade_same_car += 1

    tot_car_genes = sum(car_gene_counts.values())
    random_same_car_baseline = (
        sum((v / tot_car_genes) ** 2 for v in car_gene_counts.values())
        if tot_car_genes > 0
        else 0.0
    )

    # Assign each marker its dominant block (require purity >= 0.75 & >=2 gene hits)
    marker_dom_block: dict[str, str] = {}
    marker_dom_car: dict[str, str] = {}
    marker_block_purities: list[float] = []
    marker_car_purities: list[float] = []
    n_markers_single_block = 0
    n_markers_single_car = 0
    n_markers_evaluable = 0
    for mid, bvotes in marker_block_votes.items():
        tot = sum(bvotes.values())
        if tot < 2:
            continue
        n_markers_evaluable += 1
        dom_b, dom_bc = bvotes.most_common(1)[0]
        bp = dom_bc / tot
        marker_block_purities.append(bp)
        if len(bvotes) == 1:
            n_markers_single_block += 1
        if bp >= 0.75:
            marker_dom_block[mid] = dom_b

        cvotes = marker_car_votes[mid]
        dom_c, dom_cc = cvotes.most_common(1)[0]
        cp = dom_cc / sum(cvotes.values())
        marker_car_purities.append(cp)
        if len(cvotes) == 1:
            n_markers_single_car += 1
        if cp >= 0.75:
            marker_dom_car[mid] = dom_c

    # Infer block orientation relative to each Table S1 marker using leaf block orientation
    # from result.nodes[leaf] or atom_rank correlation along Pv / diploid chromosomes!
    # We compute correlation between marker_atom_ranks[(mid, bid)] and Pv genomic position
    # (and across all diploid legumes accounting for marker orientation in Table S1).
    block_ref_ori: dict[str, str] = {}
    # For each block, collect (signed_rank_in_species_order, atom_rank_in_block) across Table S1 markers
    # Even cleaner: for each species chromosome in leaf_orders, or directly from Table S1 marker order!
    # Wait: Table S1 defines marker orientation '+' as Pv chromosome order!
    # So within a block `bid`, if markers on the same Pv chromosome (with Pv_ori='+') increase in atom_rank
    # as Pv_start increases, then `bid` runs '+' relative to those markers' '+' direction!
    # Better yet, check per-(block, marker) orientation by using all diploid species where the block appears!
    # Physical chromosome-coordinate orientation of each block on each extant chromosome
    # (NEVER use canonicalized lstate.oriented_chromosomes, which flips paths arbitrarily).
    leaf_chr_block_ori: dict[tuple[str, str, str], str] = {}
    for gname in set(SLOT_TO_GENOME.values()):
        lnode = result.nodes.get(gname)
        if lnode is None:
            continue
        for ch in lnode.chromosomes:
            ori_w: dict[str, Counter] = defaultdict(Counter)
            for blk in ch.blocks:
                if blk.status == "present" and blk.orientation in {"+", "-"}:
                    ori_w[blk.msu_id][blk.orientation] += max(1, blk.n_columns)
            for bid, cw in ori_w.items():
                top, cnt = cw.most_common(1)[0]
                if cnt > sum(cw.values()) / 2:
                    leaf_chr_block_ori[(gname, ch.chr_id, bid)] = top

    # For each marker mapped to block `bid`, determine the relative sign between
    # Table S1 marker's '+' polarity and PANCAKE block `bid`'s '+' polarity:
    # In any diploid species s on chromosome c where marker m has Table S1 orientation o_s
    # and block bid has physical orientation b_o on (s, c), rel = '+' if o_s == b_o else '-'.
    marker_rel_ori_in_block: dict[str, str] = {}
    for mid, bid in marker_dom_block.items():
        m_row = marker_by_id[mid]
        votes = Counter()
        for slot in DIPLOID_LEGUME_SLOTS:
            sp = SLOT_TO_GENOME[slot]
            chrom = m_row[f"{slot}_chr"]
            m_ori = m_row[f"{slot}_ori"]
            if chrom == "NA" or m_ori not in {"+", "-"}:
                continue
            b_ori = leaf_chr_block_ori.get((sp, chrom, bid))
            if b_ori not in {"+", "-"}:
                continue
            rel = "+" if m_ori == b_ori else "-"
            votes[rel] += 1
        if votes:
            top, cnt = votes.most_common(1)[0]
            if cnt > sum(votes.values()) / 2:
                marker_rel_ori_in_block[mid] = top

    # Project certified ancestral marker adjacencies at node_id onto PANCAKE blocks!
    ref_signed_inter: dict[tuple, list[str]] = defaultdict(list)
    ref_unsigned_inter: dict[frozenset, list[str]] = defaultdict(list)
    n_cert_both_mapped = 0
    n_cert_same_block = 0
    n_cert_same_block_ori_ok = 0
    n_cert_same_block_ori_conflict = 0
    n_cert_inter_block_total = 0
    n_cert_inter_signed_unknown = 0
    n_cert_same_car = 0

    for (m1, e1), (m2, e2) in sorted(certified_adjs_node):
        b1 = marker_dom_block.get(m1)
        b2 = marker_dom_block.get(m2)
        if not b1 or not b2:
            continue
        n_cert_both_mapped += 1
        if block_to_car[b1] == block_to_car[b2]:
            n_cert_same_car += 1
        if b1 == b2:
            n_cert_same_block += 1
            r1 = marker_rel_ori_in_block.get(m1)
            r2 = marker_rel_ori_in_block.get(m2)
            ranks1 = marker_atom_ranks.get((m1, b1), [])
            ranks2 = marker_atom_ranks.get((m2, b1), [])
            if r1 and r2 and ranks1 and ranks2:
                # In block's '+' frame: m1 exits through e1 (flipped if r1=='-'), m2 enters through e2 (flipped if r2=='-')
                eff_e1 = e1 if r1 == "+" else ("h" if e1 == "t" else "t")
                eff_e2 = e2 if r2 == "+" else ("h" if e2 == "t" else "t")
                med1 = statistics.median(ranks1)
                med2 = statistics.median(ranks2)
                if eff_e1 == "t" and eff_e2 == "h" and med1 <= med2:
                    n_cert_same_block_ori_ok += 1
                elif eff_e1 == "h" and eff_e2 == "t" and med1 >= med2:
                    n_cert_same_block_ori_ok += 1
                elif med1 == med2 and eff_e1 != eff_e2:
                    n_cert_same_block_ori_ok += 1
                else:
                    n_cert_same_block_ori_conflict += 1
            continue

        n_cert_inter_block_total += 1
        pair_label = f"{m1}:{e1}~{m2}:{e2}"
        ref_unsigned_inter[frozenset((b1, b2))].append(pair_label)
        r1 = marker_rel_ori_in_block.get(m1)
        r2 = marker_rel_ori_in_block.get(m2)
        if not r1 or not r2:
            n_cert_inter_signed_unknown += 1
            continue
        be1 = (b1, e1 if r1 == "+" else ("h" if e1 == "t" else "t"))
        be2 = (b2, e2 if r2 == "+" else ("h" if e2 == "t" else "t"))
        s_adj = canonical_directed_adjacency(be1, be2)
        ref_signed_inter[s_adj].append(pair_label)

    # Also build ANY-extant-species Table S1 inter-block adjacency lookup for auditing model_only edges
    extant_signed_by_blockpair: dict[tuple, set[str]] = defaultdict(set)
    extant_unsigned_by_blockpair: dict[frozenset, set[str]] = defaultdict(set)
    for sp, sadjs in all_extant_adjs_by_sp.items():
        for (m1, e1), (m2, e2) in sadjs:
            b1 = marker_dom_block.get(m1)
            b2 = marker_dom_block.get(m2)
            if not b1 or not b2 or b1 == b2:
                continue
            extant_unsigned_by_blockpair[frozenset((b1, b2))].add(sp)
            r1 = marker_rel_ori_in_block.get(m1)
            r2 = marker_rel_ori_in_block.get(m2)
            if r1 and r2:
                be1 = (b1, e1 if r1 == "+" else ("h" if e1 == "t" else "t"))
                be2 = (b2, e2 if r2 == "+" else ("h" if e2 == "t" else "t"))
                extant_signed_by_blockpair[canonical_directed_adjacency(be1, be2)].add(sp)

    # Model edges between S1-annotated blocks
    s1_observed_blocks = set(marker_dom_block.values())
    if is_directed:
        model_signed = {
            adj for adj in accepted_edges
            if adj[0][0] in s1_observed_blocks and adj[1][0] in s1_observed_blocks
        }
        model_unsigned = {frozenset((a[0][0], a[1][0])) for a in model_signed}
    else:
        # Undirected legacy CAR edges
        model_signed = set()
        model_unsigned = set()
        for ch in node.chromosomes:
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
                if b1 in s1_observed_blocks and b2 in s1_observed_blocks:
                    model_unsigned.add(frozenset((b1, b2)))

    signed_shared = set(ref_signed_inter) & model_signed
    signed_ref_only = set(ref_signed_inter) - model_signed
    signed_model_only = model_signed - set(ref_signed_inter)

    unsigned_shared = set(ref_unsigned_inter) & model_unsigned
    unsigned_ref_only = set(ref_unsigned_inter) - model_unsigned
    unsigned_model_only = model_unsigned - set(ref_unsigned_inter)

    # Classify model-only signed edges
    model_only_cls = Counter()
    adj_rows = []
    for adj in sorted(ref_signed_inter):
        in_m = adj in model_signed
        adj_rows.append({
            "node_id": node_id,
            "mode": "signed",
            "adjacency": _adj_str(adj),
            "in_certified_s1": True,
            "in_model": in_m,
            "status": "shared" if in_m else "reference_only",
            "s1_markers": ";".join(ref_signed_inter[adj][:5]),
            "extant_s1_species": ",".join(sorted(extant_signed_by_blockpair.get(adj, ()))),
        })
    for adj in sorted(signed_model_only):
        upair = frozenset((adj[0][0], adj[1][0]))
        sp_signed = extant_signed_by_blockpair.get(adj, set())
        sp_unsigned = extant_unsigned_by_blockpair.get(upair, set())
        if upair in ref_unsigned_inter:
            cls = "orientation_mismatch_vs_certified"
        elif sp_signed:
            cls = "extant_s1_signed_single_branch"
        elif sp_unsigned:
            cls = "extant_s1_orientation_mismatch"
        else:
            cls = "unobserved_in_s1_adjacent"
        model_only_cls[cls] += 1
        adj_rows.append({
            "node_id": node_id,
            "mode": "signed",
            "adjacency": _adj_str(adj),
            "in_certified_s1": False,
            "in_model": True,
            "status": cls,
            "s1_markers": "",
            "extant_s1_species": ",".join(sorted(sp_signed or sp_unsigned)),
        })

    # Per-macroblock extant diploid chromosome purity
    block_rows = []
    weighted_purity_num = 0
    weighted_purity_den = 0
    block_mean_purities = []
    n_pure_blocks_100 = 0
    n_pure_blocks_95 = 0
    n_chimeric_blocks_lt80 = 0
    for bid in sorted(node_blocks):
        sp_purities = {}
        sp_dom = {}
        tot_genes_b = 0
        for slot in DIPLOID_LEGUME_SLOTS:
            cv = block_sp_chr_votes[bid].get(slot)
            if not cv:
                continue
            t = sum(cv.values())
            dom_c, dom_n = cv.most_common(1)[0]
            sp_purities[slot] = dom_n / t
            sp_dom[slot] = f"{dom_c}({dom_n}/{t})"
            weighted_purity_num += dom_n
            weighted_purity_den += t
            tot_genes_b += t
        if sp_purities:
            mean_p = sum(sp_purities.values()) / len(sp_purities)
            min_p = min(sp_purities.values())
            block_mean_purities.append(mean_p)
            if min_p == 1.0:
                n_pure_blocks_100 += 1
            if min_p >= 0.95:
                n_pure_blocks_95 += 1
            if min_p < 0.80:
                n_chimeric_blocks_lt80 += 1
        else:
            mean_p = None
            min_p = None
        block_rows.append({
            "node_id": node_id,
            "block_id": bid,
            "car_id": block_to_car[bid],
            "n_s1_gene_hits": tot_genes_b,
            "n_diploid_species_hit": len(sp_purities),
            "mean_species_chr_purity": round(mean_p, 6) if mean_p is not None else "unknown",
            "min_species_chr_purity": round(min_p, 6) if min_p is not None else "unknown",
            "species_chr_breakdown": json.dumps(sp_dom, sort_keys=True),
        })

    # Certified ancestral segments at node_id -> CAR purity, ARI, Homogeneity, Completeness
    cert_comp_of = build_certified_components(certified_adjs_node)
    true_seg_labels = []
    pred_car_labels = []
    car_seg_votes: dict[str, Counter] = defaultdict(Counter)
    for mid, cid in marker_dom_car.items():
        seg = cert_comp_of.get(mid)
        if seg is None:
            continue
        true_seg_labels.append(seg)
        pred_car_labels.append(cid)
        car_seg_votes[cid][seg] += 1

    ari = adjusted_rand_index(true_seg_labels, pred_car_labels)
    hom, comp = homogeneity_completeness(true_seg_labels, pred_car_labels)
    # Segment integrity: fraction of certified segments placed in 1 CAR (weighted by markers)
    seg_car_votes: dict[str, Counter] = defaultdict(Counter)
    for seg, cid in zip(true_seg_labels, pred_car_labels):
        seg_car_votes[seg][cid] += 1
    seg_purity_num = sum(cv.most_common(1)[0][1] for cv in seg_car_votes.values())
    seg_purity_den = sum(sum(cv.values()) for cv in seg_car_votes.values())
    cert_seg_cohesion = round(seg_purity_num / seg_purity_den, 6) if seg_purity_den else "unknown"

    car_rows = []
    for idx, ch in enumerate(node.chromosomes, start=1):
        cid = ch.chr_id
        # Dominant extant chr summary for Pv, Ad, Mt, Lj
        extant_summary = {}
        for slot in ("Pv", "Ad", "Ai", "Mt", "Ca", "Lj", "Cc", "Vr"):
            cv = car_sp_chr_votes[cid].get(slot)
            if cv:
                extant_summary[slot] = dict(cv.most_common(4))
        sv = car_seg_votes.get(cid, Counter())
        s_tot = sum(sv.values())
        dom_seg, dom_sc = sv.most_common(1)[0] if sv else ("unknown", 0)
        car_rows.append({
            "node_id": node_id,
            "car_index": idx,
            "car_id": cid,
            "n_blocks": len(ch.msu_order),
            "total_span": ch.total_span,
            "block_ids": ",".join(ch.msu_order),
            "n_cert_markers": s_tot,
            "dominant_cert_segment": dom_seg,
            "cert_segment_purity": round(dom_sc / s_tot, 6) if s_tot else "unknown",
            "cert_segments": json.dumps(dict(sorted(sv.items()))),
            "extant_s1_chr_distribution": json.dumps(extant_summary, sort_keys=True),
        })

    n_main = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_single = sum(1 for ch in node.chromosomes if len(ch.msu_order) == 1)

    summary = {
        "node_id": node_id,
        "paper_n_chr": PAPER_CAR_COUNTS.get(node_id, "unknown"),
        "n_car": len(node.chromosomes),
        "n_main_car": n_main,
        "n_singleton_car": n_single,
        "n_blocks_placed": len(node_blocks),
        "n_proposed_adjacencies": len(proposed_edges),
        "n_accepted_adjacencies": len(accepted_edges),
        "n_adjacency_conflicts": len(conflicts),
        "n_ambiguous": node.n_ambiguous,
        "car_edge_mismatch": car_edge_mismatch,
        "purity": {
            "weighted_block_diploid_chr_purity": round(weighted_purity_num / weighted_purity_den, 6)
            if weighted_purity_den
            else "unknown",
            "mean_block_diploid_chr_purity": round(sum(block_mean_purities) / len(block_mean_purities), 6)
            if block_mean_purities
            else "unknown",
            "n_blocks_evaluable": len(block_mean_purities),
            "n_blocks_all_species_100pct_pure": n_pure_blocks_100,
            "n_blocks_all_species_ge95pct_pure": n_pure_blocks_95,
            "n_blocks_any_species_lt80pct_chimeric": n_chimeric_blocks_lt80,
            "s1_markers_evaluable": n_markers_evaluable,
            "s1_marker_single_block_rate": round(n_markers_single_block / max(1, n_markers_evaluable), 6),
            "s1_marker_single_car_rate": round(n_markers_single_car / max(1, n_markers_evaluable), 6),
            "s1_marker_mean_block_purity": round(sum(marker_block_purities) / max(1, len(marker_block_purities)), 6),
            "s1_marker_mean_car_purity": round(sum(marker_car_purities) / max(1, len(marker_car_purities)), 6),
            "cross_clade_ortholog_pairs": cross_clade_pairs_total,
            "cross_clade_same_block_rate": round(cross_clade_same_block / max(1, cross_clade_pairs_total), 6),
            "cross_clade_same_car_rate": round(cross_clade_same_car / max(1, cross_clade_pairs_total), 6),
            "random_same_car_baseline": round(random_same_car_baseline, 6),
            "certified_segments_evaluated_markers": len(true_seg_labels),
            "certified_segment_cohesion_in_car": cert_seg_cohesion,
            "certified_segment_ari": ari,
            "certified_segment_homogeneity": hom,
            "certified_segment_completeness": comp,
        },
        "adjacency": {
            "n_certified_s1_marker_adjs": len(certified_adjs_node),
            "n_certified_both_mapped": n_cert_both_mapped,
            "n_certified_same_car": n_cert_same_car,
            "certified_same_car_rate": round(n_cert_same_car / max(1, n_cert_both_mapped), 6),
            "n_certified_within_same_block": n_cert_same_block,
            "n_within_block_ori_ok": n_cert_same_block_ori_ok,
            "n_within_block_ori_conflict": n_cert_same_block_ori_conflict,
            "n_certified_inter_block_marker_pairs": n_cert_inter_block_total,
            "n_signed_reference_inter": len(ref_signed_inter),
            "n_signed_model_comparable": len(model_signed),
            "n_signed_shared": len(signed_shared),
            "n_signed_reference_only": len(signed_ref_only),
            "n_signed_model_only": len(signed_model_only),
            "signed_recall": round(len(signed_shared) / len(ref_signed_inter), 6)
            if ref_signed_inter
            else "unknown",
            "signed_precision_vs_certified": round(len(signed_shared) / len(model_signed), 6)
            if model_signed
            else "unknown",
            "n_unsigned_reference_inter": len(ref_unsigned_inter),
            "n_unsigned_model_comparable": len(model_unsigned),
            "n_unsigned_shared": len(unsigned_shared),
            "n_unsigned_reference_only": len(unsigned_ref_only),
            "n_unsigned_model_only": len(unsigned_model_only),
            "unsigned_recall": round(len(unsigned_shared) / len(ref_unsigned_inter), 6)
            if ref_unsigned_inter
            else "unknown",
            "model_only_signed_breakdown": dict(sorted(model_only_cls.items())),
        },
    }
    return summary, block_rows, car_rows, adj_rows


def evaluate_gene_stage_survival(
    mapped_genes: list[dict],
    run_dir: Path,
    occ: dict[tuple[str, str], list[dict]],
    a8_blocks: set[str],
) -> dict:
    """Track Table S1 gene retention across raw_coll -> columns -> overlay -> atom -> macroblock -> A8."""
    target_keys = {
        (srec["genome"], srec["bed_gene_id"])
        for g in mapped_genes
        for srec in g["slots"].values()
        if srec.get("bed_gene_id")
    }
    col_keys: set[tuple[str, str]] = set()
    col_path = run_dir / "columns.tsv"
    if col_path.is_file():
        with col_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                for gp in json.loads(row["seed_genes"]):
                    k = (gp[0], gp[1])
                    if k in target_keys:
                        col_keys.add(k)

    overlay_keys: set[tuple[str, str]] = set()
    ov_path = run_dir / "overlays.tsv"
    if ov_path.is_file():
        with ov_path.open(encoding="utf-8", newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                for gp in json.loads(row["genes"]):
                    k = (gp[0], gp[1])
                    if k in target_keys:
                        overlay_keys.add(k)

    stage_counts = Counter()
    by_species = defaultdict(Counter)
    for g in mapped_genes:
        for slot, srec in g["slots"].items():
            sp = srec["genome"]
            bgid = srec["bed_gene_id"]
            if bgid is None:
                st = "unmapped_bed"
            else:
                k = (sp, bgid)
                obs = occ.get(k, ())
                blocks = {o["block_id"] for o in obs if o["block_id"] != "unknown"}
                if blocks & a8_blocks:
                    st = "placed_in_A8"
                elif blocks:
                    st = "macroblock_not_in_A8"
                elif obs:
                    st = "atom_excluded"
                elif k in overlay_keys:
                    st = "overlay_only"
                elif k in col_keys:
                    st = "column_only"
                else:
                    st = "pre_column_or_filtered"
            stage_counts[st] += 1
            by_species[slot][st] += 1
    total = sum(stage_counts.values())
    return {
        "total_s1_gene_entries": total,
        "stage_counts": dict(sorted(stage_counts.items())),
        "macroblock_retention_rate": round(
            (stage_counts["placed_in_A8"] + stage_counts["macroblock_not_in_A8"]) / max(1, total), 6
        ),
        "a8_placed_rate": round(stage_counts["placed_in_A8"] / max(1, total), 6),
        "by_slot": {s: dict(sorted(c.items())) for s, c in sorted(by_species.items())},
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--bed-dir", type=Path, required=True)
    parser.add_argument("--coll-dir", type=Path, default=None)
    parser.add_argument("--tree", type=Path, default=BENCH / "inputs/tree.nwk")
    parser.add_argument("--ploidy", type=Path, default=BENCH / "inputs/ploidy.tsv")
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--outgroup-recovery", action="store_true", default=False)
    parser.add_argument(
        "--satellite-interleaving-filter",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="enable the experimental A-B-A satellite abstraction (frozen Ren protocol: off)",
    )
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    tree_newick = args.tree.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
    cfg = KaryotypeConfig(
        min_block_columns=args.min_block_columns,
        clsb_merge=args.clsb,
        outgroup_recovery=args.outgroup_recovery,
        satellite_interleaving_filter=args.satellite_interleaving_filter,
    )

    if args.route == "contiguous":
        result = reconstruct_contiguous_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy if args.ploidy.is_file() else None,
            config=cfg,
            spanning_coll_dir=args.coll_dir if (args.spanning and args.coll_dir) else None,
        )
    else:
        result = reconstruct_legacy_msu_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=args.ploidy if args.ploidy.is_file() else None,
            min_msu_columns=args.min_block_columns,
        )

    bed_idx = build_bed_crosswalk(args.bed_dir)
    markers, mapped_genes = load_table_s1_data(BENCH / "inputs", bed_idx)
    s1_orders = build_s1_extant_marker_orders(markers)
    sp_adjs = directed_adjacencies_from_marker_orders(s1_orders)
    cert_adjs = certified_ancestral_marker_adjacencies(tree_root, sp_adjs)
    occ, atom_rank = load_model_occurrences(result, args.run_dir)

    node_summaries = {}
    all_block_rows = []
    all_car_rows = []
    all_adj_rows = []
    for nid in ("A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1"):
        if nid not in result.nodes:
            continue
        nsum, brows, crows, arows = compute_node_metrics(
            nid, result, markers, mapped_genes, occ, atom_rank,
            cert_adjs.get(nid, set()), sp_adjs,
        )
        node_summaries[nid] = nsum
        all_block_rows.extend(brows)
        all_car_rows.extend(crows)
        all_adj_rows.extend(arows)

    a8_blocks = {b for ch in result.nodes["A8"].chromosomes for b in ch.msu_order}
    survival = evaluate_gene_stage_survival(mapped_genes, args.run_dir, occ, a8_blocks)

    # Branch events summary
    branch_events = []
    for br in result.branches:
        ev_counts = Counter(
            e.get("kind", e.get("event_type", e.get("type", "unknown")))
            if isinstance(e, dict)
            else getattr(e, "kind", "unknown")
            for e in br.events
        )
        branch_events.append({
            "parent": br.parent,
            "child": br.child,
            "n_events": len(br.events),
            "n_fusions": br.n_fusions,
            "n_fissions": br.n_fissions,
            "n_family_losses": br.n_family_losses,
            "has_wgd": br.has_wgd,
            "wgd_detail": br.wgd_detail,
            "event_counts": dict(sorted(ev_counts.items())),
        })

    # Leaf CAR counts check
    leaf_cars = {
        lf.name: len(result.nodes[lf.name].chromosomes)
        for lf in tree_root.iter_leaves()
        if lf.name in result.nodes
    }

    contig_meta = result.meta.get("contiguous", result.meta)
    span_meta = result.meta.get("spanning_arbitration", {})
    payload = {
        "config": {
            "run_dir": str(args.run_dir),
            "route": args.route,
            "clsb": args.clsb,
            "spanning": args.spanning,
            "min_block_columns": args.min_block_columns,
            "outgroup_recovery": args.outgroup_recovery,
            "satellite_interleaving_filter": args.satellite_interleaving_filter,
        },
        "model_overview": {
            "n_macroblocks": len(result.msus),
            "ref_genomes": result.meta.get("ref_genomes", []),
            "basal_outgroups": contig_meta.get("basal_outgroups", []),
            "spanning_status": span_meta.get("status", "unknown"),
            "n_spanning_corroborated_pairs": len(span_meta.get("corroborated_pairs", [])),
            "leaf_n_car": leaf_cars,
        },
        "nodes": node_summaries,
        "table_s1_survival": survival,
        "branches": branch_events,
    }

    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")

    stem = args.out.with_suffix("")
    if all_block_rows:
        write_tsv(Path(f"{stem}_block_purity.tsv"), list(all_block_rows[0].keys()), all_block_rows)
    if all_car_rows:
        write_tsv(Path(f"{stem}_car_composition.tsv"), list(all_car_rows[0].keys()), all_car_rows)
    if all_adj_rows:
        write_tsv(Path(f"{stem}_adjacencies.tsv"), list(all_adj_rows[0].keys()), all_adj_rows)

    # Concise stdout summary
    a8 = node_summaries["A8"]
    print(f"=== {args.out.name} ({args.route}, clsb={args.clsb}, span={args.spanning}, m={args.min_block_columns}) ===")
    print(f"Macroblocks: {len(result.msus)} | Ref genomes: {len(result.meta.get('ref_genomes', []))}")
    print("Node CARs (PANCAKE vs Paper):")
    for nid in ("A8", "A7", "A6", "A5", "A4", "A3", "A2", "A1"):
        ns = node_summaries[nid]
        p = ns["purity"]
        a = ns["adjacency"]
        print(
            f"  {nid}: CAR={ns['n_car']:2d} (main={ns['n_main_car']:2d}+{ns['n_singleton_car']:2d}, paper={ns['paper_n_chr']:2d}) | "
            f"blk_purity={p['weighted_block_diploid_chr_purity']} | "
            f"s1_xclade_CAR={p['cross_clade_same_car_rate']} | "
            f"adj_signed={a['n_signed_shared']}/{a['n_signed_reference_inter']} ({a['signed_recall']}) | "
            f"adj_unsigned={a['n_unsigned_shared']}/{a['n_unsigned_reference_inter']} ({a['unsigned_recall']}) | "
            f"amb={ns['n_ambiguous']} conf={ns['n_adjacency_conflicts']}"
        )
    print(
        f"A8 Table S1 survival: macroblock={survival['macroblock_retention_rate']*100:.1f}%, "
        f"placed_in_A8={survival['a8_placed_rate']*100:.1f}%, "
        f"cert_seg_ARI={a8['purity']['certified_segment_ari']}, "
        f"cohesion={a8['purity']['certified_segment_cohesion_in_car']}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
