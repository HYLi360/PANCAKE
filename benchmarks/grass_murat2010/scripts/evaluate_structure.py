#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Multi-dimensional structural and evolutionary evaluator for PANCAKE on the
Murat et al. (2010) Ancestral Grass Karyotype benchmark (4-grass primary +
5-genome Poales outgroup control).

Evaluates 4 orthogonal axes (never CAR count alone):
1. Ancestral CAR counts & directed-graph invariants (`car_edge_mismatch == 0`)
   across AGK12, BOP, Panicoideae (and Poales in the 5-genome control).
2. Macroblock & CAR purity across diploid grasses (Os/Bd/Sb), maize homoeolog-pair
   purity, 3-subfamily cross-clade ortholog co-assignment, and AGK12 (n=12) /
   Panicoideae (n=10) ARI, Homogeneity, Completeness, and Cohesion.
3. Parsimony-certified signed & unsigned inter-block adjacency recall/precision
   and within-block order/orientation fidelity against independent 3-subfamily
   RBH conserved markers, plus explicit NCF junction separation vs fusion audits.
4. Evolutionary fidelity: all 9 Murat diploid NCFs (Bd01-Bd04, Sb01-Sb02)
   architecture & breakpoint audit, maize WGD double-conserved synteny (DCS)
   homoeolog recovery, and PANCAKE branch trajectory events.
"""

from __future__ import annotations

import argparse
import csv
import itertools
import json
import math
import os
import statistics
import sys
from collections import Counter, defaultdict
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
BENCH = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))
for _sp in sorted((REPO / ".venv" / "lib").glob("python*/site-packages")):
    if str(_sp) not in sys.path:
        sys.path.insert(0, str(_sp))

from pancake.ancestral import (  # noqa: E402
    KaryotypeConfig,
    canonical_directed_adjacency,
    reconstruct_contiguous_karyotypes,
)
from pancake.ancestral.legacy import reconstruct_legacy_msu_karyotypes  # noqa: E402
from pancake.sim.tree import TreeNode  # noqa: E402

PAPER_CAR_COUNTS = {
    "Poales": 7,        # pre-rho monocot/Poales reference scale (Murat AGK n=5/7 blocks)
    "AGK12": 12,
    "BOP": 12,
    "Panicoideae": 10,
}

SLOT_TO_GENOME = {
    "Os": "Oryza_sativa",
    "Bd": "Brachypodium_distachyon",
    "Sb": "Sorghum_bicolor",
    "Zm1": "Zea_mays",
    "Zm2": "Zea_mays",
    "Ac": "Ananas_comosus",
}
DIPLOID_GRASS_SLOTS = ("Os", "Bd", "Sb")
SUBFAMILY_OF_SLOT = {
    "Os": "Ehrhartoideae",
    "Bd": "Pooideae",
    "Sb": "Panicoideae",
    "Zm1": "Panicoideae",
    "Zm2": "Panicoideae",
    "Ac": "Bromeliaceae",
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


def build_extant_marker_orders(markers: list[dict], active_genomes: set[str]) -> dict[str, dict[str, list[tuple[str, str]]]]:
    raw: dict[str, dict[str, list[tuple[int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    for m in markers:
        mid = m["marker_id"]
        for slot, sp in SLOT_TO_GENOME.items():
            if sp not in active_genomes:
                continue
            chrom = m.get(f"{slot}_chr", "NA")
            ori = m.get(f"{slot}_ori", "NA")
            if chrom == "NA" or ori not in {"+", "-"}:
                continue
            raw[sp][chrom].append((int(m[f"{slot}_start"]), mid, ori))
    orders: dict[str, dict[str, list[tuple[str, str]]]] = {}
    for sp, chrs in raw.items():
        orders[sp] = {}
        for chrom, items in chrs.items():
            items.sort(key=lambda x: (x[0], x[1]))
            orders[sp][chrom] = [(mid, ori) for _, mid, ori in items]
    return orders


def directed_adjacencies_from_marker_orders(
    orders: dict[str, dict[str, list[tuple[str, str]]]]
) -> dict[str, set]:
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
    """Parsimony-certified signed marker adjacencies present on >=2 independent
    branches incident to each internal node (conflict-free deg==1 at both ends).
    """
    all_leaves = {lf.name for lf in tree_root.iter_leaves()}
    certified: dict[str, set] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf():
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
        end_deg: Counter = Counter()
        for e1, e2 in raw_cert:
            end_deg[e1] += 1
            end_deg[e2] += 1
        certified[node.name] = {
            (e1, e2) for e1, e2 in raw_cert if end_deg[e1] == 1 and end_deg[e2] == 1
        }
    return certified


def build_certified_components(certified_adjs: set) -> dict[str, str]:
    nbrs: dict[str, set[str]] = defaultdict(set)
    nodes: set[str] = set()
    for (m1, _), (m2, _) in certified_adjs:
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


def audit_diploid_ncfs_and_maize_dcs(
    result,
    ref: dict,
    agk_block_label: dict[str, str],
) -> tuple[dict, dict]:
    """Audit all 9 Murat diploid NCFs on Bd01-Bd04 and Sb01-Sb02, plus maize WGD DCS."""
    # Paint each leaf chromosome using AGK12 block -> dominant Murat protochromosome (A1..A12)
    def leaf_chr_runs(sp: str) -> dict[str, list[dict]]:
        lnode = result.nodes.get(sp)
        if lnode is None:
            return {}
        out: dict[str, list[dict]] = {}
        for ch in lnode.chromosomes:
            runs: list[dict] = []
            for blk in ch.blocks:
                if blk.status != "present":
                    continue
                agk = agk_block_label.get(blk.msu_id)
                if not agk:
                    continue
                if runs and runs[-1]["agk"] == agk:
                    runs[-1]["n_blocks"] += 1
                    runs[-1]["n_columns"] += max(1, blk.n_columns)
                    runs[-1]["blocks"].append(blk.msu_id)
                else:
                    runs.append({
                        "agk": agk,
                        "n_blocks": 1,
                        "n_columns": max(1, blk.n_columns),
                        "blocks": [blk.msu_id],
                    })
            # Filter tiny noise runs (<15 columns if flanked by identical major agk) only for display,
            # while recording raw runs honestly!
            out[ch.chr_id] = runs
        return out

    bd_runs = leaf_chr_runs("Brachypodium_distachyon")
    sb_runs = leaf_chr_runs("Sorghum_bicolor")
    os_runs = leaf_chr_runs("Oryza_sativa")
    zm_runs = leaf_chr_runs("Zea_mays")

    ncf_details = []
    n_ncf_recovered = 0
    n_expected_transitions = 0
    n_observed_transitions = 0

    for ncf in ref["diploid_ncfs"]:
        sp = ncf["genome"]
        chrom = ncf["chrom"]
        outer = ncf["outer"]
        inner = ncf["inner"]
        runs = (bd_runs if sp == "Brachypodium_distachyon" else sb_runs).get(chrom, [])
        seq = [r["agk"] for r in runs]
        # Collapse consecutive duplicates just in case
        seq_collapsed = [k for k, _ in itertools.groupby(seq)]
        # Check exact nested flanking topology (outer appears both BEFORE and AFTER inner) or terminal (NCF#6)
        inner_idxs = [i for i, a in enumerate(seq_collapsed) if a == inner]
        outer_idxs = [i for i, a in enumerate(seq_collapsed) if a == outer]
        if ncf["type"] == "nested":
            n_expected_transitions += 2
            left_flank = any(oi < ii for oi in outer_idxs for ii in inner_idxs)
            right_flank = any(oi > ii for oi in outer_idxs for ii in inner_idxs)
            # Also count direct/adjacent outer<->inner transitions along the chromosome
            adj_pairs = list(zip(seq_collapsed, seq_collapsed[1:]))
            n_trans = sum(1 for a, b in adj_pairs if {a, b} == {outer, inner})
            n_observed_transitions += min(2, n_trans)
            recovered = bool(left_flank and right_flank)
        elif ncf["type"] == "nested_in_a12_via_a9":
            # Revised Bd04 double-nested fusion (IBI 2010 & Bd v3.0 synteny):
            # A12 flanks both ends (A12 - A9(short) - A11 - A9(long) - A12; coarse blocks
            # may omit the ~28-gene A9 short arm and yield A12 - A11 - A9 - A12).
            n_expected_transitions += 2
            a12_idxs = [i for i, a in enumerate(seq_collapsed) if a == "A12"]
            a9_idxs = [i for i, a in enumerate(seq_collapsed) if a == "A9"]
            a11_in_a12 = bool(
                inner_idxs
                and a12_idxs
                and any(ai < ii for ai in a12_idxs for ii in inner_idxs)
                and any(ai > ii for ai in a12_idxs for ii in inner_idxs)
            )
            a11_in_a9 = bool(
                inner_idxs
                and a9_idxs
                and any(ai < ii for ai in a9_idxs for ii in inner_idxs)
                and any(ai > ii for ai in a9_idxs for ii in inner_idxs)
            )
            adj_pairs = list(zip(seq_collapsed, seq_collapsed[1:]))
            n_trans = sum(
                1 for a, b in adj_pairs if {a, b} in ({"A11", "A12"}, {"A11", "A9"})
            )
            n_observed_transitions += min(2, n_trans)
            recovered = bool(a11_in_a12 or a11_in_a9)
        else:
            # Terminal fusion fallback
            n_expected_transitions += 1
            adj_pairs = list(zip(seq_collapsed, seq_collapsed[1:]))
            n_trans = sum(1 for a, b in adj_pairs if {a, b} == {outer, inner})
            n_observed_transitions += min(1, n_trans)
            recovered = bool(inner_idxs and outer_idxs and n_trans >= 1)
        if recovered:
            n_ncf_recovered += 1
        ncf_details.append({
            "id": ncf["id"],
            "branch": ncf["branch"],
            "chrom": chrom,
            "outer": outer,
            "inner": inner,
            "type": ncf["type"],
            "paleo_homologous": ncf["paleo_homologous"],
            "expected_pattern": ncf["chrom_pattern"],
            "observed_agk_sequence": seq_collapsed,
            "recovered_topology": recovered,
            "observed_transitions": n_trans,
        })

    ncf_audit = {
        "n_diploid_ncfs_total": len(ref["diploid_ncfs"]),
        "n_diploid_ncfs_recovered": n_ncf_recovered,
        "ncf_recovery_rate": round(n_ncf_recovered / len(ref["diploid_ncfs"]), 4),
        "n_expected_transitions": n_expected_transitions,
        "n_observed_transitions": n_observed_transitions,
        "transition_recall": round(n_observed_transitions / max(1, n_expected_transitions), 4),
        "details": ncf_details,
        "os_chr_agk_runs": {c: [r["agk"] for r in rs] for c, rs in sorted(os_runs.items())},
        "bd_chr_agk_runs": {c: [r["agk"] for r in rs] for c, rs in sorted(bd_runs.items())},
        "sb_chr_agk_runs": {c: [r["agk"] for r in rs] for c, rs in sorted(sb_runs.items())},
    }

    # Maize WGD / Double-Conserved Synteny (DCS) audit on leaf Zea_mays
    zm_node = result.nodes.get("Zea_mays")
    agk_orth = ref["agk12_orthology"]
    block_zm_chrs: dict[str, Counter] = defaultdict(Counter)
    if zm_node is not None:
        for ch in zm_node.chromosomes:
            for blk in ch.blocks:
                if blk.status == "present" and blk.msu_id in agk_block_label:
                    block_zm_chrs[blk.msu_id][ch.chr_id] += max(1, blk.n_columns)

    n_agk_blocks = len(agk_block_label)
    n_zm_present = 0
    n_zm_dcs_2plus = 0
    n_zm_col_total = 0
    n_zm_col_on_expected_chrs = 0
    per_agk_zm_chrs: dict[str, Counter] = defaultdict(Counter)
    for bid, agk in agk_block_label.items():
        zc = block_zm_chrs.get(bid)
        if not zc:
            continue
        n_zm_present += 1
        # Distinct maize chromosomes with meaningful copy (>=10% of block's maize columns)
        tot_c = sum(zc.values())
        sig_chrs = [c for c, v in zc.items() if v >= max(5, 0.10 * tot_c)]
        if len(sig_chrs) >= 2:
            n_zm_dcs_2plus += 1
        expected_zm = set(agk_orth[agk]["Zm"])
        for c, v in zc.items():
            n_zm_col_total += v
            per_agk_zm_chrs[agk][c] += v
            if c in expected_zm:
                n_zm_col_on_expected_chrs += v

    maize_dcs_audit = {
        "n_agk12_annotated_blocks": n_agk_blocks,
        "n_blocks_present_in_maize": n_zm_present,
        "n_blocks_with_2plus_maize_chromosomes": n_zm_dcs_2plus,
        "dcs_2copy_block_rate": round(n_zm_dcs_2plus / max(1, n_zm_present), 4),
        "maize_expected_homoeolog_chr_purity": round(n_zm_col_on_expected_chrs / max(1, n_zm_col_total), 4),
        "per_agk12_maize_chromosomes": {
            agk: dict(per_agk_zm_chrs[agk].most_common(5))
            for agk in sorted(agk_orth, key=lambda a: int(a[1:]))
        },
    }
    return ncf_audit, maize_dcs_audit


def compute_node_metrics(
    node_id: str,
    result,
    markers: list[dict],
    marker_genes: list[dict],
    occ: dict[tuple[str, str], list[dict]],
    atom_rank: dict[str, dict[str, int]],
    certified_adjs_node: set,
    all_extant_adjs_by_sp: dict[str, set],
    ref: dict,
) -> tuple[dict, list[dict], list[dict], list[dict], dict[str, str]]:
    node = result.nodes[node_id]
    state = result.nodes_result.nodes[node_id]
    node_blocks = {b for ch in node.chromosomes for b in ch.msu_order}
    block_to_car = {b: ch.chr_id for ch in node.chromosomes for b in ch.msu_order}
    block_span = {
        rec["msu_id"]: int(rec.get("n_columns") or rec.get("total_columns") or rec.get("span") or len(rec.get("atom_ids", [])))
        for rec in result.msus
    }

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
        conflicts = list(getattr(state, "adjacency_conflicts", ()))
        car_edge_mismatch = len(car_edges ^ accepted_edges)
    else:
        accepted_edges = set()
        conflicts = []
        car_edge_mismatch = "unknown"

    # Map markers & genes to blocks and CARs using the 3 diploid grasses (Os, Bd, Sb)
    marker_block_votes: dict[str, Counter] = defaultdict(Counter)
    marker_car_votes: dict[str, Counter] = defaultdict(Counter)
    block_sp_chr_votes: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    block_agk_votes: dict[str, Counter] = defaultdict(Counter)
    block_pan_votes: dict[str, Counter] = defaultdict(Counter)
    car_sp_chr_votes: dict[str, dict[str, Counter]] = defaultdict(lambda: defaultdict(Counter))
    car_agk_votes: dict[str, Counter] = defaultdict(Counter)
    marker_atom_ranks: dict[tuple[str, str], list[int]] = defaultdict(list)

    same_marker_gene_blocks: dict[str, list[tuple[str, str, str]]] = defaultdict(list)
    marker_by_id = {m["marker_id"]: m for m in markers}

    for g in marker_genes:
        mid = g["marker_id"]
        agk = g["agk12_chr"]
        pan = g["panicoideae_chr"]
        is_canon_agk = agk not in ("NA", "unknown", "unknown_bgc_a11_a12", "")
        for slot in DIPLOID_GRASS_SLOTS:
            gid = g[f"{slot}_gene_id"]
            if gid == "NA":
                continue
            sp = SLOT_TO_GENOME[slot]
            obs_occs = [o for o in occ.get((sp, gid), ()) if o["block_id"] in node_blocks]
            obs_blocks = {o["block_id"] for o in obs_occs}
            if len(obs_blocks) != 1:
                continue
            bid = next(iter(obs_blocks))
            cid = block_to_car[bid]
            marker_block_votes[mid][bid] += 1
            marker_car_votes[mid][cid] += 1
            block_sp_chr_votes[bid][slot][g[f"{slot}_chr"]] += 1
            if is_canon_agk:
                block_agk_votes[bid][agk] += 1
                block_pan_votes[bid][pan] += 1
                car_agk_votes[cid][agk] += 1
            car_sp_chr_votes[cid][slot][g[f"{slot}_chr"]] += 1
            same_marker_gene_blocks[mid].append((SUBFAMILY_OF_SLOT[slot], bid, cid))
            ranks = {atom_rank[bid][o["atom_id"]] for o in obs_occs if o["atom_id"] in atom_rank.get(bid, {})}
            if len(ranks) == 1:
                marker_atom_ranks[(mid, bid)].append(next(iter(ranks)))

    # Cross-subfamily ortholog co-assignment (Ehrhartoideae x Pooideae x Panicoideae)
    cross_clade_pairs_total = 0
    cross_clade_same_block = 0
    cross_clade_same_car = 0
    car_gene_counts: Counter = Counter()
    for mid, items in same_marker_gene_blocks.items():
        for _cl, _b, c in items:
            car_gene_counts[c] += 1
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

    # Dominant block & CAR per marker
    marker_dom_block: dict[str, str] = {}
    marker_dom_car: dict[str, str] = {}
    marker_block_purities: list[float] = []
    marker_car_purities: list[float] = []
    for mid, bvotes in marker_block_votes.items():
        tot = sum(bvotes.values())
        if tot < 2:
            continue
        dom_b, dom_bc = bvotes.most_common(1)[0]
        bp = dom_bc / tot
        marker_block_purities.append(bp)
        if bp >= 0.75:
            marker_dom_block[mid] = dom_b
        cvotes = marker_car_votes[mid]
        dom_c, dom_cc = cvotes.most_common(1)[0]
        cp = dom_cc / sum(cvotes.values())
        marker_car_purities.append(cp)
        if cp >= 0.75:
            marker_dom_car[mid] = dom_c

    # Dominant Murat AGK12 label per macroblock (for NCF & protochromosome audits)
    block_dom_agk: dict[str, str] = {}
    for bid, avotes in block_agk_votes.items():
        tot = sum(avotes.values())
        if tot >= 3:
            dom_a, cnt = avotes.most_common(1)[0]
            if cnt / tot >= 0.70:
                block_dom_agk[bid] = dom_a

    # Physical chromosome orientation of each block on each extant diploid chromosome
    leaf_chr_block_ori: dict[tuple[str, str, str], str] = {}
    for sp in ("Oryza_sativa", "Brachypodium_distachyon", "Sorghum_bicolor", "Zea_mays", "Ananas_comosus"):
        lnode = result.nodes.get(sp)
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
                    leaf_chr_block_ori[(sp, ch.chr_id, bid)] = top

    marker_rel_ori_in_block: dict[str, str] = {}
    for mid, bid in marker_dom_block.items():
        m_row = marker_by_id[mid]
        votes = Counter()
        for slot in DIPLOID_GRASS_SLOTS:
            sp = SLOT_TO_GENOME[slot]
            chrom = m_row[f"{slot}_chr"]
            m_ori = m_row[f"{slot}_ori"]
            b_ori = leaf_chr_block_ori.get((sp, chrom, bid))
            if b_ori in {"+", "-"} and m_ori in {"+", "-"}:
                votes["+" if m_ori == b_ori else "-"] += 1
        if votes:
            top, cnt = votes.most_common(1)[0]
            if cnt > sum(votes.values()) / 2:
                marker_rel_ori_in_block[mid] = top

    # Project parsimony-certified ancestral marker adjacencies onto PANCAKE blocks
    ref_signed_inter: dict[tuple, list[str]] = defaultdict(list)
    ref_unsigned_inter: dict[frozenset, list[str]] = defaultdict(list)
    n_cert_both_mapped = 0
    n_cert_same_block = 0
    n_cert_same_block_ori_ok = 0
    n_cert_same_block_ori_conflict = 0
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
                eff_e1 = e1 if r1 == "+" else ("h" if e1 == "t" else "t")
                eff_e2 = e2 if r2 == "+" else ("h" if e2 == "t" else "t")
                med1 = statistics.median(ranks1)
                med2 = statistics.median(ranks2)
                if (eff_e1 == "t" and eff_e2 == "h" and med1 <= med2) or (
                    eff_e1 == "h" and eff_e2 == "t" and med1 >= med2
                ) or (med1 == med2 and eff_e1 != eff_e2):
                    n_cert_same_block_ori_ok += 1
                else:
                    n_cert_same_block_ori_conflict += 1
            continue
        pair_label = f"{m1}:{e1}~{m2}:{e2}"
        ref_unsigned_inter[frozenset((b1, b2))].append(pair_label)
        r1 = marker_rel_ori_in_block.get(m1)
        r2 = marker_rel_ori_in_block.get(m2)
        if r1 and r2:
            be1 = (b1, e1 if r1 == "+" else ("h" if e1 == "t" else "t"))
            be2 = (b2, e2 if r2 == "+" else ("h" if e2 == "t" else "t"))
            ref_signed_inter[canonical_directed_adjacency(be1, be2)].append(pair_label)

    # Extant adjacency corroboration lookup
    extant_signed_by_bp: dict[tuple, set[str]] = defaultdict(set)
    extant_unsigned_by_bp: dict[frozenset, set[str]] = defaultdict(set)
    for sp, sadjs in all_extant_adjs_by_sp.items():
        for (m1, e1), (m2, e2) in sadjs:
            b1 = marker_dom_block.get(m1)
            b2 = marker_dom_block.get(m2)
            if not b1 or not b2 or b1 == b2:
                continue
            extant_unsigned_by_bp[frozenset((b1, b2))].add(sp)
            r1 = marker_rel_ori_in_block.get(m1)
            r2 = marker_rel_ori_in_block.get(m2)
            if r1 and r2:
                be1 = (b1, e1 if r1 == "+" else ("h" if e1 == "t" else "t"))
                be2 = (b2, e2 if r2 == "+" else ("h" if e2 == "t" else "t"))
                extant_signed_by_bp[canonical_directed_adjacency(be1, be2)].add(sp)

    obs_blocks = set(marker_dom_block.values())
    if is_directed:
        model_signed = {
            adj for adj in accepted_edges
            if adj[0][0] in obs_blocks and adj[1][0] in obs_blocks
        }
        model_unsigned = {frozenset((a[0][0], a[1][0])) for a in model_signed}
    else:
        model_signed = set()
        model_unsigned = set()
        for ch in node.chromosomes:
            for b1, b2 in zip(ch.msu_order, ch.msu_order[1:]):
                if b1 in obs_blocks and b2 in obs_blocks:
                    model_unsigned.add(frozenset((b1, b2)))

    signed_shared = set(ref_signed_inter) & model_signed
    unsigned_shared = set(ref_unsigned_inter) & model_unsigned

    # Check inter-AGK12 protochromosome fusion edges at this node!
    # At AGK12/BOP: any inter-AGK12 edge (e.g. A3-A10, A7-A9, or Bd NCFs) is a false fusion!
    # At Panicoideae: A3-A10 and A7-A9 are EXPECTED fusions, while Bd NCFs are false fusions!
    inter_agk_edges = Counter()
    for bpair in model_unsigned:
        b1, b2 = sorted(bpair)
        a1 = block_dom_agk.get(b1)
        a2 = block_dom_agk.get(b2)
        if a1 and a2 and a1 != a2:
            inter_agk_edges[tuple(sorted((a1, a2)))] += 1

    # Check whether Panicoideae NCF pairs (A3-A10, A7-A9) are fused into the same CAR or connected by an edge
    car_agk_sets = {
        ch.chr_id: {block_dom_agk[b] for b in ch.msu_order if b in block_dom_agk}
        for ch in node.chromosomes
    }
    def pair_fused_in_car(a: str, b: str) -> bool:
        return any(a in s and b in s for s in car_agk_sets.values())

    ncf_pair_status = {
        "Panicoideae_NCF8_A3_A10_fused": pair_fused_in_car("A3", "A10"),
        "Panicoideae_NCF9_A7_A9_fused": pair_fused_in_car("A7", "A9"),
        "Bd_NCF1_A7_A6_fused": pair_fused_in_car("A7", "A6"),
        "Bd_NCF2_A3_A7_fused": pair_fused_in_car("A3", "A7"),
        "Bd_NCF3_A1_A5_fused": pair_fused_in_car("A1", "A5"),
        "Bd_NCF4_A8_A10_fused": pair_fused_in_car("A8", "A10"),
        "Bd_NCF5_A2_A8_fused": pair_fused_in_car("A2", "A8"),
        "Bd_NCF6_A11_A12_fused": pair_fused_in_car("A11", "A12"),
        "Bd_NCF7_A9_A12_fused": pair_fused_in_car("A9", "A12"),
        "n_inter_agk12_edges": sum(inter_agk_edges.values()),
        "inter_agk12_edge_pairs": {f"{a}-{b}": c for (a, b), c in sorted(inter_agk_edges.items())},
    }

    # Per-block diploid purity + Murat AGK12 purity
    block_rows = []
    tot_dip_num = 0
    tot_dip_den = 0
    tot_agk_num = 0
    tot_agk_den = 0
    per_sp_num: Counter = Counter()
    per_sp_den: Counter = Counter()
    for ch in node.chromosomes:
        for bid in ch.msu_order:
            sp_votes = block_sp_chr_votes.get(bid, {})
            b_num = 0
            b_den = 0
            bd_str = {}
            for slot in DIPLOID_GRASS_SLOTS:
                vc = sp_votes.get(slot)
                if not vc:
                    continue
                top_c, top_n = vc.most_common(1)[0]
                s_tot = sum(vc.values())
                b_num += top_n
                b_den += s_tot
                per_sp_num[slot] += top_n
                per_sp_den[slot] += s_tot
                bd_str[slot] = f"{top_c}({top_n}/{s_tot})"
            tot_dip_num += b_num
            tot_dip_den += b_den
            av = block_agk_votes.get(bid, Counter())
            a_tot = sum(av.values())
            if a_tot:
                top_a, top_an = av.most_common(1)[0]
                tot_agk_num += top_an
                tot_agk_den += a_tot
            else:
                top_a, top_an = "NA", 0
            block_rows.append({
                "node_id": node_id,
                "car_id": ch.chr_id,
                "block_id": bid,
                "n_columns": block_span.get(bid, 0),
                "dominant_agk12": top_a,
                "agk12_purity": round(top_an / a_tot, 4) if a_tot else None,
                "diploid_chr_purity": round(b_num / b_den, 4) if b_den else None,
                "n_marker_gene_entries": b_den,
                "species_chr_breakdown": json.dumps(bd_str),
            })

    # CAR composition & AGK12 / Panicoideae / certified-segment ARI & cohesion
    car_rows = []
    for ch in node.chromosomes:
        av = car_agk_votes.get(ch.chr_id, Counter())
        top_a, top_an = av.most_common(1)[0] if av else ("NA", 0)
        a_tot = sum(av.values())
        ext_dist = {
            slot: dict(car_sp_chr_votes[ch.chr_id].get(slot, Counter()).most_common(5))
            for slot in DIPLOID_GRASS_SLOTS
        }
        car_rows.append({
            "node_id": node_id,
            "car_id": ch.chr_id,
            "n_blocks": len(ch.msu_order),
            "total_span": getattr(ch, "total_span", sum(block_span.get(b, 0) for b in ch.msu_order)),
            "dominant_agk12": top_a,
            "agk12_purity": round(top_an / a_tot, 4) if a_tot else None,
            "agk12_distribution": json.dumps(dict(av.most_common(6))),
            "extant_chr_distribution": json.dumps(ext_dist),
            "blocks": ",".join(ch.msu_order),
        })

    # ARI / Homogeneity / Completeness / Cohesion on markers:
    # (1) vs Murat protochromosomes (AGK12 A1..A12 for AGK12/BOP; Panicoideae n=10 for Panicoideae)
    target_key = "panicoideae_chr" if node_id == "Panicoideae" else "agk12_chr"
    proto_true = []
    proto_pred = []
    proto_car_votes: dict[str, Counter] = defaultdict(Counter)
    for mid, cid in sorted(marker_dom_car.items()):
        pt = marker_by_id[mid][target_key]
        if pt in ("NA", "unknown", "unknown_bgc_a11_a12", ""):
            continue
        proto_true.append(pt)
        proto_pred.append(cid)
        proto_car_votes[pt][cid] += 1
    proto_ari = adjusted_rand_index(proto_true, proto_pred)
    proto_hom, proto_comp = homogeneity_completeness(proto_true, proto_pred)
    # CAR purity w.r.t. Murat protochromosomes
    car_to_proto: dict[str, Counter] = defaultdict(Counter)
    for pt, cid in zip(proto_true, proto_pred):
        car_to_proto[cid][pt] += 1
    car_proto_purity = (
        sum(c.most_common(1)[0][1] for c in car_to_proto.values()) / max(1, len(proto_true))
    )

    # (2) vs Parsimony-certified marker segments
    comp_of = build_certified_components(certified_adjs_node)
    seg_true = []
    seg_pred = []
    seg_car_votes: dict[str, Counter] = defaultdict(Counter)
    for mid, seg in sorted(comp_of.items()):
        cid = marker_dom_car.get(mid)
        if cid:
            seg_true.append(seg)
            seg_pred.append(cid)
            seg_car_votes[seg][cid] += 1
    seg_ari = adjusted_rand_index(seg_true, seg_pred)
    seg_hom, seg_comp = homogeneity_completeness(seg_true, seg_pred)
    seg_cohesion = (
        sum(c.most_common(1)[0][1] for c in seg_car_votes.values()) / max(1, len(seg_true))
    )

    # Adjacency table rows
    adj_rows = []
    all_signed_keys = sorted(set(ref_signed_inter) | model_signed)
    for adj in all_signed_keys:
        in_ref = adj in ref_signed_inter
        in_mod = adj in model_signed
        b1, b2 = adj[0][0], adj[1][0]
        if in_ref and in_mod:
            cls = "shared_signed"
        elif in_ref:
            cls = "ref_only"
        elif frozenset((b1, b2)) in ref_unsigned_inter:
            cls = "model_only_ori_diff"
        elif adj in extant_signed_by_bp:
            cls = "model_only_extant_signed"
        elif frozenset((b1, b2)) in extant_unsigned_by_bp:
            cls = "model_only_extant_unsigned"
        else:
            cls = "model_only_unseen"
        adj_rows.append({
            "node_id": node_id,
            "adjacency": _adj_str(adj),
            "b1_agk12": block_dom_agk.get(b1, "NA"),
            "b2_agk12": block_dom_agk.get(b2, "NA"),
            "classification": cls,
            "ref_markers": ";".join(ref_signed_inter.get(adj, [])),
            "extant_signed_support": ",".join(sorted(extant_signed_by_bp.get(adj, set()))),
        })

    n_main_car = sum(1 for ch in node.chromosomes if len(ch.msu_order) >= 2)
    n_single_car = sum(1 for ch in node.chromosomes if len(ch.msu_order) == 1)

    node_summary = {
        "node_id": node_id,
        "paper_n_chr": PAPER_CAR_COUNTS.get(node_id, -1),
        "n_car": len(node.chromosomes),
        "n_main_car": n_main_car,
        "n_singleton_car": n_single_car,
        "n_blocks_placed": len(node_blocks),
        "n_ambiguous": int(getattr(state, "n_ambiguous", 0)),
        "n_adjacency_conflicts": len(conflicts),
        "car_edge_mismatch": car_edge_mismatch,
        "n_certified_marker_edges": len(certified_adjs_node),
        "n_certified_marker_segments": len(set(comp_of.values())),
        "purity": {
            "weighted_block_diploid_chr_purity": round(tot_dip_num / max(1, tot_dip_den), 4),
            "weighted_block_agk12_purity": round(tot_agk_num / max(1, tot_agk_den), 4),
            "per_species_block_purity": {
                slot: {
                    "purity": round(per_sp_num[slot] / max(1, per_sp_den[slot]), 4),
                    "n_genes": per_sp_den[slot],
                }
                for slot in DIPLOID_GRASS_SLOTS
            },
            "cross_subfamily_same_block_rate": round(cross_clade_same_block / max(1, cross_clade_pairs_total), 4),
            "cross_subfamily_same_car_rate": round(cross_clade_same_car / max(1, cross_clade_pairs_total), 4),
            "random_same_car_baseline": round(random_same_car_baseline, 4),
            "cross_subfamily_pairs_total": cross_clade_pairs_total,
            "marker_mean_block_purity": round(statistics.mean(marker_block_purities), 4) if marker_block_purities else 0.0,
            "marker_mean_car_purity": round(statistics.mean(marker_car_purities), 4) if marker_car_purities else 0.0,
            "car_protochromosome_purity": round(car_proto_purity, 4),
            "protochromosome_ari": proto_ari,
            "protochromosome_homogeneity": proto_hom,
            "protochromosome_completeness": proto_comp,
            "certified_segment_cohesion_in_car": round(seg_cohesion, 4),
            "certified_segment_ari": seg_ari,
            "certified_segment_homogeneity": seg_hom,
            "certified_segment_completeness": seg_comp,
        },
        "adjacency": {
            "n_cert_both_mapped": n_cert_both_mapped,
            "cert_same_car_rate": round(n_cert_same_car / max(1, n_cert_both_mapped), 4),
            "n_cert_same_block": n_cert_same_block,
            "within_block_ori_ok": n_cert_same_block_ori_ok,
            "within_block_ori_conflict": n_cert_same_block_ori_conflict,
            "within_block_ori_fidelity": round(
                n_cert_same_block_ori_ok / max(1, n_cert_same_block_ori_ok + n_cert_same_block_ori_conflict), 4
            ),
            "n_signed_reference_inter": len(ref_signed_inter),
            "n_signed_model_inter": len(model_signed),
            "n_signed_shared": len(signed_shared),
            "signed_recall": round(len(signed_shared) / max(1, len(ref_signed_inter)), 4),
            "signed_precision": round(len(signed_shared) / max(1, len(model_signed)), 4),
            "n_unsigned_reference_inter": len(ref_unsigned_inter),
            "n_unsigned_model_inter": len(model_unsigned),
            "n_unsigned_shared": len(unsigned_shared),
            "unsigned_recall": round(len(unsigned_shared) / max(1, len(ref_unsigned_inter)), 4),
            "unsigned_precision": round(len(unsigned_shared) / max(1, len(model_unsigned)), 4),
        },
        "ncf_junction_status": ncf_pair_status,
    }
    return node_summary, block_rows, car_rows, adj_rows, block_dom_agk


def evaluate_gene_survival(marker_genes: list[dict], run_dir: Path, occ: dict, agk_blocks: set[str]) -> dict:
    n_total = 0
    n_in_atoms = 0
    n_in_macro = 0
    n_in_agk = 0
    for g in marker_genes:
        for slot in DIPLOID_GRASS_SLOTS:
            gid = g[f"{slot}_gene_id"]
            if gid == "NA":
                continue
            n_total += 1
            sp = SLOT_TO_GENOME[slot]
            occs = occ.get((sp, gid), ())
            if occs:
                n_in_atoms += 1
                if any(o["block_id"] != "unknown" for o in occs):
                    n_in_macro += 1
                if any(o["block_id"] in agk_blocks for o in occs):
                    n_in_agk += 1
    return {
        "n_diploid_marker_gene_entries": n_total,
        "in_atoms_rate": round(n_in_atoms / max(1, n_total), 4),
        "macroblock_retention_rate": round(n_in_macro / max(1, n_total), 4),
        "agk12_placed_rate": round(n_in_agk / max(1, n_total), 4),
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run-dir", type=Path, required=True)
    parser.add_argument("--panel", choices=("4grass", "5poales"), default="4grass")
    parser.add_argument("--coll-dir", type=Path, default=None)
    parser.add_argument("--route", choices=("contiguous", "legacy_msu"), default="contiguous")
    parser.add_argument("--clsb", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--spanning", action=argparse.BooleanOptionalAction, default=True)
    parser.add_argument("--outgroup-recovery", action=argparse.BooleanOptionalAction, default=False)
    parser.add_argument("--min-block-columns", type=int, default=120)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args(argv)

    tree_path = BENCH / "inputs" / f"tree_{args.panel}.nwk"
    ploidy_path = BENCH / "inputs" / f"ploidy_{args.panel}.tsv"
    tree_newick = tree_path.read_text(encoding="utf-8").strip()
    tree_root = TreeNode.from_newick(tree_newick).ensure_node_names()
    active_genomes = {lf.name for lf in tree_root.iter_leaves()}

    cfg = KaryotypeConfig(
        min_block_columns=args.min_block_columns,
        clsb_merge=args.clsb,
        outgroup_recovery=args.outgroup_recovery,
    )
    if args.route == "contiguous":
        result = reconstruct_contiguous_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path if ploidy_path.is_file() else None,
            config=cfg,
            spanning_coll_dir=args.coll_dir if (args.spanning and args.coll_dir) else None,
        )
    else:
        result = reconstruct_legacy_msu_karyotypes(
            args.run_dir,
            tree_newick=tree_newick,
            ploidy_path=ploidy_path if ploidy_path.is_file() else None,
            min_msu_columns=args.min_block_columns,
        )

    ref = json.loads((BENCH / "inputs" / "paper_murat2010_reference.json").read_text(encoding="utf-8"))
    markers = read_tsv(BENCH / "inputs" / "agk12_rbh_markers.tsv")
    marker_genes = read_tsv(BENCH / "inputs" / "agk12_rbh_genes.tsv")
    extant_orders = build_extant_marker_orders(markers, active_genomes)
    sp_adjs = directed_adjacencies_from_marker_orders(extant_orders)
    cert_adjs = certified_ancestral_marker_adjacencies(tree_root, sp_adjs)
    occ, atom_rank = load_model_occurrences(result, args.run_dir)

    internal_nodes = ["Poales", "AGK12", "BOP", "Panicoideae"]
    node_summaries = {}
    all_block_rows = []
    all_car_rows = []
    all_adj_rows = []
    agk12_block_label: dict[str, str] = {}

    for nid in internal_nodes:
        if nid not in result.nodes:
            continue
        nsum, brows, crows, arows, b_dom_agk = compute_node_metrics(
            nid, result, markers, marker_genes, occ, atom_rank,
            cert_adjs.get(nid, set()), sp_adjs, ref,
        )
        node_summaries[nid] = nsum
        all_block_rows.extend(brows)
        all_car_rows.extend(crows)
        all_adj_rows.extend(arows)
        if nid == "AGK12":
            agk12_block_label = b_dom_agk

    agk_blocks = {b for ch in result.nodes["AGK12"].chromosomes for b in ch.msu_order}
    survival = evaluate_gene_survival(marker_genes, args.run_dir, occ, agk_blocks)
    ncf_audit, maize_dcs_audit = audit_diploid_ncfs_and_maize_dcs(result, ref, agk12_block_label)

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

    leaf_cars = {
        lf.name: len(result.nodes[lf.name].chromosomes)
        for lf in tree_root.iter_leaves()
        if lf.name in result.nodes
    }

    contig_meta = result.meta.get("contiguous", {})
    span_meta = result.meta.get("spanning_arbitration", {})
    payload = {
        "config": {
            "panel": args.panel,
            "run_dir": str(args.run_dir),
            "route": args.route,
            "clsb": args.clsb,
            "spanning": args.spanning,
            "min_block_columns": args.min_block_columns,
            "outgroup_recovery": args.outgroup_recovery,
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
        "marker_gene_survival": survival,
        "diploid_ncf_audit": ncf_audit,
        "maize_dcs_audit": maize_dcs_audit,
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

    print(
        f"=== {args.out.name} [{args.panel}] ({args.route}, clsb={args.clsb}, span={args.spanning}, "
        f"rec={args.outgroup_recovery}, m={args.min_block_columns}) ==="
    )
    for nid in internal_nodes:
        if nid not in node_summaries:
            continue
        ns = node_summaries[nid]
        p = ns["purity"]
        a = ns["adjacency"]
        nf = ns["ncf_junction_status"]
        print(
            f"  {nid:11s}: CAR={ns['n_car']:2d} ({ns['n_main_car']:2d}+{ns['n_singleton_car']:2d}, paper={ns['paper_n_chr']:2d}) | "
            f"blk_pur={p['weighted_block_diploid_chr_purity']:.4f} | "
            f"agk_ARI={p['protochromosome_ari']:.4f} | "
            f"adj_S={a['n_signed_shared']}/{a['n_signed_reference_inter']}({a['signed_recall']:.3f}) | "
            f"adj_U={a['n_unsigned_shared']}/{a['n_unsigned_reference_inter']}({a['unsigned_recall']:.3f}) | "
            f"A3+10={int(nf['Panicoideae_NCF8_A3_A10_fused'])} A7+9={int(nf['Panicoideae_NCF9_A7_A9_fused'])} "
            f"mis={ns['car_edge_mismatch']} amb={ns['n_ambiguous']}"
        )
    print(
        f"  NCFs recovered: {ncf_audit['n_diploid_ncfs_recovered']}/{ncf_audit['n_diploid_ncfs_total']} "
        f"(transitions {ncf_audit['n_observed_transitions']}/{ncf_audit['n_expected_transitions']}) | "
        f"Maize DCS 2-copy: {maize_dcs_audit['dcs_2copy_block_rate']*100:.1f}% "
        f"(homoeolog purity {maize_dcs_audit['maize_expected_homoeolog_chr_purity']*100:.1f}%) | "
        f"AGK12 survival: {survival['agk12_placed_rate']*100:.1f}%"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
