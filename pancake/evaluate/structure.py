#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Shared structural benchmark evaluation primitives (ARCHITECTURE §4).

Consolidates the battle-tested structural evaluation pipeline across real-genome
benchmarks and closed-loop validation:

1. **Physical coordinate orientation extraction**: strictly reads
   ``ChromosomeView.blocks`` (never canonicalized ``NodeState.oriented_chromosomes``,
   whose lexical path normalization flips chromosomes arbitrarily).
2. **Block & CAR purity, cohesion, and clustering**: per-species and aggregate
   extant-chromosome purity, dual-reference evaluation (e.g. raw-RACF alongside
   curated ancestral chromosomes), ARI, Homogeneity, Completeness, V-measure,
   and reference cohesion — preserving literal text chromosome/gene labels
   (Hard Rule #8).
3. **Multi-clade parsimony certified reference edges**: builds conflict-free
   (degree-1) directed ancestral marker adjacencies and certified components
   purely from extant marker orders across independent tree branches.
4. **Directed & undirected inter-block adjacency recall/precision and model-only
   edge typing**: distinguishes orientation mismatches, within-RACF/curated
   bridges, single-branch extant edges, chimeric cross-chromosome joins, and
   unmapped/ambiguous edges.
5. **Graph invariant auditing**: verifies ``car_edge_mismatch == 0``, extremity
   degree bounds, block-placement consistency, ambiguity counts, and explicit
   ``unknown`` statuses (Hard Rule #4).
"""

from __future__ import annotations

import csv
import json
import math
import statistics
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from pancake.ancestral.nodes import (
    DirectedAdjacency,
    Extremity,
    canonical_directed_adjacency,
)
from pancake.sim.tree import TreeNode

DEFAULT_UNASSIGNED_LABELS: frozenset[str] = frozenset({"unknown", "unassigned", ""})


def format_directed_adjacency(adj: DirectedAdjacency) -> str:
    """Render a canonical directed adjacency as ``B1:t~B2:h``."""
    return f"{adj[0][0]}:{adj[0][1]}~{adj[1][0]}:{adj[1][1]}"


def _flip_end(end: str) -> str:
    if end == "h":
        return "t"
    if end == "t":
        return "h"
    raise ValueError(f"invalid extremity end: {end!r}; expected 'h' or 't'")


def _resolve_nodes_mapping(result_or_nodes: Any) -> Mapping[str, Any]:
    if isinstance(result_or_nodes, Mapping):
        return result_or_nodes
    nodes = getattr(result_or_nodes, "nodes", None)
    if isinstance(nodes, Mapping):
        return nodes
    raise TypeError(
        "expected a MultigenomeKaryotypeResult (with .nodes) or a Mapping[str, KaryotypeNode]"
    )


def _assert_chromosome_view(ch: Any, genome: str) -> None:
    if not hasattr(ch, "blocks") or not hasattr(ch, "chr_id"):
        raise TypeError(
            f"physical orientation extraction for {genome!r} requires ChromosomeView "
            "(with .chr_id and .blocks), NOT NodeState.oriented_chromosomes "
            "(whose lexical path canonicalization flips chromosome orientation arbitrarily)"
        )


# ---------------------------------------------------------------------------
# 1. Physical coordinate orientation extraction
# ---------------------------------------------------------------------------


def extract_leaf_block_orientations(
    result_or_nodes: Any,
    genomes: Iterable[str] | None = None,
    *,
    min_majority_fraction: float = 0.5,
) -> dict[tuple[str, str, str], str]:
    """Extract physical chromosome-coordinate orientations strictly from ``ChromosomeView.blocks``.

    NEVER uses ``NodeState.oriented_chromosomes``, which canonicalizes paths
    lexicographically and can invert an entire leaf chromosome relative to
    physical coordinates.

    For each ``(genome, chr_id, block_id)`` observed as ``status == "present"``,
    weights ``"+"`` and ``"-"`` runs by ``max(1, n_columns)``. Returns ``"+"``
    or ``"-"`` when the winning orientation strictly exceeds
    ``min_majority_fraction`` of total weight, and explicit ``"unknown"``
    otherwise (Hard Rule #4). All keys remain literal text strings (Hard Rule #8).
    """
    if not 0.5 <= min_majority_fraction < 1.0:
        raise ValueError("min_majority_fraction must be in [0.5, 1.0)")
    nodes_map = _resolve_nodes_mapping(result_or_nodes)
    target_genomes = (
        [str(g) for g in genomes]
        if genomes is not None
        else sorted(str(k) for k in nodes_map)
    )
    out: dict[tuple[str, str, str], str] = {}
    for gname in target_genomes:
        lnode = nodes_map.get(gname)
        if lnode is None:
            continue
        for ch in lnode.chromosomes:
            _assert_chromosome_view(ch, gname)
            chr_id = str(ch.chr_id)
            ori_w: dict[str, Counter[str]] = defaultdict(Counter)
            seen_blocks: set[str] = set()
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                bid = str(blk.msu_id)
                seen_blocks.add(bid)
                ori = getattr(blk, "orientation", "unknown")
                if ori in {"+", "-"}:
                    ori_w[bid][ori] += max(1, int(getattr(blk, "n_columns", 1)))
            for bid in sorted(seen_blocks):
                cw = ori_w.get(bid)
                if not cw:
                    out[(gname, chr_id, bid)] = "unknown"
                    continue
                total = sum(cw.values())
                top_ori, top_w = cw.most_common(1)[0]
                if top_w > min_majority_fraction * total:
                    out[(gname, chr_id, bid)] = top_ori
                else:
                    out[(gname, chr_id, bid)] = "unknown"
    return out


def extract_leaf_block_sequences(
    result_or_nodes: Any,
    genomes: Iterable[str] | None = None,
) -> dict[str, dict[str, list[tuple[str, str, int]]]]:
    """Extract physical block runs ``[(block_id, orientation, n_columns)]`` from ``ChromosomeView.blocks``."""
    nodes_map = _resolve_nodes_mapping(result_or_nodes)
    target_genomes = (
        [str(g) for g in genomes]
        if genomes is not None
        else sorted(str(k) for k in nodes_map)
    )
    sequences: dict[str, dict[str, list[tuple[str, str, int]]]] = {}
    for gname in target_genomes:
        lnode = nodes_map.get(gname)
        if lnode is None:
            continue
        by_chr: dict[str, list[tuple[str, str, int]]] = {}
        for ch in lnode.chromosomes:
            _assert_chromosome_view(ch, gname)
            runs: list[tuple[str, str, int]] = []
            for blk in ch.blocks:
                if getattr(blk, "status", "present") != "present":
                    continue
                ori = getattr(blk, "orientation", "unknown")
                norm_ori = ori if ori in {"+", "-"} else "unknown"
                runs.append((str(blk.msu_id), norm_ori, max(1, int(getattr(blk, "n_columns", 1)))))
            by_chr[str(ch.chr_id)] = runs
        sequences[gname] = by_chr
    return sequences


def infer_marker_block_relative_orientations(
    marker_dom_block: Mapping[str, str],
    marker_species_orientations: Mapping[str, Iterable[tuple[str, str, str]]],
    leaf_chr_block_ori: Mapping[tuple[str, str, str], str],
) -> dict[str, str]:
    """Infer relative sign between each marker's ``+`` frame and its dominant block's ``+`` frame.

    Args:
        marker_dom_block: ``marker_id -> block_id``.
        marker_species_orientations: ``marker_id -> [(genome, chr_id, marker_ori)]``
            where ``marker_ori`` is ``"+"`` or ``"-"`` in physical chromosome order.
        leaf_chr_block_ori: output of :func:`extract_leaf_block_orientations`.

    Returns:
        ``marker_id -> "+" | "-" | "unknown"`` (strict majority across species;
        ties or missing observations return ``"unknown"`` per Hard Rule #4).
    """
    rel_map: dict[str, str] = {}
    for mid, bid in sorted((str(k), str(v)) for k, v in marker_dom_block.items()):
        votes: Counter[str] = Counter()
        for sp, chrom, m_ori in marker_species_orientations.get(mid, ()):
            if m_ori not in {"+", "-"}:
                continue
            b_ori = leaf_chr_block_ori.get((str(sp), str(chrom), bid))
            if b_ori not in {"+", "-"}:
                continue
            votes["+" if m_ori == b_ori else "-"] += 1
        if not votes:
            rel_map[mid] = "unknown"
            continue
        top, cnt = votes.most_common(1)[0]
        rel_map[mid] = top if cnt > sum(votes.values()) / 2 else "unknown"
    return rel_map


# ---------------------------------------------------------------------------
# 2. Purity, cohesion, and clustering metrics
# ---------------------------------------------------------------------------


def adjusted_rand_index(
    labels_true: Iterable[str],
    labels_pred: Iterable[str],
) -> float:
    """Compute Hubert-Arabie Adjusted Rand Index (deterministic, pure Python)."""
    t_list = [str(x) for x in labels_true]
    p_list = [str(x) for x in labels_pred]
    if len(t_list) != len(p_list):
        raise ValueError("labels_true and labels_pred must have equal length")
    n = len(t_list)
    if n < 2:
        return 0.0

    def _comb2(k: int) -> float:
        return k * (k - 1) / 2.0

    nij: Counter[tuple[str, str]] = Counter(zip(t_list, p_list))
    ai = Counter(t_list)
    bj = Counter(p_list)
    sum_nij = sum(_comb2(v) for v in nij.values())
    sum_ai = sum(_comb2(v) for v in ai.values())
    sum_bj = sum(_comb2(v) for v in bj.values())
    total = _comb2(n)
    if total == 0.0:
        return 0.0
    expected = (sum_ai * sum_bj) / total
    max_idx = 0.5 * (sum_ai + sum_bj)
    denom = max_idx - expected
    if denom == 0.0:
        return 1.0 if sum_nij == max_idx else 0.0
    return round((sum_nij - expected) / denom, 6)


def homogeneity_completeness(
    labels_true: Iterable[str],
    labels_pred: Iterable[str],
) -> tuple[float, float]:
    """Compute Rosenberg-Hirschberg (homogeneity, completeness) in ``[0, 1]``."""
    t_list = [str(x) for x in labels_true]
    p_list = [str(x) for x in labels_pred]
    if len(t_list) != len(p_list):
        raise ValueError("labels_true and labels_pred must have equal length")
    n = len(t_list)
    if n == 0:
        return 0.0, 0.0
    c_true = Counter(t_list)
    c_pred = Counter(p_list)
    c_joint = Counter(zip(t_list, p_list))
    h_true = -sum((v / n) * math.log(v / n) for v in c_true.values())
    h_pred = -sum((v / n) * math.log(v / n) for v in c_pred.values())
    mi = sum(
        (v / n) * math.log((v * n) / (c_true[t] * c_pred[p]))
        for (t, p), v in c_joint.items()
    )
    hom = min(1.0, max(0.0, mi / h_true)) if h_true > 0.0 else 1.0
    comp = min(1.0, max(0.0, mi / h_pred)) if h_pred > 0.0 else 1.0
    return round(hom, 6), round(comp, 6)


def compute_partition_clustering(
    labels_true: Iterable[str],
    labels_pred: Iterable[str],
) -> dict:
    """Compute ARI, homogeneity, completeness, V-measure, purity, and reference cohesion."""
    t_list = [str(x) for x in labels_true]
    p_list = [str(x) for x in labels_pred]
    if len(t_list) != len(p_list):
        raise ValueError("labels_true and labels_pred must have equal length")
    n = len(t_list)
    if n == 0:
        return {
            "status": "unknown",
            "n_items": 0,
            "n_true_clusters": 0,
            "n_pred_clusters": 0,
            "ari": "unknown",
            "homogeneity": "unknown",
            "completeness": "unknown",
            "v_measure": "unknown",
            "weighted_pred_purity": "unknown",
            "reference_cohesion": "unknown",
            "per_true_breakdown": {},
        }

    pred_to_true: dict[str, Counter[str]] = defaultdict(Counter)
    true_to_pred: dict[str, Counter[str]] = defaultdict(Counter)
    for t, p in zip(t_list, p_list):
        pred_to_true[p][t] += 1
        true_to_pred[t][p] += 1

    pred_purity = sum(c.most_common(1)[0][1] for c in pred_to_true.values()) / n
    ref_cohesion = sum(c.most_common(1)[0][1] for c in true_to_pred.values()) / n
    ari: float | str = adjusted_rand_index(t_list, p_list) if n >= 2 else "unknown"
    hom, comp = homogeneity_completeness(t_list, p_list)
    v_meas = round((2.0 * hom * comp) / (hom + comp), 6) if (hom + comp) > 0.0 else 0.0

    per_true: dict[str, dict] = {}
    for t in sorted(true_to_pred):
        cnts = true_to_pred[t]
        tot = sum(cnts.values())
        dom_p, dom_n = cnts.most_common(1)[0]
        per_true[t] = {
            "n_items": tot,
            "n_pred_clusters": len(cnts),
            "dominant_pred": dom_p,
            "cohesion": round(dom_n / tot, 6),
            "pred_distribution": dict(sorted(cnts.items())),
        }

    return {
        "status": "evaluated",
        "n_items": n,
        "n_true_clusters": len(true_to_pred),
        "n_pred_clusters": len(pred_to_true),
        "ari": ari,
        "homogeneity": hom,
        "completeness": comp,
        "v_measure": v_meas,
        "weighted_pred_purity": round(pred_purity, 6),
        "reference_cohesion": round(ref_cohesion, 6),
        "per_true_breakdown": per_true,
    }


def compute_block_species_purity(
    block_species_chr_votes: Mapping[str, Mapping[str, Mapping[str, int]]],
    *,
    species: Iterable[str] | None = None,
    block_to_car: Mapping[str, str] | None = None,
) -> dict:
    """Compute per-species and aggregate macroblock extant-chromosome purity.

    All species, block, and chromosome labels are kept as literal text strings
    (Hard Rule #8). Missing/unevaluable blocks carry explicit ``"unknown"``
    statuses (Hard Rule #4).
    """
    if species is not None:
        sp_list = [str(s) for s in species]
    else:
        sp_set: set[str] = set()
        for sp_map in block_species_chr_votes.values():
            sp_set.update(str(s) for s in sp_map)
        sp_list = sorted(sp_set)

    weighted_num = 0
    weighted_den = 0
    per_sp_num: Counter[str] = Counter()
    per_sp_den: Counter[str] = Counter()
    per_sp_blocks: Counter[str] = Counter()
    per_sp_pure100: Counter[str] = Counter()

    block_mean_purities: list[float] = []
    n_pure_100 = 0
    n_pure_95 = 0
    n_chimeric_lt80 = 0
    block_rows: list[dict] = []

    for bid in sorted(str(b) for b in block_species_chr_votes):
        sp_votes = block_species_chr_votes[bid]
        sp_purities: dict[str, float] = {}
        sp_dom: dict[str, str] = {}
        tot_hits_b = 0
        for sp in sp_list:
            raw_cv = sp_votes.get(sp)
            if not raw_cv:
                continue
            cv: Counter[str] = Counter({str(c): int(v) for c, v in raw_cv.items() if int(v) > 0})
            if not cv:
                continue
            t = sum(cv.values())
            # Deterministic tie-break on literal chromosome text
            dom_c, dom_n = sorted(cv.items(), key=lambda kv: (-kv[1], kv[0]))[0]
            p = dom_n / t
            sp_purities[sp] = p
            sp_dom[sp] = f"{dom_c}({dom_n}/{t})"
            weighted_num += dom_n
            weighted_den += t
            per_sp_num[sp] += dom_n
            per_sp_den[sp] += t
            per_sp_blocks[sp] += 1
            if dom_n == t:
                per_sp_pure100[sp] += 1
            tot_hits_b += t

        if sp_purities:
            mean_p: float | str = round(sum(sp_purities.values()) / len(sp_purities), 6)
            min_p: float | str = round(min(sp_purities.values()), 6)
            block_mean_purities.append(float(mean_p))
            if min(sp_purities.values()) == 1.0:
                n_pure_100 += 1
            if min(sp_purities.values()) >= 0.95:
                n_pure_95 += 1
            if min(sp_purities.values()) < 0.80:
                n_chimeric_lt80 += 1
        else:
            mean_p = "unknown"
            min_p = "unknown"

        row = {
            "block_id": bid,
            "n_hits": tot_hits_b,
            "n_species_hit": len(sp_purities),
            "mean_species_chr_purity": mean_p,
            "min_species_chr_purity": min_p,
            "species_chr_breakdown": sp_dom,
        }
        if block_to_car is not None:
            row["car_id"] = str(block_to_car.get(bid, "unknown"))
        block_rows.append(row)

    per_species: dict[str, dict] = {}
    for sp in sp_list:
        den = per_sp_den[sp]
        if den > 0:
            per_species[sp] = {
                "status": "evaluated",
                "purity": round(per_sp_num[sp] / den, 6),
                "dominant_hits": per_sp_num[sp],
                "total_hits": den,
                "n_blocks": per_sp_blocks[sp],
                "n_blocks_100pct_pure": per_sp_pure100[sp],
            }
        else:
            per_species[sp] = {
                "status": "unknown",
                "purity": "unknown",
                "dominant_hits": 0,
                "total_hits": 0,
                "n_blocks": 0,
                "n_blocks_100pct_pure": 0,
            }

    return {
        "status": "evaluated" if weighted_den > 0 else "unknown",
        "weighted_block_purity": round(weighted_num / weighted_den, 6) if weighted_den > 0 else "unknown",
        "mean_block_purity": (
            round(sum(block_mean_purities) / len(block_mean_purities), 6)
            if block_mean_purities
            else "unknown"
        ),
        "n_blocks_evaluable": len(block_mean_purities),
        "n_blocks_all_species_100pct_pure": n_pure_100,
        "n_blocks_all_species_ge95pct_pure": n_pure_95,
        "n_blocks_any_species_lt80pct_chimeric": n_chimeric_lt80,
        "per_species": per_species,
        "block_rows": block_rows,
    }


def compute_dual_reference_purity(
    item_assignments: Iterable[tuple[str, str, str]],
    reference_partitions: Mapping[str, Mapping[str, str]],
    *,
    unassigned_labels: Iterable[str] = DEFAULT_UNASSIGNED_LABELS,
) -> dict[str, dict]:
    """Evaluate blocks & CARs against multiple reference partitions (e.g. raw-RACF and curated-chr).

    Args:
        item_assignments: Iterable of ``(item_id, block_id, car_id)`` tuples
            (e.g. genes or markers placed in an ancestral node).
        reference_partitions: ``partition_name -> {item_id: reference_label}``,
            for instance ``{"raw_racf": ..., "curated_chr": ...}``.
        unassigned_labels: Labels treated as missing/unassigned. Note that
            ``"NA"`` is NOT excluded by default so literal chromosome/label
            ``"NA"`` stays valid per Hard Rule #8.
    """
    items = [(str(i), str(b), str(c)) for i, b, c in item_assignments]
    skip = {str(x) for x in unassigned_labels}
    results: dict[str, dict] = {}

    for part_name, ref_map in sorted(reference_partitions.items()):
        str_ref = {str(k): str(v) for k, v in ref_map.items()}
        true_labels: list[str] = []
        pred_blocks: list[str] = []
        pred_cars: list[str] = []
        blk_votes: dict[str, Counter[str]] = defaultdict(Counter)
        car_votes: dict[str, Counter[str]] = defaultdict(Counter)

        for item_id, bid, cid in items:
            ref_lbl = str_ref.get(item_id)
            if ref_lbl is None or ref_lbl in skip:
                continue
            true_labels.append(ref_lbl)
            pred_blocks.append(bid)
            pred_cars.append(cid)
            blk_votes[bid][ref_lbl] += 1
            car_votes[cid][ref_lbl] += 1

        if not true_labels:
            results[part_name] = {
                "status": "unknown",
                "n_items": 0,
                "weighted_block_purity": "unknown",
                "weighted_car_purity": "unknown",
                "car_clustering": compute_partition_clustering([], []),
                "block_dominant_label": {},
                "car_dominant_label": {},
            }
            continue

        blk_maj = sum(
            sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][1]
            for cnt in blk_votes.values()
        )
        car_maj = sum(
            sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][1]
            for cnt in car_votes.values()
        )
        block_dom = {
            b: sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            for b, cnt in sorted(blk_votes.items())
        }
        car_dom = {
            c: sorted(cnt.items(), key=lambda kv: (-kv[1], kv[0]))[0][0]
            for c, cnt in sorted(car_votes.items())
        }
        results[part_name] = {
            "status": "evaluated",
            "n_items": len(true_labels),
            "weighted_block_purity": round(blk_maj / len(true_labels), 6),
            "weighted_car_purity": round(car_maj / len(true_labels), 6),
            "car_clustering": compute_partition_clustering(true_labels, pred_cars),
            "block_dominant_label": block_dom,
            "car_dominant_label": car_dom,
        }
    return results


# ---------------------------------------------------------------------------
# 3. Multi-clade parsimony certified reference edge extraction
# ---------------------------------------------------------------------------


def directed_adjacencies_from_marker_orders(
    orders: Mapping[str, Mapping[str, Iterable[tuple[str, str]]]],
) -> dict[str, set[DirectedAdjacency]]:
    """Extract canonical signed marker adjacencies per extant species.

    ``orders`` maps ``species -> chrom -> [(marker_id, "+" | "-")]`` in physical
    chromosome order. Markers with unknown orientation are skipped without
    bridging across them.
    """
    by_sp: dict[str, set[DirectedAdjacency]] = {}
    for sp, chrs in sorted(orders.items()):
        adjs: set[DirectedAdjacency] = set()
        for seq_iter in chrs.values():
            seq = [(str(m), str(o)) for m, o in seq_iter]
            for (m1, o1), (m2, o2) in zip(seq, seq[1:]):
                if m1 == m2 or o1 not in {"+", "-"} or o2 not in {"+", "-"}:
                    continue
                e1: Extremity = (m1, "t" if o1 == "+" else "h")
                e2: Extremity = (m2, "h" if o2 == "+" else "t")
                adjs.add(canonical_directed_adjacency(e1, e2))
        by_sp[str(sp)] = adjs
    return by_sp


def certified_ancestral_marker_adjacencies(
    tree: TreeNode | str,
    species_adjacencies: Mapping[str, Iterable[DirectedAdjacency]],
    *,
    min_branches: int = 2,
    include_root: bool = False,
    enforce_degree_one: bool = True,
) -> dict[str, set[DirectedAdjacency]]:
    """Build conflict-free parsimony-certified ancestral marker adjacencies per internal node.

    For each internal node ``N``, partitions all tree leaves into the independent
    branches incident to ``N`` (each child clade plus the complement outgroup
    clade when non-empty). Any signed adjacency present on at least
    ``min_branches`` independent branches is ancestral under Dollo / 2-break
    parsimony without any paper-reconstruction leakage. When
    ``enforce_degree_one=True``, any adjacency incident to an extremity with
    degree ``> 1`` (caused by missing-marker shortcuts) is excluded so the
    certified reference graph is strictly linear / conflict-free.
    """
    if min_branches < 2:
        raise ValueError("min_branches must be >= 2 for multi-clade parsimony certification")
    tree_root = TreeNode.from_newick(tree) if isinstance(tree, str) else tree
    sp_adjs = {str(sp): set(adjs) for sp, adjs in species_adjacencies.items()}
    all_leaves = {lf.name for lf in tree_root.iter_leaves() if lf.name}

    certified: dict[str, set[DirectedAdjacency]] = {}
    for node in tree_root.traverse("preorder"):
        if node.is_leaf():
            continue
        if node.is_root() and not include_root:
            continue
        branch_sets: list[set[str]] = [
            {lf.name for lf in ch.iter_leaves() if lf.name}
            for ch in node.children
        ]
        node_leaves = set().union(*branch_sets) if branch_sets else set()
        outside = all_leaves - node_leaves
        if outside:
            branch_sets.append(outside)

        adj_branch_count: Counter[DirectedAdjacency] = Counter()
        for b_leaves in branch_sets:
            b_adjs: set[DirectedAdjacency] = set()
            for lf in b_leaves:
                b_adjs |= sp_adjs.get(lf, set())
            for adj in b_adjs:
                adj_branch_count[adj] += 1

        raw_cert = {adj for adj, cnt in adj_branch_count.items() if cnt >= min_branches}
        if enforce_degree_one:
            end_deg: Counter[Extremity] = Counter()
            for e1, e2 in raw_cert:
                end_deg[e1] += 1
                end_deg[e2] += 1
            certified[node.name] = {
                (e1, e2)
                for e1, e2 in raw_cert
                if end_deg[e1] == 1 and end_deg[e2] == 1
            }
        else:
            certified[node.name] = raw_cert
    return certified


def build_certified_components(
    certified_adjs: Iterable[DirectedAdjacency],
    *,
    prefix: str = "SEG",
) -> dict[str, str]:
    """Build deterministic non-branching connected components of certified adjacencies."""
    edges = list(certified_adjs)
    end_deg: Counter[Extremity] = Counter()
    for e1, e2 in edges:
        end_deg[e1] += 1
        end_deg[e2] += 1
    clean_edges = [
        (e1, e2) for e1, e2 in edges if end_deg[e1] == 1 and end_deg[e2] == 1
    ]
    nbrs: dict[str, set[str]] = defaultdict(set)
    nodes: set[str] = set()
    for (m1, _), (m2, _) in clean_edges:
        nbrs[m1].add(m2)
        nbrs[m2].add(m1)
        nodes.add(m1)
        nodes.add(m2)

    visited: set[str] = set()
    comps: list[list[str]] = []
    for m in sorted(nodes):
        if m in visited:
            continue
        stack = [m]
        comp: list[str] = []
        while stack:
            u = stack.pop()
            if u in visited:
                continue
            visited.add(u)
            comp.append(u)
            stack.extend(nbrs[u] - visited)
        comps.append(sorted(comp))

    comps.sort(key=lambda c: (-len(c), c[0]))
    width = max(2, len(str(len(comps))))
    comp_of: dict[str, str] = {}
    for idx, comp in enumerate(comps, start=1):
        cid = f"{prefix}{idx:0{width}d}"
        for m in comp:
            comp_of[m] = cid
    return comp_of


# ---------------------------------------------------------------------------
# 4. Inter-block adjacency projection, recall/precision & model-only typing
# ---------------------------------------------------------------------------


def project_certified_adjacencies(
    certified_adjs: Iterable[DirectedAdjacency],
    marker_dom_block: Mapping[str, str],
    marker_rel_ori_in_block: Mapping[str, str],
    *,
    block_to_car: Mapping[str, str] | None = None,
    marker_atom_ranks: Mapping[tuple[str, str], Iterable[float]] | None = None,
) -> dict:
    """Project certified marker adjacencies onto macroblocks and check within-block order fidelity."""
    ref_signed_inter: dict[DirectedAdjacency, list[str]] = defaultdict(list)
    ref_unsigned_inter: dict[frozenset[str], list[str]] = defaultdict(list)

    n_total = 0
    n_both_mapped = 0
    n_same_car = 0
    n_same_block = 0
    n_ori_ok = 0
    n_ori_conflict = 0
    n_ori_unknown = 0
    n_inter_total = 0
    n_inter_signed_unknown = 0

    for (m1, e1), (m2, e2) in sorted(certified_adjs):
        n_total += 1
        b1 = marker_dom_block.get(m1)
        b2 = marker_dom_block.get(m2)
        if not b1 or not b2:
            continue
        n_both_mapped += 1
        if block_to_car is not None and block_to_car.get(b1) == block_to_car.get(b2):
            n_same_car += 1
        if b1 == b2:
            n_same_block += 1
            r1 = marker_rel_ori_in_block.get(m1, "unknown")
            r2 = marker_rel_ori_in_block.get(m2, "unknown")
            ranks1 = list(marker_atom_ranks.get((m1, b1), ())) if marker_atom_ranks else []
            ranks2 = list(marker_atom_ranks.get((m2, b1), ())) if marker_atom_ranks else []
            if r1 in {"+", "-"} and r2 in {"+", "-"} and ranks1 and ranks2:
                eff_e1 = e1 if r1 == "+" else _flip_end(e1)
                eff_e2 = e2 if r2 == "+" else _flip_end(e2)
                med1 = statistics.median(ranks1)
                med2 = statistics.median(ranks2)
                if (
                    (eff_e1 == "t" and eff_e2 == "h" and med1 <= med2)
                    or (eff_e1 == "h" and eff_e2 == "t" and med1 >= med2)
                    or (med1 == med2 and eff_e1 != eff_e2)
                ):
                    n_ori_ok += 1
                else:
                    n_ori_conflict += 1
            else:
                n_ori_unknown += 1
            continue

        n_inter_total += 1
        pair_label = f"{m1}:{e1}~{m2}:{e2}"
        ref_unsigned_inter[frozenset((b1, b2))].append(pair_label)
        r1 = marker_rel_ori_in_block.get(m1, "unknown")
        r2 = marker_rel_ori_in_block.get(m2, "unknown")
        if r1 not in {"+", "-"} or r2 not in {"+", "-"}:
            n_inter_signed_unknown += 1
            continue
        be1: Extremity = (b1, e1 if r1 == "+" else _flip_end(e1))
        be2: Extremity = (b2, e2 if r2 == "+" else _flip_end(e2))
        ref_signed_inter[canonical_directed_adjacency(be1, be2)].append(pair_label)

    ori_eval = n_ori_ok + n_ori_conflict
    return {
        "ref_signed_inter": dict(ref_signed_inter),
        "ref_unsigned_inter": dict(ref_unsigned_inter),
        "n_certified_total": n_total,
        "n_certified_both_mapped": n_both_mapped,
        "n_certified_same_car": n_same_car if block_to_car is not None else "unknown",
        "certified_same_car_rate": (
            round(n_same_car / n_both_mapped, 6)
            if (block_to_car is not None and n_both_mapped > 0)
            else "unknown"
        ),
        "n_certified_same_block": n_same_block,
        "within_block_ori_ok": n_ori_ok,
        "within_block_ori_conflict": n_ori_conflict,
        "within_block_ori_unknown": n_ori_unknown,
        "within_block_ori_fidelity": (
            round(n_ori_ok / ori_eval, 6) if ori_eval > 0 else "unknown"
        ),
        "n_certified_inter_block_total": n_inter_total,
        "n_certified_inter_signed_unknown": n_inter_signed_unknown,
    }


def classify_model_only_edges(
    model_only_signed: Iterable[DirectedAdjacency],
    *,
    ref_unsigned_inter: Iterable[frozenset[str]] = (),
    block_dom_raw_racf: Mapping[str, str] | None = None,
    block_dom_curated_chr: Mapping[str, str] | None = None,
    extant_signed_by_blockpair: Mapping[DirectedAdjacency, Iterable[str]] | None = None,
    extant_unsigned_by_blockpair: Mapping[frozenset[str], Iterable[str]] | None = None,
    unassigned_labels: Iterable[str] = DEFAULT_UNASSIGNED_LABELS,
) -> tuple[dict[str, int], list[dict]]:
    """Type model-only edges into mutually exclusive diagnostic classes.

    Distinguishes chimeric cross-chromosome joins from orientation mismatches,
    within-RACF / within-curated-chromosome bridges, single-branch extant joins,
    and unmapped/ambiguous edges (Hard Rule #4).
    """
    ref_u = {frozenset(u) for u in ref_unsigned_inter}
    skip = {str(x) for x in unassigned_labels}
    counts: Counter[str] = Counter()
    rows: list[dict] = []

    def _known_label(mapping: Mapping[str, str] | None, bid: str) -> str | None:
        if mapping is None:
            return None
        val = mapping.get(bid)
        if val is None or str(val) in skip:
            return None
        return str(val)

    for adj in sorted(model_only_signed):
        b1, b2 = adj[0][0], adj[1][0]
        upair = frozenset((b1, b2))
        r1 = _known_label(block_dom_raw_racf, b1)
        r2 = _known_label(block_dom_raw_racf, b2)
        c1 = _known_label(block_dom_curated_chr, b1)
        c2 = _known_label(block_dom_curated_chr, b2)
        sp_signed = sorted(set(extant_signed_by_blockpair.get(adj, ()))) if extant_signed_by_blockpair else []
        sp_unsigned = sorted(set(extant_unsigned_by_blockpair.get(upair, ()))) if extant_unsigned_by_blockpair else []

        if upair in ref_u:
            cls = "orientation_mismatch_vs_reference"
        elif r1 is not None and r2 is not None and r1 == r2:
            cls = "within_same_raw_racf"
        elif c1 is not None and c2 is not None and c1 == c2:
            cls = "within_same_curated_chr"
        elif sp_signed:
            cls = "extant_signed_single_branch"
        elif sp_unsigned:
            cls = "extant_unsigned_single_branch"
        elif (c1 is not None and c2 is not None and c1 != c2) or (
            block_dom_curated_chr is None and r1 is not None and r2 is not None and r1 != r2
        ):
            cls = "chimeric_cross_chromosome"
        else:
            cls = "ambiguous_unmapped"

        counts[cls] += 1
        rows.append(
            {
                "adjacency": format_directed_adjacency(adj),
                "block1": b1,
                "block2": b2,
                "classification": cls,
                "b1_raw_racf": r1 if r1 is not None else "unknown",
                "b2_raw_racf": r2 if r2 is not None else "unknown",
                "b1_curated_chr": c1 if c1 is not None else "unknown",
                "b2_curated_chr": c2 if c2 is not None else "unknown",
                "extant_species": sp_signed or sp_unsigned,
            }
        )
    return dict(sorted(counts.items())), rows


def _ratio_or_unknown(num: int, den: int) -> float | str:
    return round(num / den, 6) if den > 0 else "unknown"


def _f1_or_unknown(rec: float | str, prec: float | str) -> float | str:
    if not isinstance(rec, float) or not isinstance(prec, float):
        return "unknown"
    return round(2.0 * rec * prec / (rec + prec), 6) if (rec + prec) > 0.0 else 0.0


def evaluate_block_adjacencies(
    ref_signed_inter: Iterable[DirectedAdjacency],
    ref_unsigned_inter: Iterable[frozenset[str]],
    model_signed: Iterable[DirectedAdjacency],
    model_unsigned: Iterable[frozenset[str]],
    *,
    is_directed: bool = True,
    block_dom_raw_racf: Mapping[str, str] | None = None,
    block_dom_curated_chr: Mapping[str, str] | None = None,
    extant_signed_by_blockpair: Mapping[DirectedAdjacency, Iterable[str]] | None = None,
    extant_unsigned_by_blockpair: Mapping[frozenset[str], Iterable[str]] | None = None,
) -> dict:
    """Compute signed & unsigned inter-block adjacency recall, precision, F1, and model-only typing."""
    ref_s = set(ref_signed_inter)
    ref_u = {frozenset(u) for u in ref_unsigned_inter}
    mod_s = set(model_signed) if is_directed else set()
    mod_u = {frozenset(u) for u in model_unsigned}

    u_shared = ref_u & mod_u
    u_ref_only = ref_u - mod_u
    u_mod_only = mod_u - ref_u
    u_rec = _ratio_or_unknown(len(u_shared), len(ref_u))
    u_prec = _ratio_or_unknown(len(u_shared), len(mod_u))
    u_f1 = _f1_or_unknown(u_rec, u_prec)

    if is_directed:
        s_shared = ref_s & mod_s
        s_ref_only = ref_s - mod_s
        s_mod_only = mod_s - ref_s
        s_rec = _ratio_or_unknown(len(s_shared), len(ref_s))
        s_prec = _ratio_or_unknown(len(s_shared), len(mod_s))
        s_f1 = _f1_or_unknown(s_rec, s_prec)
        # Orientation concordance among unsigned-matched edges that also have signed reference
        ref_u_with_sign = {frozenset((a[0][0], a[1][0])) for a in ref_s}
        comparable_u_shared = u_shared & ref_u_with_sign
        ori_conc = _ratio_or_unknown(len(s_shared), len(comparable_u_shared))
        mod_only_counts, mod_only_rows = classify_model_only_edges(
            s_mod_only,
            ref_unsigned_inter=ref_u,
            block_dom_raw_racf=block_dom_raw_racf,
            block_dom_curated_chr=block_dom_curated_chr,
            extant_signed_by_blockpair=extant_signed_by_blockpair,
            extant_unsigned_by_blockpair=extant_unsigned_by_blockpair,
        )
    else:
        s_shared = set()
        s_ref_only = set()
        s_mod_only = set()
        s_rec = "unknown"
        s_prec = "unknown"
        s_f1 = "unknown"
        ori_conc = "unknown"
        mod_only_counts = {}
        mod_only_rows = []

    return {
        "mode": "directed" if is_directed else "undirected",
        "n_signed_reference": len(ref_s),
        "n_signed_model": len(mod_s) if is_directed else "unknown",
        "n_signed_shared": len(s_shared) if is_directed else "unknown",
        "n_signed_reference_only": len(s_ref_only) if is_directed else "unknown",
        "n_signed_model_only": len(s_mod_only) if is_directed else "unknown",
        "signed_recall": s_rec,
        "signed_precision": s_prec,
        "signed_f1": s_f1,
        "n_unsigned_reference": len(ref_u),
        "n_unsigned_model": len(mod_u),
        "n_unsigned_shared": len(u_shared),
        "n_unsigned_reference_only": len(u_ref_only),
        "n_unsigned_model_only": len(u_mod_only),
        "unsigned_recall": u_rec,
        "unsigned_precision": u_prec,
        "unsigned_f1": u_f1,
        "orientation_concordance": ori_conc,
        "model_only_signed_breakdown": mod_only_counts,
        "model_only_signed_edges": mod_only_rows,
    }


# ---------------------------------------------------------------------------
# 5. Graph invariant checker
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class GraphInvariantReport:
    """Audit report for ancestral node CAR/adjacency graph invariants."""

    node_id: str
    mode: str  # "directed" | "undirected" | "unknown"
    status: str  # "valid" | "invalid" | "not_applicable_undirected" | "unknown"
    is_valid: bool
    car_edge_mismatch: int | str
    n_car: int
    n_main_car: int
    n_singleton_car: int
    n_blocks_placed: int
    n_proposed_adjacencies: int | str
    n_accepted_adjacencies: int | str
    n_car_implied_edges: int | str
    max_extremity_degree: int | str
    n_degree_violations: int | str
    degree_violation_extremities: tuple[str, ...]
    n_car_block_duplicates: int
    n_state_view_block_mismatch: int | str
    n_ambiguous: int | str
    n_adjacency_conflicts: int | str
    violations: tuple[str, ...]

    def to_dict(self) -> dict:
        out = asdict(self)
        out["degree_violation_extremities"] = list(self.degree_violation_extremities)
        out["violations"] = list(self.violations)
        return out


def check_node_graph_invariants(
    state: Any,
    node: Any | None = None,
) -> GraphInvariantReport:
    """Verify CAR-vs-adjacency symmetry, extremity degrees, and ambiguity metadata.

    Never encodes unevaluable/undirected fields as magic ``-1`` or empty strings
    (Hard Rule #4): undirected legacy states carry ``mode="undirected"``,
    ``status="not_applicable_undirected"``, and ``car_edge_mismatch="unknown"``.
    """
    node_id = str(getattr(state, "node", None) or getattr(node, "node_id", "unknown"))
    oriented_chrs = list(getattr(state, "oriented_chromosomes", ()) or ())
    directed_adjs_raw = getattr(state, "directed_adjacencies", None)
    directed_adjs: set[DirectedAdjacency] = set(directed_adjs_raw or ())
    undirected_chrs = list(getattr(state, "chromosomes", ()) or ())
    is_directed = bool(directed_adjs) or bool(oriented_chrs)

    raw_amb = getattr(node, "n_ambiguous", None) if node is not None else getattr(state, "n_ambiguous", None)
    n_ambiguous: int | str = int(raw_amb) if raw_amb is not None else "unknown"
    conflicts = getattr(state, "adjacency_conflicts", None)
    n_conflicts: int | str = len(conflicts) if conflicts is not None else "unknown"

    # CAR block multiplicity & state-vs-view alignment
    if node is not None:
        view_chrs = [[str(b) for b in ch.msu_order] for ch in node.chromosomes]
    elif oriented_chrs:
        view_chrs = [[str(b) for b, _ in och] for och in oriented_chrs]
    else:
        view_chrs = [[str(b) for b in ch] for ch in undirected_chrs]

    n_car = len(view_chrs)
    n_main_car = sum(1 for ch in view_chrs if len(ch) >= 2)
    n_singleton_car = sum(1 for ch in view_chrs if len(ch) == 1)
    flat_blocks = [b for ch in view_chrs for b in ch]
    unique_blocks = set(flat_blocks)
    n_dups = len(flat_blocks) - len(unique_blocks)

    state_view_mismatch: int | str = "unknown"
    if node is not None:
        if oriented_chrs:
            state_blocks = {str(b) for och in oriented_chrs for b, _ in och}
        else:
            state_blocks = {str(b) for ch in undirected_chrs for b in ch}
        state_view_mismatch = len(state_blocks ^ unique_blocks)

    violations: list[str] = []
    if n_dups > 0:
        violations.append(f"duplicate_car_blocks:{n_dups}")
    if isinstance(state_view_mismatch, int) and state_view_mismatch > 0:
        violations.append(f"state_view_block_mismatch:{state_view_mismatch}")

    if not is_directed:
        if not undirected_chrs and n_car == 0:
            mode = "unknown"
            status = "unknown"
            is_valid = len(violations) == 0
        else:
            mode = "undirected"
            status = "invalid" if violations else "not_applicable_undirected"
            is_valid = len(violations) == 0
        return GraphInvariantReport(
            node_id=node_id,
            mode=mode,
            status=status,
            is_valid=is_valid,
            car_edge_mismatch="unknown",
            n_car=n_car,
            n_main_car=n_main_car,
            n_singleton_car=n_singleton_car,
            n_blocks_placed=len(unique_blocks),
            n_proposed_adjacencies="unknown",
            n_accepted_adjacencies="unknown",
            n_car_implied_edges="unknown",
            max_extremity_degree="unknown",
            n_degree_violations="unknown",
            degree_violation_extremities=(),
            n_car_block_duplicates=n_dups,
            n_state_view_block_mismatch=state_view_mismatch,
            n_ambiguous=n_ambiguous,
            n_adjacency_conflicts=n_conflicts,
            violations=tuple(violations),
        )

    car_edges: set[DirectedAdjacency] = set()
    for och in oriented_chrs:
        for (b1, o1), (b2, o2) in zip(och, och[1:]):
            if o1 not in {"+", "-"} or o2 not in {"+", "-"}:
                violations.append(f"invalid_orientation_in_car:{b1}:{o1}~{b2}:{o2}")
                continue
            e1: Extremity = (str(b1), "t" if o1 == "+" else "h")
            e2: Extremity = (str(b2), "h" if o2 == "+" else "t")
            car_edges.add(canonical_directed_adjacency(e1, e2))

    mismatch = len(car_edges ^ directed_adjs)
    if mismatch > 0:
        violations.append(f"car_edge_mismatch:{mismatch}")

    end_deg: Counter[Extremity] = Counter()
    for e1, e2 in directed_adjs:
        end_deg[e1] += 1
        end_deg[e2] += 1
    max_deg = max(end_deg.values(), default=0)
    deg_viols = tuple(
        sorted(f"{b}:{end}(deg={d})" for (b, end), d in end_deg.items() if d > 1)
    )
    if deg_viols:
        violations.append(f"extremity_degree_violation:{len(deg_viols)}")

    proposed_raw = getattr(state, "proposed_directed_adjacencies", None)
    n_proposed: int | str = len(proposed_raw) if proposed_raw is not None else len(directed_adjs)

    is_valid = len(violations) == 0
    return GraphInvariantReport(
        node_id=node_id,
        mode="directed",
        status="valid" if is_valid else "invalid",
        is_valid=is_valid,
        car_edge_mismatch=mismatch,
        n_car=n_car,
        n_main_car=n_main_car,
        n_singleton_car=n_singleton_car,
        n_blocks_placed=len(unique_blocks),
        n_proposed_adjacencies=n_proposed,
        n_accepted_adjacencies=len(directed_adjs),
        n_car_implied_edges=len(car_edges),
        max_extremity_degree=max_deg,
        n_degree_violations=len(deg_viols),
        degree_violation_extremities=deg_viols,
        n_car_block_duplicates=n_dups,
        n_state_view_block_mismatch=state_view_mismatch,
        n_ambiguous=n_ambiguous,
        n_adjacency_conflicts=n_conflicts,
        violations=tuple(violations),
    )


# ---------------------------------------------------------------------------
# 6. Model gene-occurrence loader (literal text labels, pandas-free)
# ---------------------------------------------------------------------------


def load_model_gene_occurrences(
    result: Any,
    run_dir: str | Path,
) -> tuple[dict[tuple[str, str], list[dict]], dict[str, dict[str, int]]]:
    """Load gene occurrences with block/atom and canonical within-atom column ranks.

    Older ``atoms.tsv`` files lack an explicit canonical-column field. For those
    files the deterministic atomization rule is recovered from the longest
    per-instance ``column_ids`` sequences and their reverse complements.
    """
    atom_to_block = {
        str(atom_id): str(rec["msu_id"])
        for rec in result.msus
        for atom_id in rec["atom_ids"]
    }
    atom_rank = {
        str(rec["msu_id"]): {str(atom_id): rank for rank, atom_id in enumerate(rec["atom_ids"])}
        for rec in result.msus
    }
    atoms_path = Path(run_dir) / "atoms.tsv"
    with atoms_path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    rows_by_atom: dict[str, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        rows_by_atom[str(row["atom_id"])].append(row)

    def collapsed(values: list[str]) -> tuple[str, ...]:
        out = []
        for value in values:
            if not out or out[-1] != value:
                out.append(value)
        return tuple(out)

    canonical_columns: dict[str, tuple[str, ...]] = {}
    for aid, atom_rows in rows_by_atom.items():
        explicit = next(
            (
                tuple(json.loads(row["canonical_column_ids"]))
                for row in atom_rows
                if row.get("canonical_column_ids")
            ),
            (),
        )
        if explicit:
            canonical_columns[aid] = explicit
            continue
        lineages = [
            collapsed([str(cid) for cid in json.loads(row.get("column_ids") or "[]")])
            for row in atom_rows
        ]
        lineages = [lineage for lineage in lineages if lineage]
        if not lineages:
            canonical_columns[aid] = ()
            continue
        longest = max(len(lineage) for lineage in lineages)
        candidates = []
        for lineage in lineages:
            if len(lineage) == longest:
                candidates.extend((lineage, lineage[::-1]))
        canonical_columns[aid] = min(candidates)

    column_rank = {
        aid: {cid: rank for rank, cid in enumerate(columns)}
        for aid, columns in canonical_columns.items()
    }
    occ: dict[tuple[str, str], list[dict]] = defaultdict(list)
    for row in rows:
        aid = str(row["atom_id"])
        bid = atom_to_block.get(aid, "unknown")
        ori = str(row.get("orientation") or "unknown")
        genes = json.loads(row["genes"])
        columns = [str(cid) for cid in json.loads(row.get("column_ids") or "[]")]
        for index, g_pair in enumerate(genes):
            cid = columns[index] if index < len(columns) else None
            rank = column_rank.get(aid, {}).get(cid) if cid is not None else None
            occ[(str(g_pair[0]), str(g_pair[1]))].append(
                {
                    "atom_id": aid,
                    "block_id": bid,
                    "orientation": ori,
                    "instance_id": str(row.get("instance_id") or "unknown"),
                    "column_id": cid if cid is not None else "unknown",
                    "column_rank": rank,
                    "atom_n_columns": len(canonical_columns.get(aid, ())),
                }
            )
    return dict(occ), atom_rank


def split_d3_channels(
    d3_1: float,
    d3_2: float,
    d3_3: float,
    *,
    ri_total_raw: float,
    ri_max: float = 88.0,
    d3_1_max: float = 12.0,
    d3_2_max: float = 5.0,
    d3_3_max: float = 8.0,
    d2_parsimony_pts: float = 0.0,
    d2_parsimony_max: float = 0.0,
    d3_3_source: str = "published_external_reference",
) -> dict[str, Any]:
    """Split D3 into model-internal parsimony consistency and independent external reference.

    Benchmarks that construct ancestral marker-order reference edges via
    :func:`certified_ancestral_marker_adjacencies` (parsimony/Dollo on the same
    species tree and extant gene orders) share modeling assumptions with
    parsimony reconstructors on ``D3_1`` and ``D3_2``. This helper separates:

    1. ``model_internal_parsimony_consistency`` (``D3_1 + D3_2``, max 17.0);
    2. ``independent_reference`` (``D3_3``, max 8.0, checked against published
       ancestral chromosomes or parsimony-free extant synteny);
    3. ``RI_100_independent_d3_only`` (renormalized RI_100 removing parsimony
       ``D3_1 + D3_2``);
    4. ``RI_100_strict_parsimony_free`` (renormalized RI_100 removing ALL
       ``certified_ancestral_marker_adjacencies`` / ``build_certified_components``
       sub-items across both D2 and D3).
    """
    cons_score = float(d3_1) + float(d3_2)
    cons_max = float(d3_1_max) + float(d3_2_max)
    ind_d3_score = float(d3_3)
    ind_d3_max = float(d3_3_max)
    ri_ind_d3_max = max(0.0, float(ri_max) - cons_max)
    ri_ind_d3_raw = float(ri_total_raw) - cons_score
    ri_ind_d3_100 = (100.0 * ri_ind_d3_raw / ri_ind_d3_max) if ri_ind_d3_max > 0 else 0.0

    ri_strict_max = max(0.0, float(ri_max) - cons_max - float(d2_parsimony_max))
    ri_strict_raw = float(ri_total_raw) - cons_score - float(d2_parsimony_pts)
    ri_strict_100 = (100.0 * ri_strict_raw / ri_strict_max) if ri_strict_max > 0 else 0.0

    return {
        "model_internal_parsimony_consistency": {
            "score": round(cons_score, 2),
            "max": round(cons_max, 2),
            "pct": round(100.0 * cons_score / cons_max, 2) if cons_max > 0 else 0.0,
            "items": ["D3_1", "D3_2"],
            "provenance": "certified_ancestral_marker_adjacencies (parsimony/Dollo on extant marker orders)",
        },
        "independent_reference": {
            "score": round(ind_d3_score, 2),
            "max": round(ind_d3_max, 2),
            "pct": round(100.0 * ind_d3_score / ind_d3_max, 2) if ind_d3_max > 0 else 0.0,
            "items": ["D3_3"],
            "provenance": d3_3_source,
        },
        "RI_100_independent_d3_only": round(ri_ind_d3_100, 2),
        "RI_max_independent_d3_only": round(ri_ind_d3_max, 2),
        "RI_100_strict_parsimony_free": round(ri_strict_100, 2),
        "RI_max_strict_parsimony_free": round(ri_strict_max, 2),
        "d2_parsimony_excluded_pts": round(float(d2_parsimony_pts), 2),
        "d2_parsimony_excluded_max": round(float(d2_parsimony_max), 2),
    }


__all__ = [
    "DEFAULT_UNASSIGNED_LABELS",
    "GraphInvariantReport",
    "adjusted_rand_index",
    "build_certified_components",
    "certified_ancestral_marker_adjacencies",
    "check_node_graph_invariants",
    "classify_model_only_edges",
    "compute_block_species_purity",
    "compute_dual_reference_purity",
    "compute_partition_clustering",
    "directed_adjacencies_from_marker_orders",
    "evaluate_block_adjacencies",
    "extract_leaf_block_orientations",
    "extract_leaf_block_sequences",
    "format_directed_adjacency",
    "homogeneity_completeness",
    "infer_marker_block_relative_orientations",
    "load_model_gene_occurrences",
    "project_certified_adjacencies",
    "split_d3_channels",
]
