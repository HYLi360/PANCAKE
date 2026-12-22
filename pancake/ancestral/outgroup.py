#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Shared outgroup identification and positive-only corroboration helpers (ARCHITECTURE §2.6)."""

from __future__ import annotations

import json
import statistics
from collections import defaultdict
from collections.abc import Iterable, Mapping, Sequence, Set as AbstractSet
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

from pancake.adjacency.spanning import (
    FusionMarker,
    load_bed_genes,
    spanning_hits,
    spanning_index,
)
from pancake.ancestral.skeleton import _read_tsv
from pancake.family.epoch import PloidyModel
from pancake.multigenome._io import resolve_output_path
from pancake.sim.tree import TreeNode

Extremity = tuple[str, str]
DirectedJoin = tuple[Extremity, Extremity]


def _canonical_join(e1: Extremity, e2: Extremity) -> DirectedJoin:
    n1 = (str(e1[0]), str(e1[1]))
    n2 = (str(e2[0]), str(e2[1]))
    return (n1, n2) if n1 <= n2 else (n2, n1)


@dataclass(frozen=True)
class MultiOutgroupPolarizationConfig:
    """Parameters for clade-aware multi-outgroup adjacency polarization (ARCHITECTURE §2.6).

    Enforces Hard Rule #4 (missing outgroup hits stay ``unknown``, never voting
    against observed corroboration) and Hard Rule #7 (competing orientations or
    conflicting extremity partners within ``conflict_margin_ratio`` stay
    explicitly ambiguous instead of being forced closed).
    """

    min_supporting_outgroups: int = 1
    min_supporting_clades: int = 1
    voting_mode: str = "clade"  # "clade" | "genome"
    conflict_margin_ratio: float = 0.70
    check_extremity_conflicts: bool = True
    distance_decay: float = 1.0
    min_anchor_support: int = 0

    def __post_init__(self) -> None:
        if self.min_supporting_outgroups < 1:
            raise ValueError("min_supporting_outgroups must be >= 1")
        if self.min_supporting_clades < 1:
            raise ValueError("min_supporting_clades must be >= 1")
        if self.voting_mode not in {"clade", "genome"}:
            raise ValueError("voting_mode must be 'clade' or 'genome'")
        if not 0.0 < self.conflict_margin_ratio <= 1.0:
            raise ValueError("conflict_margin_ratio must be in (0, 1]")
        if not 0.0 < self.distance_decay <= 1.0:
            raise ValueError("distance_decay must be in (0, 1]")
        if self.min_anchor_support < 0:
            raise ValueError("min_anchor_support must be >= 0")


@dataclass(frozen=True)
class OutgroupJoinPolarization:
    """Auditable polarization outcome for one candidate directed adjacency."""

    directed_join: DirectedJoin
    status: str
    supporting_outgroups: tuple[str, ...]
    supporting_clades: tuple[str, ...]
    vote_weight: float
    runner_up_weight: float = 0.0
    competing_joins: tuple[DirectedJoin, ...] = ()
    conflict_reasons: tuple[str, ...] = ()
    n_seed_genomes: int = 0
    min_flank_anchors: int | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "directed_join": [
                [self.directed_join[0][0], self.directed_join[0][1]],
                [self.directed_join[1][0], self.directed_join[1][1]],
            ],
            "status": self.status,
            "supporting_outgroups": list(self.supporting_outgroups),
            "supporting_clades": list(self.supporting_clades),
            "vote_weight": round(self.vote_weight, 6),
            "runner_up_weight": round(self.runner_up_weight, 6),
            "competing_joins": [
                [[cj[0][0], cj[0][1]], [cj[1][0], cj[1][1]]]
                for cj in self.competing_joins
            ],
            "conflict_reasons": list(self.conflict_reasons),
            "n_seed_genomes": self.n_seed_genomes,
            "min_flank_anchors": (
                self.min_flank_anchors
                if self.min_flank_anchors is not None
                else "unknown"
            ),
        }


@dataclass
class MultiOutgroupPolarizationResult:
    """Complete deterministic output of multi-outgroup adjacency polarization."""

    target_node: str
    outgroup_clades: list[dict[str, Any]]
    assessed_outgroups: tuple[str, ...]
    unassessed_outgroups: tuple[str, ...]
    accepted_joins: tuple[DirectedJoin, ...]
    accepted_by_outgroup: dict[str, tuple[DirectedJoin, ...]]
    ambiguous_joins: list[OutgroupJoinPolarization]
    below_quorum_joins: list[OutgroupJoinPolarization]
    decisions: list[OutgroupJoinPolarization]
    summary: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "target_node": self.target_node,
            "outgroup_clades": [
                {
                    "clade_id": str(c["clade_id"]),
                    "step_depth": int(c["step_depth"]),
                    "leaves": list(c["leaves"]),
                }
                for c in self.outgroup_clades
            ],
            "assessed_outgroups": list(self.assessed_outgroups),
            "unassessed_outgroups": list(self.unassessed_outgroups),
            "accepted_joins": [
                [[j[0][0], j[0][1]], [j[1][0], j[1][1]]] for j in self.accepted_joins
            ],
            "accepted_by_outgroup": {
                og: [[[j[0][0], j[0][1]], [j[1][0], j[1][1]]] for j in joins]
                for og, joins in sorted(self.accepted_by_outgroup.items())
            },
            "ambiguous_joins": [d.to_dict() for d in self.ambiguous_joins],
            "below_quorum_joins": [d.to_dict() for d in self.below_quorum_joins],
            "decisions": [d.to_dict() for d in self.decisions],
            "summary": dict(self.summary),
        }


def node_relative_outgroup_clades(
    tree: TreeNode,
    target_node: str,
    genomes: AbstractSet[str],
    *,
    excluded_genomes: AbstractSet[str] = frozenset(),
) -> list[dict[str, Any]]:
    """Return independent outgroup clades ordered from proximal to distal relative to ``target_node``.

    Walks upward from ``target_node`` to the root of ``tree``; at each ancestor
    ``step_depth`` (1 = immediate sister clade, 2 = next deeper outgroup, ...),
    each sibling subtree containing at least one observed genome in
    ``genomes - excluded_genomes`` becomes an independent outgroup clade.
    """
    target_str = str(target_node)
    allowed = {str(g) for g in genomes} - {str(g) for g in excluded_genomes}
    parent_of: dict[TreeNode, TreeNode | None] = {tree: None}
    found: TreeNode | None = None
    for node in tree.traverse("preorder"):
        if str(node.name) == target_str:
            found = node
        for ch in node.children:
            parent_of[ch] = node
    if found is None:
        raise ValueError(f"target_node {target_str!r} not found in species tree")

    clades: list[dict[str, Any]] = []
    cur = found
    step = 0
    while parent_of.get(cur) is not None:
        par = parent_of[cur]
        assert par is not None
        step += 1
        step_items: list[tuple[tuple[str, ...], str]] = []
        for sib in par.children:
            if sib is cur:
                continue
            leaves = tuple(
                sorted(
                    str(n.name)
                    for n in sib.traverse("preorder")
                    if n.is_leaf() and str(n.name) in allowed
                )
            )
            if leaves:
                clade_name = str(sib.name) if sib.name else f"step{step}_{leaves[0]}"
                step_items.append((leaves, clade_name))
        step_items.sort(key=lambda item: (item[0], item[1]))
        for leaves, clade_name in step_items:
            clades.append(
                {
                    "clade_id": clade_name,
                    "step_depth": step,
                    "leaves": leaves,
                }
            )
        cur = par
    return clades


def polarize_multi_outgroup_adjacencies(
    directed_joins_by_outgroup: Mapping[str, Iterable[DirectedJoin]],
    *,
    spanning_hits_list: Iterable[Mapping[str, Any]] | None = None,
    tree: TreeNode | None = None,
    target_node: str | None = None,
    outgroup_clades: Sequence[Mapping[str, Any]] | None = None,
    all_outgroups: Iterable[str] | None = None,
    unassessed_outgroups: Iterable[str] | None = None,
    config: MultiOutgroupPolarizationConfig | None = None,
) -> MultiOutgroupPolarizationResult:
    """Polarize candidate directed adjacencies across multiple outgroups with clade voting.

    Design invariants:
    - **Clade independence**: Outgroups within the same sister clade (e.g.,
      *Arachis duranensis* + *A. ipaensis*) share one clade vote rather than
      outvoting an independent deeper outgroup (e.g., *Prunus persica*) 2-to-1.
      Internal disagreement within one clade splits that clade's vote
      proportionally across the competing orientations/partners it supports.
    - **``absent`` != ``unknown`` (Hard Rule #4)**: Outgroups with no spanning
      evidence for a candidate join remain unassessed/unknown and never cast a
      negative vote against outgroups that positively corroborate the join.
    - **No forced closure (Hard Rule #7)**: Competing orientations for the same
      block pair or competing partners on the same block extremity within
      ``config.conflict_margin_ratio`` remain explicitly ambiguous.
    - **Genome-name permutation invariance & determinism (Hard Rule #3)**:
      Decisions depend only on vote weights, clade structure, and exact ties;
      ties are never broken by alphabetical genome or block names.
    """
    cfg = config or MultiOutgroupPolarizationConfig()
    norm_by_og: dict[str, set[DirectedJoin]] = {}
    for raw_og, raw_joins in directed_joins_by_outgroup.items():
        og = str(raw_og)
        cleaned: set[DirectedJoin] = set()
        for j in raw_joins:
            da = _canonical_join((j[0][0], j[0][1]), (j[1][0], j[1][1]))
            if da[0][0] != da[1][0]:
                cleaned.add(da)
        norm_by_og[og] = cleaned

    unassessed_set = {str(g) for g in (unassessed_outgroups or ())}
    observed_ogs = set(norm_by_og)
    if all_outgroups is not None:
        observed_ogs |= {str(g) for g in all_outgroups}
    observed_ogs |= unassessed_set
    assessed_ogs = tuple(sorted(observed_ogs - unassessed_set))
    unassessed_sorted = tuple(sorted(unassessed_set))

    # Resolve independent outgroup clades.
    resolved_clades: list[dict[str, Any]] = []
    if outgroup_clades is not None:
        for idx, rec in enumerate(outgroup_clades, start=1):
            leaves = tuple(sorted({str(g) for g in rec.get("leaves", ()) if str(g) in observed_ogs}))
            if leaves:
                resolved_clades.append(
                    {
                        "clade_id": str(rec.get("clade_id") or f"clade_{idx}"),
                        "step_depth": max(1, int(rec.get("step_depth", 1))),
                        "leaves": leaves,
                    }
                )
    elif tree is not None and target_node is not None:
        tree_clades = node_relative_outgroup_clades(tree, target_node, observed_ogs)
        covered: set[str] = set()
        for rec in tree_clades:
            leaves = tuple(g for g in rec["leaves"] if g in observed_ogs)
            if leaves:
                resolved_clades.append(
                    {
                        "clade_id": str(rec["clade_id"]),
                        "step_depth": int(rec["step_depth"]),
                        "leaves": leaves,
                    }
                )
                covered.update(leaves)
        for extra in sorted(observed_ogs - covered):
            resolved_clades.append({"clade_id": extra, "step_depth": 1, "leaves": (extra,)})
    else:
        for og in sorted(observed_ogs):
            resolved_clades.append({"clade_id": og, "step_depth": 1, "leaves": (og,)})

    og_to_clade: dict[str, tuple[str, int]] = {}
    for rec in resolved_clades:
        cid = str(rec["clade_id"])
        depth = int(rec["step_depth"])
        for g in rec["leaves"]:
            og_to_clade[g] = (cid, depth)
    for og in sorted(observed_ogs):
        og_to_clade.setdefault(og, (og, 1))

    # Optional seed-genome and flanking-anchor statistics from spanning hits.
    seeds_by_join: dict[DirectedJoin, set[str]] = defaultdict(set)
    flank_mins_by_join: dict[DirectedJoin, list[int]] = defaultdict(list)
    if spanning_hits_list is not None:
        for hit in spanning_hits_list:
            raw_da = hit.get("directed_join")
            if raw_da is None:
                continue
            da = _canonical_join((raw_da[0][0], raw_da[0][1]), (raw_da[1][0], raw_da[1][1]))
            if da[0][0] == da[1][0]:
                continue
            sg = hit.get("seed_genome")
            if sg is not None:
                seeds_by_join[da].add(str(sg))
            la = hit.get("left_anchors")
            ra = hit.get("right_anchors")
            if la is not None and ra is not None:
                flank_mins_by_join[da].append(min(int(la), int(ra)))

    # Collect per-join supporting outgroups and clades.
    join_ogs: dict[DirectedJoin, set[str]] = defaultdict(set)
    for og, joins in sorted(norm_by_og.items()):
        if og in unassessed_set:
            continue
        for da in joins:
            join_ogs[da].add(og)

    if not join_ogs:
        summary = {
            "target_node": str(target_node) if target_node is not None else "unknown",
            "config": asdict(cfg),
            "n_assessed_outgroups": len(assessed_ogs),
            "n_unassessed_outgroups": len(unassessed_sorted),
            "n_outgroup_clades": len(resolved_clades),
            "n_candidate_joins": 0,
            "n_accepted_joins": 0,
            "n_ambiguous_joins": 0,
            "n_below_quorum_joins": 0,
            "status_counts": {},
        }
        return MultiOutgroupPolarizationResult(
            target_node=str(target_node) if target_node is not None else "unknown",
            outgroup_clades=resolved_clades,
            assessed_outgroups=assessed_ogs,
            unassessed_outgroups=unassessed_sorted,
            accepted_joins=(),
            accepted_by_outgroup={og: () for og in assessed_ogs},
            ambiguous_joins=[],
            below_quorum_joins=[],
            decisions=[],
            summary=summary,
        )

    def _compute_weights(candidate_group: list[DirectedJoin]) -> dict[DirectedJoin, float]:
        """Compute order-independent vote weights across a competing candidate set."""
        weights: dict[DirectedJoin, float] = {da: 0.0 for da in candidate_group}
        if cfg.voting_mode == "genome":
            for da in candidate_group:
                w = 0.0
                for og in join_ogs[da]:
                    _, depth = og_to_clade[og]
                    w += cfg.distance_decay ** (depth - 1)
                weights[da] = w
            return weights
        # Clade mode: each independent clade contributes at most `decay ** (depth - 1)`.
        # If multiple genomes in the same clade support competing candidates in
        # `candidate_group`, that clade's weight splits proportionally across the
        # candidates supported by its voting members (missing members stay unknown).
        clade_votes: dict[str, dict[DirectedJoin, int]] = defaultdict(lambda: defaultdict(int))
        clade_depth: dict[str, int] = {}
        for da in candidate_group:
            for og in join_ogs[da]:
                cid, depth = og_to_clade[og]
                clade_votes[cid][da] += 1
                clade_depth[cid] = depth
        for cid, counts in clade_votes.items():
            total_c = sum(counts.values())
            if total_c <= 0:
                continue
            c_weight = cfg.distance_decay ** (clade_depth[cid] - 1)
            for da, cnt in counts.items():
                weights[da] += c_weight * (cnt / total_c)
        return weights

    def _join_clades(da: DirectedJoin) -> tuple[str, ...]:
        return tuple(sorted({og_to_clade[og][0] for og in join_ogs[da]}))

    def _join_min_flank(da: DirectedJoin) -> int | None:
        vals = flank_mins_by_join.get(da)
        if not vals:
            return None
        return int(round(statistics.median(vals)))

    # Step 1: Resolve orientation conflicts per unordered block pair `{b1, b2}`.
    by_pair: dict[frozenset[str], list[DirectedJoin]] = defaultdict(list)
    for da in sorted(join_ogs):
        by_pair[frozenset((da[0][0], da[1][0]))].append(da)

    pair_winners: dict[DirectedJoin, float] = {}
    pair_tied: set[DirectedJoin] = set()
    pair_runner_up: dict[DirectedJoin, float] = {}
    decisions_map: dict[DirectedJoin, OutgroupJoinPolarization] = {}

    for _pair, cands in sorted(by_pair.items(), key=lambda kv: tuple(sorted(kv[0]))):
        weights = _compute_weights(cands)
        if len(cands) == 1:
            da = cands[0]
            pair_winners[da] = weights[da]
            pair_runner_up[da] = 0.0
            continue
        ranked = sorted(cands, key=lambda d: (-weights[d], d))
        top_w = weights[ranked[0]]
        sec_w = weights[ranked[1]]
        is_tie = sec_w >= cfg.conflict_margin_ratio * top_w - 1e-12
        if is_tie:
            for da in ranked:
                pair_tied.add(da)
                others = tuple(o for o in ranked if o != da)
                other_max = max(weights[o] for o in others)
                decisions_map[da] = OutgroupJoinPolarization(
                    directed_join=da,
                    status="ambiguous_pair_conflict",
                    supporting_outgroups=tuple(sorted(join_ogs[da])),
                    supporting_clades=_join_clades(da),
                    vote_weight=weights[da],
                    runner_up_weight=other_max,
                    competing_joins=others,
                    conflict_reasons=("outgroup_pair_orientation_tie",),
                    n_seed_genomes=len(seeds_by_join.get(da, ())),
                    min_flank_anchors=_join_min_flank(da),
                )
        else:
            winner = ranked[0]
            pair_winners[winner] = top_w
            pair_runner_up[winner] = sec_w
            for loser in ranked[1:]:
                decisions_map[loser] = OutgroupJoinPolarization(
                    directed_join=loser,
                    status="ambiguous_pair_conflict",
                    supporting_outgroups=tuple(sorted(join_ogs[loser])),
                    supporting_clades=_join_clades(loser),
                    vote_weight=weights[loser],
                    runner_up_weight=top_w,
                    competing_joins=(winner,),
                    conflict_reasons=("outvoted_pair_orientation",),
                    n_seed_genomes=len(seeds_by_join.get(loser, ())),
                    min_flank_anchors=_join_min_flank(loser),
                )

    # Step 2: Order-independent extremity-level degree-1 conflict check.
    # Include pair-tied joins when contesting an extremity so a third minority
    # partner cannot slip through uncontested on an already-ambiguous extremity.
    ext_rejected: dict[DirectedJoin, tuple[list[DirectedJoin], float, str]] = {}
    if cfg.check_extremity_conflicts and pair_winners:
        by_ext: dict[Extremity, list[DirectedJoin]] = defaultdict(list)
        for da in sorted(set(pair_winners) | pair_tied):
            by_ext[da[0]].append(da)
            by_ext[da[1]].append(da)
        for _ext, inc in sorted(by_ext.items()):
            if len(inc) < 2:
                continue
            ext_weights = _compute_weights(inc)
            ranked = sorted(inc, key=lambda d: (-ext_weights[d], d))
            top_w = ext_weights[ranked[0]]
            sec_w = ext_weights[ranked[1]]
            is_tie = sec_w >= cfg.conflict_margin_ratio * top_w - 1e-12
            if is_tie:
                for da in ranked:
                    if da not in pair_winners:
                        continue
                    others = [o for o in ranked if o != da]
                    other_max = max(ext_weights[o] for o in others)
                    prev = ext_rejected.get(da)
                    if prev is None or other_max > prev[1]:
                        ext_rejected[da] = (others, other_max, "outgroup_extremity_partner_tie")
            else:
                winner = ranked[0]
                if winner in pair_winners:
                    pair_runner_up[winner] = max(pair_runner_up.get(winner, 0.0), sec_w)
                for loser in ranked[1:]:
                    if loser not in pair_winners:
                        continue
                    prev = ext_rejected.get(loser)
                    if prev is None or top_w > prev[1]:
                        ext_rejected[loser] = ([winner], top_w, "outvoted_extremity_partner")

    # Step 3: Quorum & anchor gating on remaining conflict-free winners.
    accepted_set: set[DirectedJoin] = set()
    for da in sorted(pair_winners):
        ogs = tuple(sorted(join_ogs[da]))
        clades = _join_clades(da)
        n_seeds = len(seeds_by_join.get(da, ()))
        med_flank = _join_min_flank(da)
        w = pair_winners[da]
        ru_w = pair_runner_up.get(da, 0.0)

        if da in ext_rejected:
            others, comp_w, reason = ext_rejected[da]
            decisions_map[da] = OutgroupJoinPolarization(
                directed_join=da,
                status="ambiguous_extremity_conflict",
                supporting_outgroups=ogs,
                supporting_clades=clades,
                vote_weight=w,
                runner_up_weight=comp_w,
                competing_joins=tuple(sorted(set(others))),
                conflict_reasons=(reason,),
                n_seed_genomes=n_seeds,
                min_flank_anchors=med_flank,
            )
            continue

        quorum_reasons: list[str] = []
        if len(ogs) < cfg.min_supporting_outgroups:
            quorum_reasons.append("below_min_supporting_outgroups")
        if len(clades) < cfg.min_supporting_clades:
            quorum_reasons.append("below_min_supporting_clades")
        if quorum_reasons:
            decisions_map[da] = OutgroupJoinPolarization(
                directed_join=da,
                status="insufficient_quorum",
                supporting_outgroups=ogs,
                supporting_clades=clades,
                vote_weight=w,
                runner_up_weight=ru_w,
                conflict_reasons=tuple(quorum_reasons),
                n_seed_genomes=n_seeds,
                min_flank_anchors=med_flank,
            )
            continue

        if cfg.min_anchor_support > 0 and (med_flank is None or med_flank < cfg.min_anchor_support):
            decisions_map[da] = OutgroupJoinPolarization(
                directed_join=da,
                status="below_anchor_threshold",
                supporting_outgroups=ogs,
                supporting_clades=clades,
                vote_weight=w,
                runner_up_weight=ru_w,
                conflict_reasons=(
                    "anchor_support_unknown"
                    if med_flank is None
                    else "below_min_anchor_support",
                ),
                n_seed_genomes=n_seeds,
                min_flank_anchors=med_flank,
            )
            continue

        status = (
            "multi_outgroup_consensus"
            if (len(ogs) >= 2 or len(clades) >= 2)
            else "single_outgroup_supported"
        )
        decisions_map[da] = OutgroupJoinPolarization(
            directed_join=da,
            status=status,
            supporting_outgroups=ogs,
            supporting_clades=clades,
            vote_weight=w,
            runner_up_weight=ru_w,
            n_seed_genomes=n_seeds,
            min_flank_anchors=med_flank,
        )
        accepted_set.add(da)

    decisions = [decisions_map[da] for da in sorted(decisions_map)]
    ambiguous = [
        d
        for d in decisions
        if d.status in {"ambiguous_pair_conflict", "ambiguous_extremity_conflict"}
    ]
    below_quorum = [
        d for d in decisions if d.status in {"insufficient_quorum", "below_anchor_threshold"}
    ]
    accepted_sorted = tuple(sorted(accepted_set))
    accepted_by_og: dict[str, tuple[DirectedJoin, ...]] = {
        og: tuple(sorted(da for da in norm_by_og.get(og, ()) if da in accepted_set))
        for og in assessed_ogs
    }
    status_counts: dict[str, int] = {}
    for d in decisions:
        status_counts[d.status] = status_counts.get(d.status, 0) + 1

    summary = {
        "target_node": str(target_node) if target_node is not None else "unknown",
        "config": asdict(cfg),
        "n_assessed_outgroups": len(assessed_ogs),
        "n_unassessed_outgroups": len(unassessed_sorted),
        "n_outgroup_clades": len(resolved_clades),
        "n_candidate_joins": len(decisions),
        "n_accepted_joins": len(accepted_sorted),
        "n_multi_outgroup_consensus": status_counts.get("multi_outgroup_consensus", 0),
        "n_single_outgroup_supported": status_counts.get("single_outgroup_supported", 0),
        "n_ambiguous_joins": len(ambiguous),
        "n_below_quorum_joins": len(below_quorum),
        "status_counts": dict(sorted(status_counts.items())),
    }
    return MultiOutgroupPolarizationResult(
        target_node=str(target_node) if target_node is not None else "unknown",
        outgroup_clades=resolved_clades,
        assessed_outgroups=assessed_ogs,
        unassessed_outgroups=unassessed_sorted,
        accepted_joins=accepted_sorted,
        accepted_by_outgroup=accepted_by_og,
        ambiguous_joins=ambiguous,
        below_quorum_joins=below_quorum,
        decisions=decisions,
        summary=summary,
    )


def _basal_outgroup_leaves(tree: TreeNode, genomes: set[str]) -> list[str]:
    """Identify basal outgroup leaves attached directly to or as the smallest basal clade of ``tree``.

    Unified with :meth:`pancake.multigenome.tree.SpeciesTree.basal_outgroup_leaves`
    and :func:`pancake.multigenome.pairing._basal_outgroup_leaves`:
    - Filters tree leaves to observed ``genomes`` before counting.
    - Requires at least 2 remaining ingroup leaves.
    - Accepts a unique direct basal leaf, a 1-2 leaf strictly-smaller basal clade
      (e.g. 2-leaf Sauropsida), or a strongly asymmetric multi-leaf basal clade
      (``len(small) >= 3``, ``len(second) >= 3 * len(small)``, and
      ``len(small) <= max(4, total_obs // 4)``).
    """
    root_children = tree.children
    if len(root_children) < 2:
        return []
    ch_leaves = [
        (c, [n.name for n in c.traverse("preorder") if n.is_leaf() and n.name in genomes])
        for c in root_children
    ]
    ch_leaves = [(c, lvs) for c, lvs in ch_leaves if lvs]
    if len(ch_leaves) < 2:
        return []
    total_obs = sum(len(lvs) for _, lvs in ch_leaves)
    direct = [(c, lvs) for c, lvs in ch_leaves if c.is_leaf()]
    if len(direct) == 1:
        cand = direct[0][1]
        return cand if total_obs - len(cand) >= 2 else []
    if len(direct) > 1:
        return []
    clades = sorted(ch_leaves, key=lambda item: (len(item[1]), item[0].name))
    small = clades[0][1]
    second = clades[1][1]
    if total_obs - len(small) < 2:
        return []
    if len(small) <= 2 and len(small) < len(second):
        return small
    if (
        len(small) >= 3
        and len(second) >= 3 * len(small)
        and len(small) <= max(4, total_obs // 4)
    ):
        return small
    return []


def _resolve_outgroup_leaves(
    tree: TreeNode,
    genomes: set[str],
    explicit_outgroups: Iterable[str] | None = None,
) -> tuple[list[str], str]:
    """Resolve basal outgroups from explicit user overrides or conservative tree inference.

    Returns ``(outgroup_list, mode)`` where ``mode`` is:
    - ``"explicit"`` when a non-empty ``explicit_outgroups`` list is given;
    - ``"disabled"`` when ``explicit_outgroups`` is explicitly empty (``--no-outgroup``);
    - ``"auto"`` when ``explicit_outgroups is None`` (falls back to :func:`_basal_outgroup_leaves`).
    """
    if explicit_outgroups is not None:
        requested = sorted({str(g) for g in explicit_outgroups if str(g)})
        unknown = sorted(set(requested) - set(genomes))
        if unknown:
            raise ValueError(
                f"explicit outgroup genome(s) absent from panel: {unknown} "
                f"(available: {sorted(genomes)})"
            )
        if not requested:
            return [], "disabled"
        if len(genomes) - len(requested) < 2:
            raise ValueError(
                f"explicit outgroups {requested} leave fewer than 2 ingroup genomes"
            )
        return requested, "explicit"
    return _basal_outgroup_leaves(tree, genomes), "auto"


def _stem_outgroup_sisters(
    tree: TreeNode,
    genomes: set[str],
    *,
    explicit_outgroups: Iterable[str] | None = None,
) -> dict[str, set[str]]:
    """Map each basal stem outgroup leaf to the sister clade leaves it can arbitrate.

    When ``explicit_outgroups`` is provided:
    - an empty iterable disables stem-outgroup arbitration (returns ``{}``);
    - a non-empty iterable pairs each declared outgroup against all non-outgroup leaves.
    """
    if explicit_outgroups is not None:
        resolved, _mode = _resolve_outgroup_leaves(tree, genomes, explicit_outgroups)
        if not resolved:
            return {}
        sister = genomes - set(resolved)
        return {og: set(sister) for og in resolved}
    stem: dict[str, set[str]] = {}
    node = tree
    while True:
        ch_leaves = [
            (ch, [n.name for n in ch.traverse("preorder") if n.is_leaf() and n.name in genomes])
            for ch in node.children
        ]
        ch_leaves = [(ch, lvs) for ch, lvs in ch_leaves if lvs]
        if len(ch_leaves) != 2:
            break
        (c_small, l_small), (c_big, l_big) = sorted(
            ch_leaves, key=lambda item: (len(item[1]), item[0].name)
        )
        small_is_asym_stem = (
            (len(l_small) <= 2 and len(l_big) >= 4 and len(l_big) >= 2 * len(l_small))
            or (
                len(l_small) >= 3
                and len(l_big) >= 3 * len(l_small)
                and len(l_small) <= max(4, (len(l_small) + len(l_big)) // 4)
            )
        )
        if small_is_asym_stem:
            for og in l_small:
                stem[og] = set(l_big)
            node = c_big
            continue
        if not stem and len(l_small) <= 2 and len(l_small) < len(l_big) and len(l_big) >= 2:
            for og in l_small:
                stem[og] = set(l_big)
        break
    if not stem:
        basal = _basal_outgroup_leaves(tree, genomes)
        if basal:
            sister = genomes - set(basal)
            for og in basal:
                stem[og] = set(sister)
    return stem


def _signed_extremity_corroborated_pairs(
    root_dir: Path,
    fam_to_block: dict[str, str],
) -> dict | None:
    """Load exact signed-extremity transitions from ``adjacency_plain/extremity_transitions.tsv``.

    Returns ``None`` when the upstream export is absent (never fabricates
    corroboration).  Otherwise returns:
    - ``multi_genome_pairs``: ``{frozenset({B_a, B_b}): set_of_genomes}`` for
      cross-block pairs sharing at least one exact ``(atom_a:end, atom_b:end)``
      transition across >=2 genomes;
    - ``directed_atom_joins``: ``{genome: set[((atom_a, end_a), (atom_b, end_b))]}``
      of canonical directed extremity transitions observed in each genome.
    """
    path = resolve_output_path(root_dir / "adjacency_plain" / "extremity_transitions.tsv")
    if path is None:
        return None
    multi_genome_pairs: dict[frozenset[str], set[str]] = defaultdict(set)
    directed_atom_joins: dict[str, set[tuple[tuple[str, str], tuple[str, str]]]] = defaultdict(set)
    for row in _read_tsv(path):
        end_a, end_b = row.get("end_a", ""), row.get("end_b", "")
        if ":" not in end_a or ":" not in end_b:
            continue
        fa, ea = end_a.split(":", 1)
        fb, eb = end_b.split(":", 1)
        gs = {g.strip() for g in row.get("support_genomes", "").split(",") if g.strip()}
        if not gs:
            continue
        canon = min(((fa, ea), (fb, eb)), ((fb, eb), (fa, ea)))
        for g in gs:
            directed_atom_joins[g].add(canon)
        ma, mb = fam_to_block.get(fa), fam_to_block.get(fb)
        if ma and mb and ma != mb and len(gs) >= 2:
            multi_genome_pairs[frozenset((ma, mb))].update(gs)
    return {
        "multi_genome_pairs": dict(multi_genome_pairs),
        "directed_atom_joins": dict(directed_atom_joins),
    }


def _spanning_outgroup_corroboration(
    spanning_coll_dir: Path,
    atoms: list[dict[str, str]],
    fam_to_block: dict[str, str],
    valid_by_loc: dict[tuple[str, str], set[str]],
    candidate_pairs: set[frozenset[str]],
    outgroup_genomes: set[str],
    *,
    flank_genes: int = 50,
    min_genes_per_side: int = 5,
    block_ori_by_loc: dict[tuple[str, str], dict[str, str]] | None = None,
    seed_genomes_by_outgroup: dict[str, set[str]] | None = None,
    require_phase_adjacency: bool = False,
    max_phase_jump: int = 50,
    bed_dirs: Sequence[Path] | None = None,
    genome_genes: Mapping[str, AbstractSet[str]] | None = None,
    tree: TreeNode | None = None,
    target_node: str | None = None,
    polarization_config: MultiOutgroupPolarizationConfig | None = None,
) -> tuple[set[frozenset[str]], dict]:
    """Arbitrate candidate cross-block joins via ``pancake.adjacency.spanning`` (-fd).

    Builds a ``FusionMarker`` (up to ``flank_genes`` per side) from the genes of
    adjacent block runs in ingroup genomes and tests whether any outgroup ``.coll``
    block spans both flanks.  When ``block_ori_by_loc`` is supplied, each marker
    retains its exact canonical signed-extremity join ``((b1, e1), (b2, e2))``
    (a single collinear block spanning both flanks preserves that exact join on
    either strand).  Strictly positive-only: ``status != 'shared'`` is recorded
    as unknown and never vetoes ingroup consensus.
    """
    if not candidate_pairs or not outgroup_genomes or not spanning_coll_dir.is_dir():
        return set(), {"status": "skipped", "corroborated_pairs": []}
    allowed_seeds = (
        {og: set(s) - {og} for og, s in seed_genomes_by_outgroup.items()}
        if seed_genomes_by_outgroup is not None
        else None
    )
    seed_pool = (
        {g for s in allowed_seeds.values() for g in s}
        if allowed_seeds is not None
        else None
    )
    by_loc: dict[tuple[str, str], list[tuple[int, int, str, list[str]]]] = defaultdict(list)
    for row in atoms:
        g, c = row["genome"], row["chromosome"]
        if seed_pool is not None:
            if g not in seed_pool:
                continue
        elif g in outgroup_genomes:
            continue
        mid = fam_to_block.get(row["atom_id"], "unknown")
        if mid == "unknown" or mid not in valid_by_loc.get((g, c), set()):
            continue
        raw_genes = row.get("genes", "")
        if not raw_genes:
            continue
        try:
            genes = [
                str(item[1]) if isinstance(item, (list, tuple)) and len(item) >= 2 else str(item)
                for item in json.loads(raw_genes)
            ]
        except Exception:
            continue
        if genes:
            by_loc[(g, c)].append((int(row["start_order"]), int(row["end_order"]), mid, genes))

    markers: dict[str, FusionMarker] = {}
    marker_to_pair: dict[str, frozenset[str]] = {}
    marker_to_dir: dict[str, tuple[tuple[str, str], tuple[str, str]]] = {}
    for (g, c), entries in sorted(by_loc.items()):
        entries.sort(key=lambda x: (x[0], x[1]))
        runs: list[tuple[str, list[str]]] = []
        for _, _, mid, genes in entries:
            if runs and runs[-1][0] == mid:
                runs[-1][1].extend(genes)
            else:
                runs.append((mid, list(genes)))
        ori_map = block_ori_by_loc.get((g, c), {}) if block_ori_by_loc is not None else {}
        tot_genes: dict[str, int] = defaultdict(int)
        first_idx: dict[str, int] = {}
        last_idx: dict[str, int] = {}
        for i, (mid, gs) in enumerate(runs):
            tot_genes[mid] += len(gs)
            first_idx.setdefault(mid, i)
            last_idx[mid] = i
        for idx in range(len(runs) - 1):
            m1, g1 = runs[idx]
            m2, g2 = runs[idx + 1]
            pair = frozenset((m1, m2))
            if m1 == m2 or pair not in candidate_pairs:
                continue
            if block_ori_by_loc is not None and (
                idx != last_idx[m1]
                or idx + 1 != first_idx[m2]
                or len(g1) * 2 < tot_genes[m1]
                or len(g2) * 2 < tot_genes[m2]
            ):
                continue
            left_f = frozenset(g1[-flank_genes:])
            right_f = frozenset(g2[:flank_genes])
            if len(left_f) < min_genes_per_side or len(right_f) < min_genes_per_side:
                continue
            mk_id = f"{g}:{c}:{idx}:{min(m1, m2)}~{max(m1, m2)}"
            markers[mk_id] = FusionMarker(mk_id, g, left_f, right_f, cut_chromosome=c)
            marker_to_pair[mk_id] = pair
            if m1 in ori_map and m2 in ori_map:
                e1 = (m1, "t" if ori_map[m1] == "+" else "h")
                e2 = (m2, "h" if ori_map[m2] == "+" else "t")
                marker_to_dir[mk_id] = (e1, e2) if e1 <= e2 else (e2, e1)

    if not markers:
        return set(), {"status": "no_markers", "corroborated_pairs": []}

    gene_index = spanning_index(markers)
    seed_genomes = sorted({mk.seed_genome for mk in markers.values()})
    resolved_genome_genes: dict[str, AbstractSet[str]] = (
        dict(genome_genes) if genome_genes is not None else {}
    )
    if bed_dirs:
        needed_beds: dict[str, Path] = {}
        for g in sorted(set(outgroup_genomes) | set(seed_genomes)):
            if g in resolved_genome_genes:
                continue
            for bd in bed_dirs:
                cand_bed = Path(bd) / f"{g}.bed"
                if cand_bed.is_file():
                    needed_beds[g] = cand_bed
                    break
        if needed_beds:
            resolved_genome_genes.update(load_bed_genes(needed_beds))
    corrob: set[frozenset[str]] = set()
    # Per (outgroup, unordered_pair): count distinct seed genomes supporting each directed join
    dir_votes_by_og_pair: dict[
        tuple[str, frozenset[str]],
        dict[tuple[tuple[str, str], tuple[str, str]], set[str]],
    ] = defaultdict(lambda: defaultdict(set))
    hit_details: list[dict] = []
    n_coll_used = 0
    coll_seeds_by_og: dict[str, set[str]] = {og: set() for og in sorted(outgroup_genomes)}
    for sg in seed_genomes:
        for og in sorted(outgroup_genomes):
            if sg == og:
                continue
            if allowed_seeds is not None and sg not in allowed_seeds.get(og, set()):
                continue
            cand = None
            for p in (spanning_coll_dir / f"{sg}__{og}.coll", spanning_coll_dir / f"{og}__{sg}.coll"):
                if p.is_file():
                    cand = p
                    break
            if cand is None:
                continue
            n_coll_used += 1
            coll_seeds_by_og[og].add(sg)
            hits, _ = spanning_hits(
                cand, sg, og, markers, gene_index, min_genes_per_side,
                require_phase_adjacency=require_phase_adjacency,
                max_phase_jump=max_phase_jump,
                query_genes=resolved_genome_genes.get(og),
                seed_genes=resolved_genome_genes.get(sg),
            )
            for hit in hits:
                if hit.status == "shared" or (require_phase_adjacency and hit.status == "phase_block"):
                    pair = marker_to_pair[hit.marker]
                    corrob.add(pair)
                    da = marker_to_dir.get(hit.marker)
                    if da is not None:
                        dir_votes_by_og_pair[(og, pair)][da].add(sg)
                    detail = {
                        "pair": sorted(pair),
                        "seed_genome": hit.seed_genome,
                        "outgroup": hit.query_genome,
                        "left_anchors": hit.left_anchors,
                        "right_anchors": hit.right_anchors,
                    }
                    if da is not None:
                        detail["directed_join"] = [[da[0][0], da[0][1]], [da[1][0], da[1][1]]]
                    hit_details.append(detail)
    # Resolve at most one strict-majority directed orientation per (outgroup, block pair);
    # tied directed orientations stay unresolved (Hard Rule #7).
    corrob_dir_by_og: dict[str, set[tuple[tuple[str, str], tuple[str, str]]]] = defaultdict(set)
    for (og, _pair), votes in sorted(
        dir_votes_by_og_pair.items(), key=lambda kv: (kv[0][0], tuple(sorted(kv[0][1])))
    ):
        ranked = sorted(votes.items(), key=lambda kv: (-len(kv[1]), kv[0]))
        if len(ranked) >= 2 and len(ranked[0][1]) == len(ranked[1][1]):
            continue
        corrob_dir_by_og[og].add(ranked[0][0])
    corrob_dir_all = sorted({da for das in corrob_dir_by_og.values() for da in das})
    outgroups_without_coll = [og for og in sorted(outgroup_genomes) if not coll_seeds_by_og[og]]
    spanning_warnings = [
        f"spanning_coverage_warning: outgroup {og!r} has 0 spanning .coll files against its sister seed genomes"
        for og in outgroups_without_coll
    ]
    multi_outgroup_audit: dict[str, Any] | None = None
    if polarization_config is not None:
        pol_res = polarize_multi_outgroup_adjacencies(
            corrob_dir_by_og,
            spanning_hits_list=hit_details,
            tree=tree,
            target_node=target_node,
            all_outgroups=outgroup_genomes,
            unassessed_outgroups=outgroups_without_coll,
            config=polarization_config,
        )
        corrob_dir_all = list(pol_res.accepted_joins)
        corrob_dir_by_og = defaultdict(
            set,
            {
                og: set(joins)
                for og, joins in pol_res.accepted_by_outgroup.items()
                if joins
            },
        )
        # Keep unordered corroborated pairs consistent with polarized directed joins
        # whenever block orientations were supplied.
        if block_ori_by_loc is not None:
            corrob = {frozenset((da[0][0], da[1][0])) for da in corrob_dir_all}
        multi_outgroup_audit = pol_res.to_dict()

    audit_out: dict[str, Any] = {
        "status": "evaluated" if n_coll_used else "no_outgroup_coll",
        "outgroups_tested": sorted(outgroup_genomes),
        "n_markers_tested": len(markers),
        "n_coll_files": n_coll_used,
        "coll_seeds_by_outgroup": {og: sorted(s) for og, s in sorted(coll_seeds_by_og.items())},
        "outgroups_without_coll": outgroups_without_coll,
        "spanning_coverage_warnings": spanning_warnings,
        "min_genes_per_side": min_genes_per_side,
        "require_phase_adjacency": require_phase_adjacency,
        "max_phase_jump": max_phase_jump,
        "corroborated_pairs": sorted("~".join(sorted(p)) for p in corrob),
        "corroborated_directed": [
            [[da[0][0], da[0][1]], [da[1][0], da[1][1]]] for da in corrob_dir_all
        ],
        "corroborated_directed_by_outgroup": {
            og: [[[da[0][0], da[0][1]], [da[1][0], da[1][1]]] for da in sorted(das)]
            for og, das in sorted(corrob_dir_by_og.items())
        },
        "hits": hit_details,
    }
    if multi_outgroup_audit is not None:
        audit_out["multi_outgroup_polarization"] = multi_outgroup_audit
    return corrob, audit_out


def _scope_panel_ploidy(resolved_ploidy: Path | None, ploidy_model, panel_root_name: str):
    """Drop WGD events whose child_node is the panel root when running a panel subset view."""
    if resolved_ploidy is None or not ploidy_model:
        return resolved_ploidy, ploidy_model, None
    in_scope = [e for e in ploidy_model.events if e.child_node != panel_root_name]
    dropped = [e for e in ploidy_model.events if e.child_node == panel_root_name]
    if not dropped:
        return resolved_ploidy, ploidy_model, None
    note = {
        "reason": "child_node_is_panel_root",
        "dropped_events": [
            {
                "event": e.event,
                "parent_node": e.parent_node,
                "child_node": e.child_node,
                "copies": e.copies,
            }
            for e in dropped
        ],
    }
    if not in_scope:
        return None, None, note
    return resolved_ploidy, PloidyModel(tuple(in_scope)), note


__all__ = [
    "DirectedJoin",
    "Extremity",
    "MultiOutgroupPolarizationConfig",
    "MultiOutgroupPolarizationResult",
    "OutgroupJoinPolarization",
    "_basal_outgroup_leaves",
    "_resolve_outgroup_leaves",
    "_scope_panel_ploidy",
    "_signed_extremity_corroborated_pairs",
    "_spanning_outgroup_corroboration",
    "_stem_outgroup_sisters",
    "node_relative_outgroup_clades",
    "polarize_multi_outgroup_adjacencies",
]
