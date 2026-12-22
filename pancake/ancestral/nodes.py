#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Per-node ancestral karyotype reconstruction over a species tree (ARCHITECTURE §2.6)."""

from __future__ import annotations

import csv
import logging
from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
import statistics

from pancake.family.epoch import PloidyModel, load_ploidy_annotations
from pancake.sim.tree import TreeNode

logger = logging.getLogger(__name__)


Extremity = tuple[str, str]  # (block_id, "h" | "t")
DirectedAdjacency = tuple[Extremity, Extremity]


def canonical_directed_adjacency(e1: Extremity, e2: Extremity) -> DirectedAdjacency:
    """Canonical ordering of an undirected join between two signed extremities."""
    return (e1, e2) if e1 <= e2 else (e2, e1)


def _oriented_chromosome_adjacency_multiplicities(
    chromosomes: list[list[tuple[str, str]]],
) -> dict[DirectedAdjacency, int]:
    joins: Counter[DirectedAdjacency] = Counter()
    for chrom in chromosomes:
        for (b1, o1), (b2, o2) in zip(chrom, chrom[1:]):
            if b1 == b2 or o1 not in ("+", "-") or o2 not in ("+", "-"):
                continue
            e1 = (b1, "t" if o1 == "+" else "h")
            e2 = (b2, "h" if o2 == "+" else "t")
            joins[canonical_directed_adjacency(e1, e2)] += 1
    return dict(joins)


def _oriented_chromosome_adjacencies(
    chromosomes: list[list[tuple[str, str]]],
) -> set[DirectedAdjacency]:
    return set(_oriented_chromosome_adjacency_multiplicities(chromosomes))


def directed_adjacencies_from_oriented(
    oriented_karyotypes: dict[str, list[list[tuple[str, str]]]],
) -> dict[str, set[DirectedAdjacency]]:
    """Extract canonical signed-extremity joins from oriented leaf chromosomes."""
    return {
        genome: _oriented_chromosome_adjacencies(chroms)
        for genome, chroms in oriented_karyotypes.items()
    }


def directed_adjacency_multiplicities_from_oriented(
    oriented_karyotypes: dict[str, list[list[tuple[str, str]]]],
) -> dict[str, dict[DirectedAdjacency, int]]:
    """Extract canonical signed-extremity join multiplicities from oriented leaf chromosomes."""
    return {
        genome: _oriented_chromosome_adjacency_multiplicities(chroms)
        for genome, chroms in oriented_karyotypes.items()
    }


@dataclass
class NodeState:
    node: str
    chromosomes: list[list[str]]
    adjacencies: set[frozenset[str]]
    copy_counts: dict[str, int] = field(default_factory=dict)
    families: set[str] = field(default_factory=set)
    multiplicity: int = 1
    oriented_chromosomes: list[list[tuple[str, str]]] = field(default_factory=list)
    directed_adjacencies: set[DirectedAdjacency] = field(default_factory=set)
    proposed_directed_adjacencies: set[DirectedAdjacency] = field(default_factory=set)
    adjacency_conflicts: list[dict] = field(default_factory=list)
    directed_adjacency_multiplicities: dict[DirectedAdjacency, int] = field(default_factory=dict)
    proposed_directed_adjacency_multiplicities: dict[DirectedAdjacency, int] = field(default_factory=dict)


@dataclass
class BranchEvent:
    parent: str
    child: str
    kind: str  # fusion | fission | family_loss | wgd
    families: list[str]
    detail: str = ""


@dataclass
class NodesResult:
    root: str
    nodes: dict[str, NodeState]
    events: list[BranchEvent]
    ambiguous_branches: list[dict] = field(default_factory=list)
    unused_annotations: list[str] = field(default_factory=list)
    unassessed_characters: list[dict] = field(default_factory=list)
    coupled_rct_resolutions: list[dict] = field(default_factory=list)
    adjacency_conflicts: list[dict] = field(default_factory=list)


def _leaves(node: TreeNode) -> list[str]:
    return [n.name for n in node.traverse("preorder") if not n.children]


def _collapse_per_chrom(per_chrom: dict[tuple[str, str], list[tuple[int, str]]]) -> dict[str, list[list[str]]]:
    karyotypes: dict[str, list[list[str]]] = defaultdict(list)
    for (genome, _), placed in sorted(per_chrom.items()):
        comp: list[str] = []
        for _, key in sorted(placed):
            if not comp or comp[-1] != key:
                comp.append(key)
        if comp:
            karyotypes[genome].append(comp)
    return dict(karyotypes)


def leaf_karyotypes(composition: dict[str, list[str]]) -> dict[str, list[list[str]]]:
    per_chrom: dict[tuple[str, str], list[tuple[int, str]]] = defaultdict(list)
    for locus_key, keys in composition.items():
        g, _, c = locus_key.partition(":")
        per_chrom[(g, c) if c else (locus_key, "")].extend(enumerate(keys))
    return _collapse_per_chrom(per_chrom)


def leaf_karyotypes_from_segments(segments_rows: list[dict]) -> dict[str, list[list[str]]]:
    per_chrom: dict[tuple[str, str], list[tuple[int, str]]] = defaultdict(list)
    for row in segments_rows:
        if row.get("family_id") and row.get("status") in ("present", "partial"):
            per_chrom[(row["genome"], row["chromosome"])].append((int(row["start_order"]), str(row["family_id"])))
    return _collapse_per_chrom(per_chrom)


def _adjacency_set(compositions: list[list[str]]) -> set[frozenset[str]]:
    return {frozenset((a, b)) for comp in compositions for a, b in zip(comp, comp[1:]) if a != b}


def _adjacency_multiset(compositions: list[list[str]]) -> dict[frozenset[str], int]:
    return dict(Counter(frozenset((a, b)) for comp in compositions for a, b in zip(comp, comp[1:]) if a != b))


def _families_of(compositions: list[list[str]]) -> set[str]:
    return {k for comp in compositions for k in comp}


def _copy_counts(compositions: list[list[str]]) -> dict[str, int]:
    return dict(Counter(k for comp in compositions for k in comp))


def _resolve_wgd_annotations(wgd_annotations: PloidyModel | str | Path | Iterable[str] | None) -> dict[str, int]:
    if wgd_annotations is None:
        return {}
    if isinstance(wgd_annotations, PloidyModel):
        events = wgd_annotations.events
    elif isinstance(wgd_annotations, (str, Path)):
        events = load_ploidy_annotations(wgd_annotations).events
    else:
        return {str(name): 2 for name in wgd_annotations}
    annotated: dict[str, int] = {}
    for ev in events:
        if ev.copies > annotated.get(ev.child_node, -1):
            annotated[ev.child_node] = ev.copies
    return annotated


def _sankoff(
    root: TreeNode,
    leaf_states: dict[str, bool | None],
    tiebreak: bool = False,
    dollo_tiebreak: bool = False,
    tied_nodes_out: set[str] | None = None,
    strict_true_pref_out: set[str] | None = None,
    gain_cost: int = 1,
    loss_cost: int = 1,
    branch_length_scaling: bool = False,
) -> tuple[dict[str, bool], list[dict]]:
    """Parsimony for one binary character (absent != unknown).

    With ``gain_cost == loss_cost == 1`` this is standard symmetric unit-cost
    Sankoff.  With ``gain_cost > loss_cost`` (e.g. Pass-2 Dollo ``2:1``),
    re-creating an adjacency independently costs more than losing an existing
    one, while root ``True`` carries a ``gain_cost - loss_cost`` origin prior
    so unpolarized two-child splits never close without outgroup support.

    ``branch_length_scaling`` is opt-in (default ``False``, preserving H7 and
    frozen unweighted parsimony baselines).  When explicitly enabled on a tree
    with non-uniform positive ``node.dist`` values, longer branches carry a
    boundedly lower loss cost (``[0.5, 2.0]`` around the median branch length)
    so losses on long branches are less penalized than losses on short stems.
    """
    loss_scale: dict[str, float] = {}
    use_bl = False
    if branch_length_scaling:
        pos_dists = [
            float(n.dist)
            for n in root.traverse("preorder")
            if n is not root and float(n.dist) > 0.0
        ]
        if pos_dists and (max(pos_dists) - min(pos_dists)) > 1e-12:
            d_med = float(statistics.median(pos_dists))
            if d_med > 0.0:
                use_bl = True
                for n in root.traverse("preorder"):
                    if n is root:
                        continue
                    d_val = float(n.dist)
                    if d_val > 0.0:
                        raw = 1.0 / (0.5 + 0.5 * (d_val / d_med))
                        loss_scale[n.name] = min(2.0, max(0.5, raw))
                    else:
                        loss_scale[n.name] = 1.0

    eps = 1e-9 if use_bl else 0
    cost: dict[str, dict[bool, int | float]] = {}
    has_true: dict[str, bool] = {}
    has_assessed: dict[str, bool] = {}

    def _edge_loss(nid: str) -> int | float:
        return loss_cost * loss_scale[nid] if use_bl else loss_cost

    def downward(node: TreeNode) -> None:
        if not node.children:
            st = leaf_states.get(node.name, False)
            if st is None:
                cost[node.name], has_true[node.name], has_assessed[node.name] = {True: 0, False: 0}, False, False
            else:
                lc = _edge_loss(node.name) if node is not root else loss_cost
                cost[node.name] = {True: 0 if st else lc, False: 0 if not st else gain_cost}
                has_true[node.name], has_assessed[node.name] = bool(st), True
            return
        for ch in node.children:
            downward(ch)
        has_true[node.name] = any(has_true[c.name] for c in node.children)
        has_assessed[node.name] = any(has_assessed[c.name] for c in node.children)
        cost[node.name] = {
            True: sum(min(cost[c.name][True], cost[c.name][False] + _edge_loss(c.name)) for c in node.children),
            False: sum(min(cost[c.name][False], cost[c.name][True] + gain_cost) for c in node.children),
        }

    downward(root)
    if strict_true_pref_out is not None:
        for nid, c in cost.items():
            if c[True] + eps < c[False]:
                strict_true_pref_out.add(nid)
    resolved: dict[str, bool] = {}
    ambiguous: list[dict] = []

    def _multi_subtree(node: TreeNode, *, allow_descend: bool = True) -> bool:
        ac = [c for c in node.children if has_assessed[c.name]]
        if len(ac) >= 2:
            return sum(has_true[c.name] for c in ac) >= 2
        if allow_descend and len(ac) == 1:
            return _multi_subtree(ac[0], allow_descend=True)
        return False

    def choose(node: TreeNode, state: bool) -> None:
        resolved[node.name] = state
        for ch in node.children:
            if not ch.children:
                obs = leaf_states.get(ch.name, False)
                choose(ch, state if obs is None else obs)
                continue
            sw_cost = _edge_loss(ch.name) if state else gain_cost
            keep, switch = cost[ch.name][state], cost[ch.name][not state] + sw_cost
            if keep + eps < switch:
                cs = state
                if tied_nodes_out is not None and not cs and abs(cost[ch.name][True] - cost[ch.name][False]) <= eps:
                    tied_nodes_out.add(ch.name)
            elif switch + eps < keep:
                cs = not state
            else:
                c_states = {o for o in (leaf_states.get(lf, False) for lf in _leaves(ch)) if o is not None}
                # An internal node with only one assessed child (e.g. sister is an
                # unassessed/censored extreme scaffold) cannot claim independent
                # multi-subtree support by recursing into its sole assessed child.
                dollo_ok = dollo_tiebreak and (
                    has_true[ch.name] if state else _multi_subtree(ch, allow_descend=False)
                )
                if state and c_states == {True}:
                    cs = True
                elif tiebreak or dollo_ok:
                    cs = True
                else:
                    cs = False if state else state
                    if tied_nodes_out is not None and not cs:
                        tied_nodes_out.add(ch.name)
                if len(c_states) == 2 and not (tiebreak or dollo_ok):
                    ambiguous.append({"parent": node.name, "child": ch.name, "parent_state": state})
            choose(ch, cs)

    root_origin = max(0, gain_cost - loss_cost)
    ct, cf = cost[root.name][True] + root_origin, cost[root.name][False]
    if ct + eps < cf:
        rs = True
    elif cf + eps < ct:
        rs = False
    else:
        rs = bool(tiebreak or (dollo_tiebreak and _multi_subtree(root)))
        if tied_nodes_out is not None and not rs:
            tied_nodes_out.add(root.name)
    choose(root, rs)
    return resolved, ambiguous


def _reconstruct_copy_counts(
    root: TreeNode,
    leaf_counts: dict[str, dict[str, int]],
    annotated: dict[str, int],
    pos_only: set[str],
    skip_leaves: set[str],
    *,
    unknown_leaf_families: dict[str, set[str]] | None = None,
    halving_weight: int = 2,
) -> dict[str, dict[str, int]]:
    """Asymmetric WGD-aware copy-count Sankoff parsimony across the tree.

    Treating clean genome-wide copy halving (``>=2 -> 1``) as more costly than
    independent polyploidization (``1 -> 2``, weight 1) prevents multiple
    independent terminal neopolyploids from collapsing into a spurious ancestral
    WGD followed by instantaneous reversion to diploidy, while still detecting
    genuine shared clade-level WGDs (where all daughter lineages are >=2x).
    """
    all_fams = sorted({f for counts in leaf_counts.values() for f in counts})
    max_cap_by_fam: dict[str, int] = {}
    for counts in leaf_counts.values():
        for f, c in counts.items():
            if c > max_cap_by_fam.get(f, 0):
                max_cap_by_fam[f] = c
    if annotated:
        max_k = max(annotated.values())
        for f in all_fams:
            max_cap_by_fam[f] = max(max_cap_by_fam.get(f, 1), max_k)

    def _trans(expected: int, target: int) -> int:
        if target == expected:
            return 0
        if target > expected:
            return target - expected
        if expected >= 2 and target >= 1:
            return halving_weight * (expected - target)
        return expected - target

    node_counts: dict[str, dict[str, int]] = {n.name: {} for n in root.traverse("preorder")}
    post_nodes = list(root.traverse("postorder"))
    pre_nodes = list(root.traverse("preorder"))
    parent_of_name: dict[str, str] = {}
    for n in pre_nodes:
        for ch in n.children:
            parent_of_name[ch.name] = n.name

    u_fams = unknown_leaf_families or {}
    inf = 10**9
    for f in all_fams:
        max_c = max(1, max_cap_by_fam.get(f, 1))
        states = range(max_c + 1)
        dp: dict[str, list[int]] = {}
        for node in post_nodes:
            name = node.name
            if not node.children:
                if (
                    name in skip_leaves
                    or (
                        f not in leaf_counts.get(name, {})
                        and (name in pos_only or f in u_fams.get(name, ()))
                    )
                ):
                    dp[name] = [0] * (max_c + 1)
                else:
                    obs = min(max_c, leaf_counts.get(name, {}).get(f, 0))
                    dp[name] = [0 if c == obs else inf for c in states]
            else:
                vec = [0] * (max_c + 1)
                for ch in node.children:
                    ch_dp = dp[ch.name]
                    k = annotated.get(ch.name, 1)
                    for c in states:
                        exp = min(max_c, k * c)
                        best = min(ch_dp[tc] + _trans(exp, tc) for tc in states)
                        vec[c] += best
                dp[name] = vec

        chosen: dict[str, int] = {}
        for node in pre_nodes:
            name = node.name
            if not node.children:
                obs = leaf_counts.get(name, {}).get(f, 0)
                if obs > 0:
                    node_counts[name][f] = obs
                chosen[name] = obs
                continue
            if node is root:
                best_c = min(states, key=lambda c: (dp[name][c], c))
            else:
                k = annotated.get(name, 1)
                exp = min(max_c, k * chosen[parent_of_name[name]])
                best_c = min(
                    states,
                    key=lambda c: (dp[name][c] + _trans(exp, c), 0 if c == exp else 1, c),
                )
            chosen[name] = best_c
            if best_c > 0:
                node_counts[name][f] = best_c
    return node_counts


def _assemble_chromosomes(
    adjacencies: set[frozenset[str]],
    families: set[str],
    multiplicities: dict[frozenset[str], int] | None = None,
    capacities: dict[str, int] | None = None,
    cooccurring_pairs: set[frozenset[str]] | None = None,
    centromere_families: set[str] | None = None,
    telomere_families: set[str] | None = None,
    adjacency_weights: dict[frozenset[str], float] | None = None,
    adjacent_pairs: set[frozenset[str]] | None = None,
    allow_nested_expansion: bool = True,
    observed_triples: set[tuple[str, str, str]] | None = None,
) -> list[list[str]]:
    """Chain families over supported adjacencies with copy capacities and evidence ranking."""
    mult, caps = multiplicities or {}, capacities or {}
    cens, telos, weights = centromere_families or set(), telomere_families or set(), adjacency_weights or {}
    use_ev = bool(cens or telos or weights)
    rem_edge: dict[str, dict[str, int]] = defaultdict(lambda: defaultdict(int))
    for pair in adjacencies:
        a, b = sorted(pair)
        m = mult.get(pair, 1)
        rem_edge[a][b] += m
        rem_edge[b][a] += m
    rem_cap = {f: max(caps.get(f, 1), 1) for f in families}
    init_cap = dict(rem_cap)
    chromosomes: list[list[str]] = []

    if cooccurring_pairs is not None and allow_nested_expansion:
        nested_pairs = adjacent_pairs if adjacent_pairs is not None else cooccurring_pairs
        for center in sorted(families):
            if rem_cap.get(center, 1) != 1:
                continue
            partners = [p for p in sorted(rem_edge.get(center, {})) if rem_edge[center][p] > 0 and rem_cap.get(p, 1) > 0]
            if len(partners) != 3:
                continue
            mids = [m for m in partners if all(frozenset((m, o)) in nested_pairs for o in partners if o != m)]
            if len(mids) != 1:
                continue
            mid = mids[0]
            outers = sorted(p for p in partners if p != mid)
            if frozenset(outers) in nested_pairs:
                continue
            for p in partners:
                rem_edge[p].pop(center, None)
            rem_edge[center].clear()
            rem_cap[center] = 0
            for p in (*outers, mid):
                rem_cap[p] -= 1
            chromosomes.append([outers[0], center, mid, center, outers[1]])

    def chain_from(start: str) -> list[str]:
        chain = [start]
        rem_cap[start] -= 1
        cur = start
        while True:
            partners = rem_edge.get(cur, {})
            prev = chain[-2] if len(chain) >= 2 else None
            cands = [p for p in sorted(partners) if partners[p] > 0 and rem_cap.get(p, 1) > 0]
            if prev is not None and init_cap.get(cur, 1) > 1:
                if observed_triples is not None:
                    cands = [p for p in cands if (prev, cur, p) in observed_triples]
                elif cooccurring_pairs is not None:
                    cands = [p for p in cands if frozenset((prev, p)) in cooccurring_pairs]
            if len(cands) >= 2 and use_ev:
                cset = set(chain)
                has_cen = bool(cens) and any(x in cens for x in chain)

                def _key(p: str) -> tuple[int, float, str]:
                    pen = 0
                    if cens:
                        if not has_cen:
                            pen = 0 if p in cens else (1 if any(q in cens and q not in cset and rem_cap.get(q, 1) > 0 for q, cnt in rem_edge.get(p, {}).items() if cnt > 0) else 2)
                        elif cur not in cens and p in cens:
                            pen = 1
                    return (pen, -weights.get(frozenset((cur, p)), 0.0), p)

                cands.sort(key=_key)
            if not cands:
                break
            nxt = cands[0]
            rem_edge[cur][nxt] -= 1
            rem_edge[nxt][cur] -= 1
            if rem_edge[cur][nxt] <= 0:
                del rem_edge[cur][nxt]
                del rem_edge[nxt][cur]
            chain.append(nxt)
            rem_cap[nxt] -= 1
            cur = nxt
        return chain

    ends = [f for f in sorted(families) if sum(rem_edge.get(f, {}).values()) <= 1 and rem_cap.get(f, 0) > 0]
    if telos:
        ends.sort(key=lambda f: (0 if f in telos else 1, f))
    for start in ends + sorted(f for f in families if f not in set(ends)):
        while rem_cap.get(start, 0) > 0 and any(v > 0 for v in rem_edge.get(start, {}).values()):
            chromosomes.append(chain_from(start))
    for f in sorted(families):
        while rem_cap.get(f, 0) > 0:
            chromosomes.append([f])
            rem_cap[f] -= 1
    return chromosomes


def _build_decided_nbrs(adjacency_state: dict[tuple[str, str], dict[str, bool]], fams_by_node: dict[str, set[str]]) -> dict[str, dict[str, set[str]]]:
    nbrs: dict[str, dict[str, set[str]]] = defaultdict(lambda: defaultdict(set))
    for (pa, pb), st in adjacency_state.items():
        for nid, on in st.items():
            if on and pa in fams_by_node.get(nid, set()) and pb in fams_by_node.get(nid, set()):
                nbrs[nid][pa].add(pb)
                nbrs[nid][pb].add(pa)
    return nbrs


def reconstruct_nodes(
    tree_newick: str,
    segments_rows: list[dict] | None = None,
    composition: dict[str, list[str]] | None = None,
    wgd_annotations: PloidyModel | str | Path | Iterable[str] | None = None,
    adjacency_evidence: Iterable[frozenset[str]] | None = None,
    adjacency_support: dict[frozenset[str], Iterable[str]] | None = None,
    leaf_adjacencies: dict[str, Iterable[frozenset[str]]] | None = None,
    dollo_tiebreak: bool = True,
    centromere_families: set[str] | None = None,
    telomere_families: set[str] | None = None,
    adjacency_weights: dict[frozenset[str], float] | None = None,
    positive_only_leaves: Iterable[str] | None = None,
    coupled_rct_tiebreak: bool = True,
    unassessed_leaves: Iterable[str] | None = None,
    explicit_leaf_adjacencies: Iterable[str] | None = None,
) -> NodesResult:
    """Per-node ancestral karyotypes over the species tree (ARCHITECTURE §2.6)."""
    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    pos_only, skip_leaves = set(positive_only_leaves or ()), set(unassessed_leaves or ())
    explicit_adj_leaves = set(explicit_leaf_adjacencies or ())
    corroborated = {frozenset(p) for p in adjacency_evidence or ()}
    support = {frozenset(p): set(ls) for p, ls in adjacency_support.items()} if adjacency_support is not None else None
    annotated = _resolve_wgd_annotations(wgd_annotations)
    unused_annotations: list[str] = []
    if annotated:
        node_names = {n.name for n in root.traverse("preorder") if n.name}
        if unknown := sorted(set(annotated) - node_names):
            logger.warning("ploidy annotations name nodes absent from the tree (skipped): %s", ", ".join(unknown))
            unused_annotations = list(unknown)
            for name in unknown:
                del annotated[name]
        if root.name in annotated:
            raise ValueError(f"node {root.name!r} is the tree root and has no incoming branch to carry a WGD annotation")

    raw_karyos = leaf_karyotypes(composition) if composition is not None else leaf_karyotypes_from_segments(segments_rows or [])
    leaves = set(_leaves(root))
    karyotypes = {g: comp for g, comp in raw_karyos.items() if g in leaves}
    all_families = {f for comp in karyotypes.values() for ch in comp for f in ch}
    leaf_adj = {g: (set() if g in explicit_adj_leaves else _adjacency_set(c)) for g, c in karyotypes.items()}
    leaf_adj_mult = {g: ({} if g in explicit_adj_leaves else _adjacency_multiset(c)) for g, c in karyotypes.items()}
    if leaf_adjacencies is not None:
        for g, extra in leaf_adjacencies.items():
            if g not in leaf_adj:
                continue
            for raw_p in extra:
                if len(pair := frozenset(raw_p)) == 2:
                    leaf_adj[g].add(pair)
                    leaf_adj_mult[g][pair] = max(leaf_adj_mult[g].get(pair, 0), 1)
    leaf_fam = {g: _families_of(c) for g, c in karyotypes.items()}
    leaf_counts = {g: _copy_counts(c) for g, c in karyotypes.items()}

    observed_cooccur: set[frozenset[str]] = set()
    observed_triples: set[tuple[str, str, str]] = set()
    for comp in karyotypes.values():
        for ch in comp:
            uniq = sorted(set(ch))
            for i, a in enumerate(uniq):
                for b in uniq[i + 1 :]:
                    observed_cooccur.add(frozenset((a, b)))
            for i in range(1, len(ch) - 1):
                l_f, m_f, r_f = ch[i - 1], ch[i], ch[i + 1]
                if l_f != m_f and r_f != m_f and l_f != r_f:
                    observed_triples.update(((l_f, m_f, r_f), (r_f, m_f, l_f)))
    observed_adjacent = {p for adj in leaf_adj.values() for p in adj}
    pairs = sorted({tuple(sorted(p)) for p in observed_adjacent})

    adjacency_state: dict[tuple[str, str], dict[str, bool]] = {}
    amb_by_pair: dict[tuple[str, str], list[dict]] = {}
    tied_nodes_by_pair: dict[tuple[str, str], set[str]] = {}
    dollo_candidates: list[tuple[tuple[str, str], dict[str, bool], list[dict]]] = []
    unassessed: list[dict] = []
    for pair in pairs:
        key, (a_f, b_f) = frozenset(pair), pair
        leaf_states: dict[str, bool | None] = {
            g: (None if g in skip_leaves else True if (g in pos_only and key in adj) else None if (g in pos_only or a_f not in leaf_fam[g] or b_f not in leaf_fam[g]) else (key in adj))
            for g, adj in leaf_adj.items()
        }
        for g in skip_leaves:
            leaf_states.setdefault(g, None)
        if support is not None and key in support and not support[key]:
            for g, obs in list(leaf_states.items()):
                if obs:
                    leaf_states[g] = None
        if leaf_states and all(s is None for s in leaf_states.values()):
            unassessed.append({"character": f"adjacency:{a_f}~{b_f}", "leaves": sorted(g for g, s in leaf_states.items() if s is None)})
            continue
        pair_tied: set[str] = set()
        states, amb = _sankoff(root, leaf_states, tiebreak=key in corroborated, dollo_tiebreak=False, tied_nodes_out=pair_tied)
        adjacency_state[pair] = states
        amb_by_pair[pair] = [{**a, "character": f"adjacency:{a_f}~{b_f}"} for a in amb]
        tied_nodes_by_pair[pair] = pair_tied
        if dollo_tiebreak:
            d_states, d_amb = _sankoff(root, leaf_states, tiebreak=key in corroborated, dollo_tiebreak=True)
            if d_states != states:
                dollo_candidates.append((pair, d_states, [{**a, "character": f"adjacency:{a_f}~{b_f}"} for a in d_amb]))

    family_state: dict[str, dict[str, bool]] = {}
    for fam in sorted(all_families):
        fls: dict[str, bool | None] = {
            g: (None if g in skip_leaves else True if (g in pos_only and fam in fs) else None if g in pos_only else (fam in fs))
            for g, fs in leaf_fam.items()
        }
        for g in skip_leaves:
            fls.setdefault(g, None)
        family_state[fam] = _sankoff(root, fls, dollo_tiebreak=dollo_tiebreak)[0]

    fams_by_node = {n.name: {f for f, st in family_state.items() if st.get(n.name, False)} for n in root.traverse("preorder")}
    decided_nbrs = _build_decided_nbrs(adjacency_state, fams_by_node)
    for pair, d_states, d_amb in dollo_candidates:
        pa, pb = pair
        compat = True
        for nid, on in d_states.items():
            if not on or adjacency_state[pair].get(nid, False):
                continue
            nfams = fams_by_node.get(nid, set())
            if pa not in nfams or pb not in nfams:
                continue
            if any(frozenset((x, pb)) not in observed_cooccur for x in decided_nbrs[nid].get(pa, ())) or any(
                frozenset((y, pa)) not in observed_cooccur for y in decided_nbrs[nid].get(pb, ())
            ):
                compat = False
                break
        if compat:
            adjacency_state[pair], amb_by_pair[pair] = d_states, d_amb
            for nid, on in d_states.items():
                if on and pa in fams_by_node.get(nid, set()) and pb in fams_by_node.get(nid, set()):
                    decided_nbrs[nid][pa].add(pb)
                    decided_nbrs[nid][pb].add(pa)

    coupled_rct_resolutions: list[dict] = []
    if coupled_rct_tiebreak and adjacency_state:
        node_by_name = {n.name: n for n in root.traverse("preorder")}
        pair_set = set(adjacency_state)
        for nid in sorted(node_by_name):
            nobj = node_by_name[nid]
            if not nobj.children:
                continue
            nfams = fams_by_node.get(nid, set())
            child_names = [ch.name for ch in nobj.children]
            present_p = [p for p in sorted(adjacency_state) if adjacency_state[p].get(nid, False) and p[0] in nfams and p[1] in nfams]
            tied_p = [p for p in sorted(adjacency_state) if not adjacency_state[p].get(nid, False) and nid in tied_nodes_by_pair.get(p, set()) and p[0] in nfams and p[1] in nfams]
            for c_f, d_f in tied_p:
                cd = (c_f, d_f)
                if adjacency_state[cd].get(nid, False):
                    continue
                matched = None
                for a_f, b_f in present_p:
                    if len({a_f, b_f, c_f, d_f}) != 4:
                        continue
                    ab = (a_f, b_f)
                    for x1, x2 in ((tuple(sorted((a_f, c_f))), tuple(sorted((b_f, d_f)))), (tuple(sorted((a_f, d_f))), tuple(sorted((b_f, c_f))))):
                        if x1 not in pair_set or x2 not in pair_set or adjacency_state[x1].get(nid, False) or adjacency_state[x2].get(nid, False):
                            continue
                        anc_c = {ch for ch in child_names if adjacency_state[ab].get(ch, False) and adjacency_state[cd].get(ch, False) and not adjacency_state[x1].get(ch, False) and not adjacency_state[x2].get(ch, False)}
                        der_c = {ch for ch in child_names if not adjacency_state[ab].get(ch, False) and not adjacency_state[cd].get(ch, False) and adjacency_state[x1].get(ch, False) and adjacency_state[x2].get(ch, False)}
                        if any(c1 != c2 for c1 in anc_c for c2 in der_c):
                            matched = (ab, x1, x2)
                            break
                    if matched is not None:
                        break
                if matched is None:
                    continue
                if any(frozenset((x, d_f)) not in observed_cooccur for x in decided_nbrs[nid].get(c_f, ())) or any(
                    frozenset((y, c_f)) not in observed_cooccur for y in decided_nbrs[nid].get(d_f, ())
                ):
                    continue
                adjacency_state[cd] = {**adjacency_state[cd], nid: True}
                decided_nbrs[nid][c_f].add(d_f)
                decided_nbrs[nid][d_f].add(c_f)
                amb_by_pair[cd] = [it for it in amb_by_pair.get(cd, ()) if it.get("child") != nid]
                coupled_rct_resolutions.append({"node": nid, "resolved_pair": list(cd), "anchor_pair": list(matched[0]), "competing_pairs": [list(matched[1]), list(matched[2])]})

    all_ambiguous = [item for p in pairs for item in amb_by_pair.get(p, ())]

    def node_adjs(nid: str) -> set[frozenset[str]]:
        fh = fams_by_node[nid]
        return {frozenset(p) for p, st in adjacency_state.items() if st.get(nid, False) and p[0] in fh and p[1] in fh}

    node_counts = _reconstruct_copy_counts(root, leaf_counts, annotated, pos_only, skip_leaves)

    nodes: dict[str, NodeState] = {}
    for node in root.traverse("preorder"):
        name = node.name
        adj = node_adjs(name)
        fams = fams_by_node[name] & all_families
        sub_leaves = [g for g in _leaves(node) if g in leaf_counts]
        comps = _assemble_chromosomes(
            adj, fams,
            multiplicities={p: max((leaf_adj_mult[g][p] for g in sub_leaves if p in leaf_adj_mult[g]), default=0) for p in adj},
            capacities={f: node_counts[name].get(f, 0) for f in fams},
            cooccurring_pairs=observed_cooccur, adjacent_pairs=observed_adjacent,
            allow_nested_expansion=not node.is_leaf(),
            centromere_families=centromere_families, telomere_families=telomere_families,
            adjacency_weights=adjacency_weights, observed_triples=observed_triples,
        )
        for ch in comps:
            for f, cnt in Counter(ch).items():
                if cnt > node_counts[name].get(f, 0):
                    node_counts[name][f] = cnt
        nodes[name] = NodeState(name, comps, adj, dict(node_counts[name]), set(fams), annotated.get(name, 1))

    events: list[BranchEvent] = []
    for parent in root.traverse("preorder"):
        pname = parent.name
        p_adj, p_fam = node_adjs(pname), fams_by_node[pname]
        for child in parent.children:
            cname = child.name
            c_adj, c_fam = node_adjs(cname), fams_by_node[cname]
            for pair in sorted(tuple(sorted(p)) for p in (c_adj - p_adj)):
                events.append(BranchEvent(pname, cname, "fusion", list(pair), "new adjacency on the child branch"))
            for pair in sorted(tuple(sorted(p)) for p in (p_adj - c_adj)):
                events.append(BranchEvent(pname, cname, "fission", list(pair), "adjacency broken on the child branch"))
            for f in sorted(p_fam - c_fam):
                events.append(BranchEvent(pname, cname, "family_loss", [f], "family remnants lost on the child branch"))
            common = c_fam & p_fam
            if declared := annotated.get(cname):
                events.append(BranchEvent(pname, cname, "wgd", sorted(common), f"ploidy annotation: {declared}-fold doubling declared on the branch into {cname}"))
            else:
                doubled = [f for f in common if nodes[pname].copy_counts.get(f, 0) > 0 and nodes[cname].copy_counts.get(f, 0) >= 2 * nodes[pname].copy_counts.get(f, 0)]
                if doubled and len(doubled) >= 0.5 * len(common):
                    events.append(BranchEvent(pname, cname, "wgd", sorted(doubled), "copy counts double across the branch"))

    return NodesResult(root.name, nodes, events, all_ambiguous, unused_annotations, unassessed, coupled_rct_resolutions)


def _assemble_directed_chromosomes(
    directed_adjs: set[DirectedAdjacency] | Mapping[DirectedAdjacency, int],
    families: set[str],
    *,
    capacities: dict[str, int] | None = None,
    adjacency_weights: dict[DirectedAdjacency, float] | None = None,
) -> tuple[list[list[str]], list[list[tuple[str, str]]]]:
    """Assemble linear oriented chromosomes from signed-extremity join multiplicities.

    Each block ``B`` has ``cap[B]`` copies of ``(B, 'h')`` and ``(B, 't')``.
    Entering ``B`` at ``'h'`` yields orientation ``'+'`` and exits at ``'t'``;
    entering at ``'t'`` yields orientation ``'-'`` and exits at ``'h'``.
    Uses telomere-to-telomere alternating walks followed by alternating
    Hierholzer cycle splicing so every linearizable multi-copy component
    (``F(C) >= 2``) decomposes cleanly into linear chromosomes with zero
    dropped edges.
    """
    caps = capacities or {}
    weights = adjacency_weights or {}
    rem_cap = {f: max(caps.get(f, 1), 1) for f in families}
    edge_mults: Counter[DirectedAdjacency] = Counter()
    if isinstance(directed_adjs, Mapping):
        for (e1, e2), raw_m in directed_adjs.items():
            m = int(raw_m)
            if m <= 0 or e1[0] not in families or e2[0] not in families or e1[0] == e2[0]:
                continue
            edge_mults[canonical_directed_adjacency(e1, e2)] += m
    else:
        for e1, e2 in directed_adjs:
            if e1[0] not in families or e2[0] not in families or e1[0] == e2[0]:
                continue
            edge_mults[canonical_directed_adjacency(e1, e2)] = 1

    rem_edges: dict[Extremity, dict[Extremity, int]] = defaultdict(lambda: defaultdict(int))
    for (e1, e2), m in sorted(edge_mults.items()):
        rem_edges[e1][e2] += m
        rem_edges[e2][e1] += m

    def _deg(ext: Extremity) -> int:
        return sum(v for v in rem_edges.get(ext, {}).values() if v > 0)

    def _pick_next(ext: Extremity) -> Extremity | None:
        nbrs = rem_edges.get(ext, {})
        cands = [nxt for nxt in sorted(nbrs) if nbrs[nxt] > 0 and rem_cap.get(nxt[0], 0) > 0]
        if not cands:
            return None
        cands.sort(
            key=lambda nxt: (
                -weights.get(canonical_directed_adjacency(ext, nxt), 0.0),
                -nbrs[nxt],
                nxt,
            )
        )
        return cands[0]

    def _consume_edge(ext: Extremity, nxt_ext: Extremity) -> None:
        rem_edges[ext][nxt_ext] -= 1
        rem_edges[nxt_ext][ext] -= 1
        if rem_edges[ext][nxt_ext] <= 0:
            del rem_edges[ext][nxt_ext]
            del rem_edges[nxt_ext][ext]

    def _walk(start_block: str, entry_end: str) -> list[tuple[str, str]]:
        orient = "+" if entry_end == "h" else "-"
        chain: list[tuple[str, str]] = [(start_block, orient)]
        rem_cap[start_block] -= 1
        cur_block, cur_exit = start_block, ("t" if entry_end == "h" else "h")
        while True:
            ext = (cur_block, cur_exit)
            nxt_ext = _pick_next(ext)
            if nxt_ext is None:
                break
            _consume_edge(ext, nxt_ext)
            nb, nentry = nxt_ext
            chain.append((nb, "+" if nentry == "h" else "-"))
            rem_cap[nb] -= 1
            cur_block, cur_exit = nb, ("t" if nentry == "h" else "h")
        return chain

    def _extract_alternating_cycle(start_block: str, start_ori: str) -> list[tuple[str, str]] | None:
        entry_end = "h" if start_ori == "+" else "t"
        exit_end = "t" if start_ori == "+" else "h"
        cur_ext: Extremity = (start_block, exit_end)
        if _deg(cur_ext) <= 0:
            return None
        cycle_chain: list[tuple[str, str]] = []
        while True:
            nxt_ext = _pick_next(cur_ext)
            if nxt_ext is None:
                break
            _consume_edge(cur_ext, nxt_ext)
            nb, nentry = nxt_ext
            cycle_chain.append((nb, "+" if nentry == "h" else "-"))
            rem_cap[nb] -= 1
            if nb == start_block and nentry == entry_end:
                break
            cur_ext = (nb, "t" if nentry == "h" else "h")
        return cycle_chain if cycle_chain else None

    oriented: list[list[tuple[str, str]]] = []
    # 1. Start from free (telomeric) extremity slots (_deg(entry_end) < rem_cap[b])
    #    whose opposite end has an incident join; repeat to fixed point.
    while True:
        progressed = False
        for b in sorted(families):
            for entry_end, exit_end in (("h", "t"), ("t", "h")):
                while (
                    rem_cap.get(b, 0) > 0
                    and _deg((b, entry_end)) < rem_cap[b]
                    and _deg((b, exit_end)) > 0
                ):
                    oriented.append(_walk(b, entry_end))
                    progressed = True
        if not progressed:
            break

    # 2. Alternating Hierholzer cycle splicing: attach any leftover alternating
    #    cycles sharing a block with an existing linear chromosome path.
    while any(rem_edges.values()):
        spliced = False
        for ch_idx, ch in enumerate(oriented):
            for pos, (blk, ori) in enumerate(ch):
                exit_end = "t" if ori == "+" else "h"
                if rem_cap.get(blk, 0) > 0 and _deg((blk, exit_end)) > 0:
                    cyc = _extract_alternating_cycle(blk, ori)
                    if cyc:
                        oriented[ch_idx] = ch[: pos + 1] + cyc + ch[pos + 1 :]
                        spliced = True
                        break
            if spliced:
                break
        if not spliced:
            break

    # 3. Fallback for any disconnected pure-cycle components (only reachable if
    #    a caller bypasses _select_directed_joins_multiset with a cyclic graph).
    for b in sorted(families):
        for entry_end, exit_end in (("h", "t"), ("t", "h")):
            while rem_cap.get(b, 0) > 0 and _deg((b, exit_end)) > 0:
                oriented.append(_walk(b, entry_end))

    # 4. Isolated singletons.
    for b in sorted(families):
        while rem_cap.get(b, 0) > 0:
            oriented.append([(b, "+")])
            rem_cap[b] -= 1

    # Canonicalize chromosome orientation deterministically (lexicographically smaller block sequence).
    canon_oriented: list[list[tuple[str, str]]] = []
    for ch in oriented:
        fwd = [b for b, _ in ch]
        rev = list(reversed(fwd))
        if rev < fwd or (
            rev == fwd
            and ["-" if o == "+" else "+" for _, o in reversed(ch)] < [o for _, o in ch]
        ):
            ch = [(b, "-" if o == "+" else "+") for b, o in reversed(ch)]
        canon_oriented.append(ch)
    canon_oriented.sort(key=lambda ch: (-len(ch), [b for b, _ in ch], [o for _, o in ch]))
    chromosomes = [[b for b, _ in ch] for ch in canon_oriented]
    return chromosomes, canon_oriented


def _directed_adjacency_payload(adjacency: DirectedAdjacency) -> list[list[str]]:
    return [[adjacency[0][0], adjacency[0][1]], [adjacency[1][0], adjacency[1][1]]]


def _node_clade_join_weights(
    node: TreeNode,
    proposed: set[DirectedAdjacency],
    l_dir: dict[str, set[DirectedAdjacency]],
    l_fams: dict[str, set[str]],
    pos_only: set[str],
    skip_leaves: set[str],
    corrob: set[DirectedAdjacency],
    leaf_weights: dict[str, float] | None = None,
) -> dict[DirectedAdjacency, float]:
    """Compute child-clade-normalized support for each proposed join at ``node``.

    Each direct child clade contributes its observed fraction in ``[0, 1]``
    scaled by the clade's best leaf reliability weight (so scaffold / extreme-
    scaffold leaves cannot outvote chromosome-level sisters, ARCHITECTURE §2.4).
    Outgroup-corroborated joins receive a tie-breaking bonus (``+0.5``).
    """
    if not proposed:
        return {}
    l_w = leaf_weights or {}
    if not node.children:
        js = l_dir.get(node.name, set())
        w_self = l_w.get(node.name, 1.0)
        return {j: (w_self if j in js else 0.0) for j in proposed}

    child_leaves = [
        [lf for lf in _leaves(ch) if lf in l_dir and lf not in skip_leaves]
        for ch in node.children
    ]
    weights: dict[DirectedAdjacency, float] = {}
    for j in proposed:
        b1, b2 = j[0][0], j[1][0]
        score = 0.5 if j in corrob else 0.0
        for lvs in child_leaves:
            obs = 0.0
            assessed = 0.0
            max_assessed_w = 0.0
            for g in lvs:
                wg = max(0.0, float(l_w.get(g, 1.0)))
                if wg <= 0.0:
                    continue
                if j in l_dir[g]:
                    obs += wg
                    assessed += wg
                    if wg > max_assessed_w:
                        max_assessed_w = wg
                elif g not in pos_only and b1 in l_fams[g] and b2 in l_fams[g]:
                    assessed += wg
                    if wg > max_assessed_w:
                        max_assessed_w = wg
            if assessed > 0.0:
                score += max_assessed_w * (obs / assessed)
        weights[j] = score
    return weights


def _select_directed_joins_multiset(
    proposed_mults: Mapping[DirectedAdjacency, int],
    weights: Mapping[DirectedAdjacency, float],
    capacities: Mapping[str, int],
    *,
    bonus_mults: Mapping[DirectedAdjacency, int] | None = None,
) -> dict[DirectedAdjacency, int]:
    """Select a degree-bounded, linearizable (cycle-free) multiset of joins.

    Generalizes unit-copy acyclicity to arbitrary copy capacities ``cap >= 1``:
    a connected component ``C`` of block copies admits a cycle-free linear path
    decomposition iff ``N_ext(C) < N_int(C)`` (equivalently ``F(C) >= 2`` free
    telomeric extremity slots).

    Ties are evaluated dynamically per descending weight tier among currently
    feasible candidates without breaking exact extremity or symmetric cycle
    ties by lexicographic ``block_id`` (Hard Rules #3 and #7).

    Optional ``bonus_mults`` (WGD-inherited gap-fill copies) are evaluated
    strictly after all evidence-backed ``proposed_mults`` tiers so shared
    post-WGD rearrangements always outrank inherited pre-WGD copies.
    """
    if not proposed_mults and not bonus_mults:
        return {}

    def _cap(block_id: str) -> int:
        return max(int(capacities.get(block_id, 1)), 1)

    def _group_tiers(items: Mapping[DirectedAdjacency, int]) -> list[list[tuple[DirectedAdjacency, int]]]:
        ordered = sorted(
            (
                (j, int(cnt))
                for j, cnt in items.items()
                if int(cnt) > 0 and j[0][0] != j[1][0]
            ),
            key=lambda kv: (-float(weights.get(kv[0], 0.0)), kv[0]),
        )
        tiers: list[list[tuple[DirectedAdjacency, int]]] = []
        for j, cnt in ordered:
            w = float(weights.get(j, 0.0))
            if not tiers or abs(float(weights.get(tiers[-1][0][0], 0.0)) - w) > 1e-9:
                tiers.append([(j, cnt)])
            else:
                tiers[-1].append((j, cnt))
        return tiers

    chosen: Counter[DirectedAdjacency] = Counter()
    ext_use: Counter[Extremity] = Counter()
    blocked_tied: set[Extremity] = set()

    # Maintain connected-component internal copy sum (N_int) and external edge
    # sum (N_ext) for the already-accepted linearizable multigraph G_prev.
    parent_uf: dict[str, str] = {}
    comp_int: dict[str, int] = {}
    comp_ext: dict[str, int] = {}

    def _uf_find(x: str) -> str:
        if x not in parent_uf:
            parent_uf[x] = x
            comp_int[x] = _cap(x)
            comp_ext[x] = 0
            return x
        while parent_uf[x] != x:
            parent_uf[x] = parent_uf[parent_uf[x]]
            x = parent_uf[x]
        return x

    def _uf_add_edge(b1: str, b2: str, cnt: int) -> None:
        r1, r2 = _uf_find(b1), _uf_find(b2)
        if r1 == r2:
            comp_ext[r1] += cnt
        else:
            parent_uf[r2] = r1
            comp_int[r1] += comp_int.pop(r2)
            comp_ext[r1] += comp_ext.pop(r2) + cnt

    def _max_linear_copies_single(b1: str, b2: str) -> int:
        r1, r2 = _uf_find(b1), _uf_find(b2)
        if r1 == r2:
            return max(0, comp_int[r1] - comp_ext[r1] - 1)
        return max(0, (comp_int[r1] + comp_int[r2]) - (comp_ext[r1] + comp_ext[r2]) - 1)

    def _process_tiers(
        tiers: list[list[tuple[DirectedAdjacency, int]]],
        *,
        block_on_ties: bool,
    ) -> None:
        for tier in tiers:
            feasible: list[tuple[DirectedAdjacency, int]] = []
            for j, req_cnt in tier:
                e1, e2 = j
                b1, b2 = e1[0], e2[0]
                if e1 in blocked_tied or e2 in blocked_tied:
                    continue
                rem1 = _cap(b1) - ext_use[e1]
                rem2 = _cap(b2) - ext_use[e2]
                avail = min(req_cnt, rem1, rem2)
                if avail <= 0:
                    continue
                max_lin = _max_linear_copies_single(b1, b2)
                feas_k = min(avail, max_lin)
                if feas_k <= 0:
                    continue
                feasible.append((j, feas_k))
            if not feasible:
                continue

            # Extremity degree tie check across ALL capacities (cap >= 1).
            tier_demand: Counter[Extremity] = Counter()
            for (e1, e2), k in feasible:
                tier_demand[e1] += k
                tier_demand[e2] += k
            tier_tied = {
                e for e, dem in tier_demand.items()
                if dem > (_cap(e[0]) - ext_use[e])
            }
            if block_on_ties:
                blocked_tied.update(tier_tied)
            uncontested = [
                (j, k) for j, k in feasible
                if j[0] not in tier_tied and j[1] not in tier_tied
            ]
            if not uncontested:
                continue

            # Joint linearizability check on G_trial = G_prev U uncontested.
            # Build temporary UF over G_prev components + uncontested edges so
            # symmetric equal-weight cycle ties are detected simultaneously and
            # never broken by lexicographic block_id.
            t_uf: dict[str, str] = {}
            t_int: dict[str, int] = {}
            t_ext: dict[str, int] = {}

            def _t_find(x: str) -> str:
                rx = _uf_find(x)
                if rx not in t_uf:
                    t_uf[rx] = rx
                    t_int[rx] = comp_int[rx]
                    t_ext[rx] = comp_ext[rx]
                    return rx
                cur = rx
                while t_uf[cur] != cur:
                    t_uf[cur] = t_uf[t_uf[cur]]
                    cur = t_uf[cur]
                return cur

            for (e1, e2), k in uncontested:
                r1, r2 = _t_find(e1[0]), _t_find(e2[0])
                if r1 == r2:
                    t_ext[r1] += k
                else:
                    t_uf[r2] = r1
                    t_int[r1] += t_int.pop(r2)
                    t_ext[r1] += t_ext.pop(r2) + k

            u_by_comp: dict[str, list[tuple[DirectedAdjacency, int]]] = defaultdict(list)
            for j, k in uncontested:
                u_by_comp[_t_find(j[0][0])].append((j, k))

            accepted_tier: list[tuple[DirectedAdjacency, int]] = []
            for comp_root, comp_edges in sorted(u_by_comp.items()):
                if t_ext[comp_root] < t_int[comp_root]:
                    accepted_tier.extend(comp_edges)
                elif len(comp_edges) == 1:
                    j_only, k_only = comp_edges[0]
                    excess = t_ext[comp_root] - t_int[comp_root] + 1
                    keep_k = max(0, k_only - excess)
                    if keep_k > 0:
                        accepted_tier.append((j_only, keep_k))
                # else: >=2 distinct equal-weight edges jointly saturate this
                # component into a pure cycle (F(C) == 0); keep all tied
                # cycle-closing candidates open (Hard Rule #7).

            for j, k in accepted_tier:
                e1, e2 = j
                chosen[j] += k
                ext_use[e1] += k
                ext_use[e2] += k
                _uf_add_edge(e1[0], e2[0], k)

    _process_tiers(_group_tiers(proposed_mults), block_on_ties=True)
    if bonus_mults:
        _process_tiers(_group_tiers(bonus_mults), block_on_ties=False)
    return {j: cnt for j, cnt in chosen.items() if cnt > 0}


def _select_directed_joins(
    proposed: set[DirectedAdjacency] | Mapping[DirectedAdjacency, int],
    weights: dict[DirectedAdjacency, float],
    capacities: dict[str, int],
) -> set[DirectedAdjacency]:
    """Select a degree-bounded, acyclic subset of joins without breaking exact ties."""
    if not proposed:
        return set()
    proposed_mults: Mapping[DirectedAdjacency, int] = (
        proposed if isinstance(proposed, Mapping) else {j: 1 for j in proposed}
    )
    return set(_select_directed_joins_multiset(proposed_mults, weights, capacities))


def _directed_assembly_conflicts(
    node: str,
    proposed: set[DirectedAdjacency],
    accepted: set[DirectedAdjacency],
) -> list[dict]:
    conflicts: list[dict] = []
    for adjacency in sorted(proposed - accepted):
        extremities = set(adjacency)
        alternatives = sorted(
            candidate for candidate in proposed
            if candidate != adjacency and extremities.intersection(candidate)
        )
        accepted_alternatives = [
            candidate for candidate in alternatives if candidate in accepted
        ]
        conflicts.append({
            "node": node,
            "status": "conflict",
            "reason": "extremity_degree_conflict" if alternatives else "path_or_copy_capacity_conflict",
            "adjacency": _directed_adjacency_payload(adjacency),
            "accepted_alternatives": [
                _directed_adjacency_payload(candidate)
                for candidate in accepted_alternatives
            ],
            "candidate_alternatives": [
                _directed_adjacency_payload(candidate)
                for candidate in alternatives
            ],
        })
    return conflicts


def _classify_directed_branch_events(
    pname: str,
    cname: str,
    p_dir: set[DirectedAdjacency],
    c_dir: set[DirectedAdjacency],
    p_chroms: list[list[str]],
    p_fam: set[str],
    c_fam: set[str],
    p_oriented: list[list[tuple[str, str]]] | None = None,
) -> list[BranchEvent]:
    """Classify directed extremity changes into atomic 2-breaks (RCT / INV), 1-break terminal inversions, fusions, and fissions."""
    events: list[BranchEvent] = []
    lost = set(p_dir - c_dir)
    gained = set(c_dir - p_dir)
    chrom_of = {b: idx for idx, ch in enumerate(p_chroms) for b in ch}

    # Detect exact 2-breaks: 2 lost joins {(e1,e2),(e3,e4)} replaced by 2 gained joins on the same 4 extremities.
    used_lost: set[DirectedAdjacency] = set()
    used_gained: set[DirectedAdjacency] = set()
    lost_sorted = sorted(lost)
    for i, l1 in enumerate(lost_sorted):
        if l1 in used_lost:
            continue
        e1, e2 = l1
        for l2 in lost_sorted[i + 1 :]:
            if l2 in used_lost:
                continue
            e3, e4 = l2
            if len({e1, e2, e3, e4}) != 4:
                continue
            matched_pair = None
            for g1, g2 in (
                (canonical_directed_adjacency(e1, e3), canonical_directed_adjacency(e2, e4)),
                (canonical_directed_adjacency(e1, e4), canonical_directed_adjacency(e2, e3)),
            ):
                if g1 in gained and g2 in gained and g1 not in used_gained and g2 not in used_gained:
                    matched_pair = (g1, g2)
                    break
            if matched_pair is None:
                continue
            used_lost.update((l1, l2))
            used_gained.update(matched_pair)
            c1 = chrom_of.get(e1[0])
            c2 = chrom_of.get(e3[0])
            kind = "inversion" if (c1 is not None and c1 == c2) else "rct"
            fams = sorted({e1[0], e2[0], e3[0], e4[0]})
            detail = (
                f"2-break {kind}: {e1[0]}:{e1[1]}~{e2[0]}:{e2[1]} + {e3[0]}:{e3[1]}~{e4[0]}:{e4[1]}"
                f" -> {matched_pair[0][0][0]}:{matched_pair[0][0][1]}~{matched_pair[0][1][0]}:{matched_pair[0][1][1]}"
                f" + {matched_pair[1][0][0]}:{matched_pair[1][0][1]}~{matched_pair[1][1][0]}:{matched_pair[1][1][1]}"
            )
            events.append(BranchEvent(pname, cname, kind, fams, detail))
            break

    # Detect 1-break terminal inversions: a single cut e_left~e_right on a parent
    # chromosome where the terminal prefix or suffix flips in place, re-joining the
    # anchor extremity to the outer free telomeric extremity on the SAME side of the cut.
    if p_oriented:
        for ch in p_oriented:
            if len(ch) < 2:
                continue
            left_free = (ch[0][0], "h" if ch[0][1] == "+" else "t")
            right_free = (ch[-1][0], "t" if ch[-1][1] == "+" else "h")
            for idx in range(len(ch) - 1):
                (ba, oa), (bb, ob) = ch[idx], ch[idx + 1]
                e_left = (ba, "t" if oa == "+" else "h")
                e_right = (bb, "h" if ob == "+" else "t")
                l_edge = canonical_directed_adjacency(e_left, e_right)
                if l_edge not in lost or l_edge in used_lost:
                    continue
                g_match: DirectedAdjacency | None = None
                for anchor, other, side_free in (
                    (e_left, e_right, right_free),
                    (e_right, e_left, left_free),
                ):
                    if side_free == other or anchor[0] == side_free[0]:
                        continue
                    cand = canonical_directed_adjacency(anchor, side_free)
                    if cand in gained and cand not in used_gained:
                        g_match = cand
                        break
                if g_match is None:
                    continue
                used_lost.add(l_edge)
                used_gained.add(g_match)
                fams = sorted({l_edge[0][0], l_edge[1][0], g_match[0][0], g_match[1][0]})
                detail = (
                    f"1-break terminal inversion: "
                    f"{l_edge[0][0]}:{l_edge[0][1]}~{l_edge[1][0]}:{l_edge[1][1]}"
                    f" -> {g_match[0][0]}:{g_match[0][1]}~{g_match[1][0]}:{g_match[1][1]}"
                )
                events.append(BranchEvent(pname, cname, "inversion", fams, detail))

    for e1, e2 in sorted(gained - used_gained):
        events.append(BranchEvent(pname, cname, "fusion", sorted({e1[0], e2[0]}), f"new directed join {e1[0]}:{e1[1]}~{e2[0]}:{e2[1]}"))
    for e1, e2 in sorted(lost - used_lost):
        events.append(BranchEvent(pname, cname, "fission", sorted({e1[0], e2[0]}), f"broken directed join {e1[0]}:{e1[1]}~{e2[0]}:{e2[1]}"))
    for f in sorted(p_fam - c_fam):
        events.append(BranchEvent(pname, cname, "family_loss", [f], "family remnants lost on the child branch"))
    return events


def _infer_branch_wgd_factors(
    root: TreeNode,
    node_counts: Mapping[str, Mapping[str, int]],
    fams_by_node: Mapping[str, set[str]],
    annotated: Mapping[str, int],
) -> dict[str, int]:
    """Infer integer WGD/WGT multiplication factor ``k >= 1`` per non-root branch."""
    factors: dict[str, int] = {}
    for parent in root.traverse("preorder"):
        pname = parent.name
        p_fams = fams_by_node.get(pname, set())
        p_cnts = node_counts.get(pname, {})
        for child in parent.children:
            cname = child.name
            if cname in annotated:
                factors[cname] = max(1, int(annotated[cname]))
                continue
            c_fams = fams_by_node.get(cname, set())
            c_cnts = node_counts.get(cname, {})
            common = p_fams & c_fams
            ratios = [
                c_cnts.get(f, 0) // p_cnts.get(f, 1)
                for f in common
                if p_cnts.get(f, 0) > 0 and c_cnts.get(f, 0) >= 2 * p_cnts.get(f, 0)
            ]
            if ratios and len(ratios) >= 0.5 * len(common):
                factors[cname] = max(2, int(round(statistics.median(ratios))))
            else:
                factors[cname] = 1
    return factors


def _reconstruct_directed_multiplicities(
    root: TreeNode,
    all_joins: list[DirectedAdjacency],
    join_state: Mapping[DirectedAdjacency, Mapping[str, bool]],
    leaf_states_by_join: Mapping[DirectedAdjacency, Mapping[str, bool | None]],
    l_dir_mult: Mapping[str, Mapping[DirectedAdjacency, int]],
    l_counts: Mapping[str, Mapping[str, int]],
    node_counts: Mapping[str, Mapping[str, int]],
    fams_by_node: Mapping[str, set[str]],
    branch_wgd_factor: Mapping[str, int],
    pos_only: set[str],
    skip_leaves: set[str],
    *,
    gain_weight: int = 2,
) -> dict[str, dict[DirectedAdjacency, int]]:
    """WGD-aware asymmetric Sankoff DP for directed adjacency multiplicities.

    For joins where every node has ``min(cap[b1], cap[b2]) <= 1``, multiplicity
    is identically ``1`` (fast path with zero change on diploid panels).
    At post-WGD / post-WGT nodes (``min(cap[b1], cap[b2]) >= 2``), tracks
    copy-multiplied edge inheritance ``exp = min(ub_c, k * m_p)`` so duplicated
    subgenome adjacencies propagate intact across WGD/WGT branches and
    fractionation drops (``ub_c < m_p``) do not penalize ancestral copies.
    """
    post_nodes = list(root.traverse("postorder"))
    pre_nodes = list(root.traverse("preorder"))
    parent_of_name: dict[str, str] = {}
    for n in pre_nodes:
        for ch in n.children:
            parent_of_name[ch.name] = n.name

    # Precompute per-leaf total incident multiplicity per extremity for pos_only
    # uncontradicted upper-bound computation.
    leaf_ext_deg: dict[str, Counter[Extremity]] = {}
    for g, mults in l_dir_mult.items():
        deg: Counter[Extremity] = Counter()
        for (e1, e2), cnt in mults.items():
            if cnt > 0:
                deg[e1] += cnt
                deg[e2] += cnt
        leaf_ext_deg[g] = deg

    mult_by_node: dict[str, dict[DirectedAdjacency, int]] = {
        n.name: {} for n in pre_nodes
    }

    def _trans_mult(expected: int, target: int) -> int:
        if target == expected:
            return 0
        if target > expected:
            return gain_weight * (target - expected)
        return expected - target

    inf = 10**9
    for j in all_joins:
        st_j = join_state.get(j)
        if not st_j:
            continue
        (b1, _), (b2, _) = j
        e1, e2 = j
        present_nodes = [
            n.name
            for n in pre_nodes
            if st_j.get(n.name, False)
            and b1 in fams_by_node.get(n.name, set())
            and b2 in fams_by_node.get(n.name, set())
        ]
        if not present_nodes:
            continue

        ub_by_node: dict[str, int] = {}
        max_m = 1
        for n in pre_nodes:
            nid = n.name
            if not n.children:
                c1 = l_counts.get(nid, {}).get(b1, 0)
                c2 = l_counts.get(nid, {}).get(b2, 0)
                obs = l_dir_mult.get(nid, {}).get(j, 0)
                ub = max(obs, min(c1, c2))
            else:
                if (
                    st_j.get(nid, False)
                    and b1 in fams_by_node.get(nid, set())
                    and b2 in fams_by_node.get(nid, set())
                ):
                    ub = min(
                        max(1, node_counts.get(nid, {}).get(b1, 1)),
                        max(1, node_counts.get(nid, {}).get(b2, 1)),
                    )
                else:
                    ub = 0
            ub_by_node[nid] = ub
            if ub > max_m:
                max_m = ub

        if max_m <= 1:
            for nid in present_nodes:
                mult_by_node[nid][j] = 1
            continue

        ls_j = leaf_states_by_join.get(j, {})
        states = range(max_m + 1)
        dp: dict[str, list[int]] = {}
        for node in post_nodes:
            nid = node.name
            if not node.children:
                if nid in skip_leaves:
                    dp[nid] = [0] * (max_m + 1)
                    continue
                obs = min(max_m, l_dir_mult.get(nid, {}).get(j, 0))
                if obs == 0:
                    if ls_j.get(nid) is None:
                        dp[nid] = [0] * (max_m + 1)
                    else:
                        dp[nid] = [0 if m == 0 else inf for m in states]
                elif nid in pos_only:
                    c1 = l_counts.get(nid, {}).get(b1, obs)
                    c2 = l_counts.get(nid, {}).get(b2, obs)
                    other1 = max(0, leaf_ext_deg.get(nid, Counter())[e1] - obs)
                    other2 = max(0, leaf_ext_deg.get(nid, Counter())[e2] - obs)
                    max_uncontradicted = min(
                        max_m, max(obs, min(c1 - other1, c2 - other2))
                    )
                    dp[nid] = [
                        0 if obs <= m <= max_uncontradicted else inf
                        for m in states
                    ]
                else:
                    dp[nid] = [0 if m == obs else inf for m in states]
            else:
                ub = ub_by_node[nid]
                vec = [inf] * (max_m + 1)
                valid_m = (0,) if ub == 0 else range(1, ub + 1)
                for m in valid_m:
                    tot = 0
                    for ch in node.children:
                        cname = ch.name
                        ch_dp = dp[cname]
                        k = branch_wgd_factor.get(cname, 1)
                        ch_ub = ub_by_node[cname]
                        if not ch.children and (
                            cname in skip_leaves
                            or (
                                l_dir_mult.get(cname, {}).get(j, 0) == 0
                                and ls_j.get(cname) is None
                            )
                        ):
                            eff_ub = max_m
                        else:
                            eff_ub = ch_ub
                        exp = min(max_m, eff_ub, k * m)
                        best = min(
                            ch_dp[tc] + _trans_mult(exp, tc)
                            for tc in states
                            if ch_dp[tc] < inf
                        )
                        tot += best
                    vec[m] = tot
                dp[nid] = vec

        chosen_m: dict[str, int] = {}
        for node in pre_nodes:
            nid = node.name
            if not node.children:
                obs = min(max_m, l_dir_mult.get(nid, {}).get(j, 0))
                chosen_m[nid] = obs
                if obs > 0:
                    mult_by_node[nid][j] = obs
                continue
            ub = ub_by_node[nid]
            if ub == 0:
                chosen_m[nid] = 0
                continue
            valid_m = range(1, ub + 1)
            if node is root:
                best_m = min(valid_m, key=lambda m: (dp[nid][m], -m))
            else:
                k = branch_wgd_factor.get(nid, 1)
                exp = min(max_m, ub, k * chosen_m[parent_of_name[nid]])
                best_m = min(
                    valid_m,
                    key=lambda m: (
                        dp[nid][m] + _trans_mult(exp, m),
                        0 if m == exp else 1,
                        -m,
                    ),
                )
            chosen_m[nid] = best_m
            if best_m > 0:
                mult_by_node[nid][j] = best_m
    return mult_by_node


def reconstruct_directed_nodes(
    tree_newick: str,
    *,
    leaf_directed_adjacencies: dict[str, set[DirectedAdjacency] | Mapping[DirectedAdjacency, int]],
    leaf_families: dict[str, set[str]],
    unknown_leaf_families: dict[str, set[str]] | None = None,
    leaf_copy_counts: dict[str, dict[str, int]] | None = None,
    leaf_directed_multiplicities: dict[str, Mapping[DirectedAdjacency, int]] | None = None,
    wgd_annotations: PloidyModel | str | Path | Iterable[str] | None = None,
    corroborated_directed: Iterable[DirectedAdjacency] | None = None,
    corroborated_leaf_joins: dict[str, Iterable[DirectedAdjacency]] | None = None,
    corroborated_outgroup_joins: dict[str, Iterable[DirectedAdjacency]] | None = None,
    dollo_tiebreak: bool = True,
    coupled_rct_tiebreak: bool = True,
    positive_only_leaves: Iterable[str] | None = None,
    unassessed_leaves: Iterable[str] | None = None,
    censored_leaf_extremities: dict[str, Iterable[Extremity]] | None = None,
    leaf_weights: dict[str, float] | None = None,
    adjacency_weights: dict[DirectedAdjacency, float] | None = None,
    derived_eej_joins: Iterable[DirectedAdjacency] | None = None,
    branch_length_scaling: bool = False,
) -> NodesResult:
    """Directed signed-extremity Sankoff + atomic 2-break reconstruction (ARCHITECTURE §2.6)."""
    root = TreeNode.from_newick(tree_newick).ensure_node_names()
    pos_only, skip_leaves = set(positive_only_leaves or ()), set(unassessed_leaves or ())
    corrob = {canonical_directed_adjacency(a, b) for a, b in (corroborated_directed or ())}
    derived_eej = {
        canonical_directed_adjacency(a, b) for a, b in (derived_eej_joins or ())
    }
    annotated = _resolve_wgd_annotations(wgd_annotations)
    unused_annotations: list[str] = []
    if annotated:
        node_names = {n.name for n in root.traverse("preorder") if n.name}
        if unknown := sorted(set(annotated) - node_names):
            unused_annotations = list(unknown)
            for name in unknown:
                del annotated[name]
        if root.name in annotated:
            raise ValueError(f"node {root.name!r} is the tree root and has no incoming branch to carry a WGD annotation")

    leaves = set(_leaves(root))
    censored_ext: dict[str, set[Extremity]] = {
        g: set(exts)
        for g, exts in (censored_leaf_extremities or {}).items()
        if g in leaves
    }
    l_fams = {g: set(fs) for g, fs in leaf_families.items() if g in leaves}
    u_fams = {
        g: set(fs) for g, fs in (unknown_leaf_families or {}).items() if g in leaves
    }
    l_counts = {
        g: dict(leaf_copy_counts[g]) if (leaf_copy_counts and g in leaf_copy_counts) else {f: 1 for f in l_fams.get(g, ())}
        for g in l_fams
    }
    l_dir_mult: dict[str, dict[DirectedAdjacency, int]] = {}
    l_dir: dict[str, set[DirectedAdjacency]] = {}
    for g in l_fams:
        mults_g: Counter[DirectedAdjacency] = Counter()
        if leaf_directed_multiplicities is not None and g in leaf_directed_multiplicities:
            for (e1, e2), raw_cnt in leaf_directed_multiplicities[g].items():
                cnt = int(raw_cnt)
                if cnt > 0 and e1[0] != e2[0]:
                    mults_g[canonical_directed_adjacency(e1, e2)] += cnt
        raw_adj = leaf_directed_adjacencies.get(g, ())
        if isinstance(raw_adj, Mapping):
            for (e1, e2), raw_cnt in raw_adj.items():
                cnt = int(raw_cnt)
                if cnt > 0 and e1[0] != e2[0]:
                    canon = canonical_directed_adjacency(e1, e2)
                    if canon not in mults_g:
                        mults_g[canon] = cnt
        else:
            for e1, e2 in raw_adj:
                if e1[0] != e2[0]:
                    canon = canonical_directed_adjacency(e1, e2)
                    if canon not in mults_g:
                        mults_g[canon] = 1
        l_dir_mult[g] = dict(mults_g)
        l_dir[g] = set(mults_g)
    corrob_by_leaf: dict[str, set[DirectedAdjacency]] = {
        g: {canonical_directed_adjacency(e1, e2) for e1, e2 in js if e1[0] != e2[0]}
        for g, js in (corroborated_leaf_joins or {}).items()
        if g in l_fams
    }
    corrob_og_by_leaf: dict[str, set[DirectedAdjacency]] = {
        g: {canonical_directed_adjacency(e1, e2) for e1, e2 in js if e1[0] != e2[0]}
        for g, js in (corroborated_outgroup_joins or {}).items()
        if g in l_fams
    }
    l_dir_ev = {
        g: (l_dir[g] | corrob_by_leaf.get(g, set()))
        for g in l_fams
    }
    all_families = {f for fs in l_fams.values() for f in fs}
    # Corroboration is ancestral evidence, not a requirement to mutate a leaf
    # graph.  Keep validated joins in the character matrix even when occupied
    # leaf extremities correctly veto their physical graph injection.
    all_joins = sorted({j for js in l_dir_ev.values() for j in js} | corrob)

    # 1. Family presence Sankoff (absent != unknown: filtered-below-threshold blocks are None)
    parent_of_all: dict[str, str | None] = {root.name: None}
    for n in root.traverse("preorder"):
        for ch in n.children:
            parent_of_all[ch.name] = n.name
    internal_node_ids = {n.name for n in root.traverse("preorder") if n.children}
    family_state: dict[str, dict[str, bool]] = {}
    for fam in sorted(all_families):
        fls: dict[str, bool | None] = {
            g: (
                None if g in skip_leaves
                else True if fam in fs
                else None if (g in pos_only or fam in u_fams.get(g, ()))
                else False
            )
            for g, fs in l_fams.items()
        }
        for g in skip_leaves:
            fls.setdefault(g, None)
        fst = _sankoff(root, fls, dollo_tiebreak=dollo_tiebreak)[0]
        if dollo_tiebreak:
            # Strict Dollo path bridging for family presence: prevent impossible
            # loss + exact re-invention of a synteny block on u -> ... -> v.
            true_n = {nid for nid, on in fst.items() if on}
            if len(true_n) >= 2:
                for v in list(true_n):
                    path: list[str] = []
                    cur = parent_of_all.get(v)
                    while cur is not None and cur not in true_n:
                        path.append(cur)
                        cur = parent_of_all.get(cur)
                    if cur is not None:
                        for mid_nid in path:
                            if mid_nid in internal_node_ids:
                                fst[mid_nid] = True
                                true_n.add(mid_nid)
        family_state[fam] = fst
    fams_by_node = {n.name: {f for f, st in family_state.items() if st.get(n.name, False)} for n in root.traverse("preorder")}

    # 2. Directed-extremity Sankoff (strict parsimony first, then degree-1 compatible Dollo + 2-break tiebreak)
    join_state: dict[DirectedAdjacency, dict[str, bool]] = {}
    amb_by_join: dict[DirectedAdjacency, list[dict]] = {}
    tied_nodes_by_join: dict[DirectedAdjacency, set[str]] = {}
    true_pref_by_join: dict[DirectedAdjacency, set[str]] = {}
    leaf_states_by_join: dict[DirectedAdjacency, dict[str, bool | None]] = {}
    unassessed: list[dict] = []
    for j in all_joins:
        (a_b, a_e), (b_b, b_e) = j
        e1, e2 = (a_b, a_e), (b_b, b_e)
        leaf_states: dict[str, bool | None] = {
            g: (
                None if g in skip_leaves
                else True if j in js
                else None if (
                    g in pos_only
                    or j in corrob_by_leaf.get(g, ())
                    or a_b not in l_fams[g]
                    or b_b not in l_fams[g]
                    or (e1 in censored_ext.get(g, ()) and e2 in censored_ext.get(g, ()))
                )
                else False
            )
            for g, js in l_dir.items()
        }
        for g in skip_leaves:
            leaf_states.setdefault(g, None)
        if leaf_states and all(s is None for s in leaf_states.values()):
            unassessed.append({"character": f"directed:{a_b}:{a_e}~{b_b}:{b_e}", "leaves": sorted(g for g, s in leaf_states.items() if s is None)})
            continue
        leaf_states_by_join[j] = leaf_states
        jtied: set[str] = set()
        jtpref: set[str] = set()
        states, amb = _sankoff(
            root,
            leaf_states,
            tiebreak=(j in corrob and j not in derived_eej),
            dollo_tiebreak=False,
            tied_nodes_out=jtied,
            strict_true_pref_out=jtpref,
            branch_length_scaling=branch_length_scaling,
        )
        join_state[j] = states
        amb_by_join[j] = [{**a, "character": f"directed:{a_b}:{a_e}~{b_b}:{b_e}"} for a in amb]
        tied_nodes_by_join[j] = jtied
        true_pref_by_join[j] = jtpref

    # 3. Copy counts (WGD-aware asymmetric Sankoff, absent != unknown) — computed
    # before Pass 2 so pure cycle pruning and acyclicity guards know exact
    # per-node copy capacities.
    node_counts = _reconstruct_copy_counts(
        root, l_counts, annotated, pos_only, skip_leaves, unknown_leaf_families=u_fams
    )

    # Track occupied extremities per node with copy-capacity awareness so
    # Dollo / 2-break tiebreaks respect extremity capacity ``cap[b]`` (identical
    # to degree <= 1 on diploid nodes while allowing multi-copy subgenomes at
    # cap >= 2 internal nodes).
    occ_ext: dict[str, Counter[Extremity]] = defaultdict(Counter)

    def _ext_cap(nid: str, ext: Extremity) -> int:
        return max(1, node_counts.get(nid, {}).get(ext[0], 1))

    def _ext_full(nid: str, ext: Extremity) -> bool:
        return occ_ext[nid][ext] >= _ext_cap(nid, ext)

    def _occ_total() -> int:
        return sum(sum(c.values()) for c in occ_ext.values())

    for (e1, e2), st in join_state.items():
        for nid, on in st.items():
            if on and e1[0] in fams_by_node.get(nid, set()) and e2[0] in fams_by_node.get(nid, set()):
                occ_ext[nid][e1] += 1
                occ_ext[nid][e2] += 1

    # Prune pure cycle-closing Pass-1 joins (rejected by _select_directed_joins
    # solely due to closing a circular cap=1 chromosome, with zero degree-conflict
    # competitors at either extremity) so an impossible circular edge never holds
    # an extremity in occ_ext and blocks a valid acyclic linear join in Pass 2.
    for nobj in root.traverse("preorder"):
        if not nobj.children:
            continue
        nid = nobj.name
        nfams = fams_by_node.get(nid, set())
        p1_adjs = {
            j for j, st in join_state.items()
            if st.get(nid, False) and j[0][0] in nfams and j[1][0] in nfams
        }
        if not p1_adjs:
            continue
        caps_p1 = {f: max(1, node_counts[nid].get(f, 1)) for f in nfams}
        w_p1 = (
            dict(adjacency_weights)
            if adjacency_weights is not None
            else _node_clade_join_weights(
                nobj, p1_adjs, l_dir_ev, l_fams, pos_only, skip_leaves, corrob, leaf_weights=leaf_weights
            )
        )
        sel_p1 = _select_directed_joins(p1_adjs, w_p1, caps_p1)
        rejected_p1 = p1_adjs - sel_p1
        if not rejected_p1:
            continue
        deg_p1: Counter[Extremity] = Counter(e for j in p1_adjs for e in j)
        for j in sorted(rejected_p1):
            e1, e2 = j
            if (
                deg_p1[e1] == 1
                and deg_p1[e2] == 1
                and caps_p1.get(e1[0], 1) == 1
                and caps_p1.get(e2[0], 1) == 1
            ):
                join_state[j] = {**join_state[j], nid: False}
                if occ_ext[nid][e1] > 0:
                    occ_ext[nid][e1] -= 1
                if occ_ext[nid][e2] > 0:
                    occ_ext[nid][e2] -= 1

    def _apply_unique_free_joins(cands_by_node: dict[str, set[DirectedAdjacency]]) -> None:
        for nid, cand_set in sorted(cands_by_node.items()):
            cands = sorted(cand_set)
            ext_demand: dict[Extremity, int] = defaultdict(int)
            for e1, e2 in cands:
                ext_demand[e1] += 1
                ext_demand[e2] += 1
            nfams = fams_by_node.get(nid, set())
            caps_n = node_counts.get(nid, {})
            uf: dict[str, str] = {}
            c_int: dict[str, int] = {}
            c_ext: dict[str, int] = {}

            def _uf_find(x: str) -> str:
                if x not in uf:
                    uf[x] = x
                    c_int[x] = max(1, caps_n.get(x, 1))
                    c_ext[x] = 0
                    return x
                while uf[x] != x:
                    uf[x] = uf[uf[x]]
                    x = uf[x]
                return x

            for (a1, a2), st in join_state.items():
                if (
                    st.get(nid, False)
                    and a1[0] in nfams
                    and a2[0] in nfams
                ):
                    r1, r2 = _uf_find(a1[0]), _uf_find(a2[0])
                    if r1 == r2:
                        c_ext[r1] += 1
                    else:
                        uf[r2] = r1
                        c_int[r1] += c_int.pop(r2)
                        c_ext[r1] += c_ext.pop(r2) + 1
            for j in cands:
                e1, e2 = j
                cap1 = max(1, caps_n.get(e1[0], 1))
                cap2 = max(1, caps_n.get(e2[0], 1))
                if (
                    occ_ext[nid][e1] + ext_demand[e1] > cap1
                    or occ_ext[nid][e2] + ext_demand[e2] > cap2
                ):
                    continue
                if _ext_full(nid, e1) or _ext_full(nid, e2):
                    continue
                r1, r2 = _uf_find(e1[0]), _uf_find(e2[0])
                if r1 == r2:
                    if c_ext[r1] + 1 >= c_int[r1]:
                        continue
                else:
                    if (c_ext[r1] + c_ext[r2] + 1) >= (c_int[r1] + c_int[r2]):
                        continue
                join_state[j] = {**join_state[j], nid: True}
                occ_ext[nid][e1] += 1
                occ_ext[nid][e2] += 1
                if r1 == r2:
                    c_ext[r1] += 1
                else:
                    uf[r2] = r1
                    c_int[r1] += c_int.pop(r2)
                    c_ext[r1] += c_ext.pop(r2) + 1
                amb_by_join[j] = [it for it in amb_by_join.get(j, ()) if it.get("child") != nid]

    # Pass 2a: staged asymmetric Dollo parsimony with per-outgroup spanning
    # corroboration and strict mutual-exclusion guard on still-free internal
    # extremities:
    #   1. (1:1, dollo_tiebreak=True) — unit-cost Dollo tiebreak + Pass-2
    #      per-outgroup spanning evidence;
    #   2. (2:1, strict) — strict 2:1 Dollo (recovers 2-clade joins with 1 loss
    #      while rejecting 2-gain vs 2-loss convergent ties);
    #   3. (3:1, strict, >=3 descendant carriers) — recovers deep multi-clade
    #      joins carried by >=3 extant leaves without admitting 2-leaf EEJ homoplasy;
    #   4. (6:1, strict, >=2 multi-species tree sides around node) — recovers
    #      deep multi-clade joins separated by scattered caterpillar losses only
    #      when >=2 independent tree components around `nid` each carry >=2 extant
    #      carriers (immune to 1-leaf homoplasy and bounded strictly <= MRCA).
    # Leaf graphs stay unmodified and competing candidates stay open (Hard Rule #7).
    derived_eej_resolutions: list[dict] = []
    seen_derived_eej_res: set[tuple[str, DirectedAdjacency]] = set()
    if derived_eej:
        desc_by_n = {
            n.name: frozenset(_leaves(n))
            for n in root.traverse("preorder")
            if n.children
        }
        child_desc_by_n = {
            n.name: tuple(frozenset(_leaves(ch)) for ch in n.children)
            for n in root.traverse("preorder")
            if n.children
        }
        for j in sorted(derived_eej):
            if j not in leaf_states_by_join:
                continue
            ls_j = leaf_states_by_join[j]
            true_lf = frozenset(g for g, v in ls_j.items() if v is True)
            e1, e2 = j
            for nid in sorted(tied_nodes_by_join.get(j, ())):
                if nid not in desc_by_n or join_state[j].get(nid, False):
                    continue
                active_sides = sum(
                    1 for ch_lf in child_desc_by_n[nid] if true_lf & ch_lf
                ) + (1 if (true_lf - desc_by_n[nid]) else 0)
                if active_sides <= 1 and (nid, j) not in seen_derived_eej_res:
                    seen_derived_eej_res.add((nid, j))
                    amb_by_join[j] = [
                        it for it in amb_by_join.get(j, ()) if it.get("child") != nid
                    ]
                    derived_eej_resolutions.append({
                        "node": nid,
                        "kind": "derived_eej_scar_polarity",
                        "join": f"{e1[0]}:{e1[1]}~{e2[0]}:{e2[1]}",
                    })
    if dollo_tiebreak:
        internal_ids = {n.name for n in root.traverse("preorder") if n.children}
        desc_leaves_by_node = {
            n.name: frozenset(_leaves(n))
            for n in root.traverse("preorder")
            if n.children
        }
        child_desc_leaves_by_node = {
            n.name: tuple(frozenset(_leaves(ch)) for ch in n.children)
            for n in root.traverse("preorder")
            if n.children
        }
        ls2_by_join: dict[DirectedAdjacency, dict[str, bool | None]] = {}
        for j, leaf_states in leaf_states_by_join.items():
            ls2 = leaf_states
            if corrob_og_by_leaf:
                patched_ls: dict[str, bool | None] | None = None
                for g in leaf_states:
                    if leaf_states[g] is not True and j in corrob_og_by_leaf.get(g, ()):
                        if patched_ls is None:
                            patched_ls = dict(leaf_states)
                        patched_ls[g] = True
                if patched_ls is not None:
                    ls2 = patched_ls
            ls2_by_join[j] = ls2
        for gain_cost, stage_dollo_tb, min_desc_true, min_multi_sides in (
            (1, True, 0, 0),
            (2, False, 0, 0),
            (3, False, 3, 0),
            (6, False, 0, 2),
        ):
            dollo_by_node: dict[str, set[DirectedAdjacency]] = defaultdict(set)
            for j, ls2 in ls2_by_join.items():
                is_derived_eej = j in derived_eej
                true_leaves = (
                    frozenset(g for g, v in ls2.items() if v is True)
                    if (min_desc_true > 0 or min_multi_sides > 0 or is_derived_eej)
                    else None
                )
                if min_multi_sides > 0 and (
                    true_leaves is None or len(true_leaves) < 2 * min_multi_sides
                ):
                    continue
                d_states, _ = _sankoff(
                    root,
                    ls2,
                    tiebreak=j in corrob,
                    dollo_tiebreak=stage_dollo_tb,
                    gain_cost=gain_cost,
                    loss_cost=1,
                    branch_length_scaling=branch_length_scaling,
                )
                e1, e2 = j
                for nid, on in d_states.items():
                    if not on or join_state[j].get(nid, False) or nid not in internal_ids:
                        continue
                    if is_derived_eej and true_leaves is not None:
                        active_sides = sum(
                            1
                            for ch_leaves in child_desc_leaves_by_node[nid]
                            if true_leaves & ch_leaves
                        ) + (1 if (true_leaves - desc_leaves_by_node[nid]) else 0)
                        if active_sides <= 1:
                            if (nid, j) not in seen_derived_eej_res:
                                seen_derived_eej_res.add((nid, j))
                                amb_by_join[j] = [
                                    it
                                    for it in amb_by_join.get(j, ())
                                    if it.get("child") != nid
                                ]
                                derived_eej_resolutions.append({
                                    "node": nid,
                                    "kind": "derived_eej_scar_polarity",
                                    "join": f"{e1[0]}:{e1[1]}~{e2[0]}:{e2[1]}",
                                })
                            continue
                    if (
                        min_desc_true > 0
                        and true_leaves is not None
                        and len(true_leaves & desc_leaves_by_node[nid]) < min_desc_true
                    ):
                        continue
                    if min_multi_sides > 0 and true_leaves is not None:
                        side_counts = [
                            len(true_leaves & ch_leaves)
                            for ch_leaves in child_desc_leaves_by_node[nid]
                        ]
                        out_count = len(true_leaves - desc_leaves_by_node[nid])
                        if out_count > 0:
                            side_counts.append(out_count)
                        if sum(1 for sc in side_counts if sc >= 2) < min_multi_sides:
                            continue
                    nfams = fams_by_node.get(nid, set())
                    if e1[0] not in nfams or e2[0] not in nfams:
                        continue
                    if _ext_full(nid, e1) or _ext_full(nid, e2):
                        continue
                    dollo_by_node[nid].add(j)
            _apply_unique_free_joins(dollo_by_node)

    # Pass 2b: strict Dollo path bridging & 2-child MRCA closure — if a directed
    # join is already True at an ancestor u and a strict descendant v, bridge
    # intermediate free-extremity internal nodes on u -> ... -> v; also close a
    # free internal parent when >=2 direct children already carry the join
    # (strictly saves >=1 step even under 1:1 parsimony).
    def _bridge_dollo_paths() -> None:
        if not dollo_tiebreak:
            return
        all_internal = [n for n in root.traverse("postorder") if n.children]
        while True:
            bridge_by_node: dict[str, set[DirectedAdjacency]] = defaultdict(set)
            for j, st in join_state.items():
                e1, e2 = j
                true_nodes = {nid for nid, on in st.items() if on}
                if len(true_nodes) < 2:
                    continue
                for v in true_nodes:
                    path: list[str] = []
                    cur = parent_of_all.get(v)
                    while cur is not None and cur not in true_nodes:
                        path.append(cur)
                        cur = parent_of_all.get(cur)
                    if cur is None or not path:
                        continue
                    for nid in path:
                        if nid not in internal_node_ids:
                            continue
                        nfams = fams_by_node.get(nid, set())
                        if e1[0] not in nfams or e2[0] not in nfams:
                            continue
                        if _ext_full(nid, e1) or _ext_full(nid, e2):
                            continue
                        bridge_by_node[nid].add(j)
                for nobj in all_internal:
                    nid = nobj.name
                    if nid in true_nodes:
                        continue
                    nfams = fams_by_node.get(nid, set())
                    if e1[0] not in nfams or e2[0] not in nfams:
                        continue
                    if _ext_full(nid, e1) or _ext_full(nid, e2):
                        continue
                    if sum(1 for ch in nobj.children if ch.name in true_nodes) >= 2:
                        bridge_by_node[nid].add(j)
            before = _occ_total()
            _apply_unique_free_joins(bridge_by_node)
            if _occ_total() == before:
                break

    _bridge_dollo_paths()

    # Native 2-break (RCT / INV) coupled tie-breaking on extremity quadruples (postorder).
    # Iterates to fixed point per node using live join_state + Pass-2a/2b resolutions
    # (not restricted to stale Pass-1 ties), propagating into both True-preferring
    # and tied children while keeping competing candidates strictly open (Rule #7).
    coupled_resolutions: list[dict] = list(derived_eej_resolutions)
    if coupled_rct_tiebreak and join_state:
        node_by_name = {n.name: n for n in root.traverse("preorder")}
        postorder_nodes = [n for n in root.traverse("postorder") if n.children]
        join_set = set(join_state)
        while True:
            outer_applied = False
            for nobj in postorder_nodes:
                nid = nobj.name
                nfams = fams_by_node.get(nid, set())
                child_names = [ch.name for ch in nobj.children]
                while True:
                    present_j = [
                        j for j in sorted(join_state)
                        if join_state[j].get(nid, False) and j[0][0] in nfams and j[1][0] in nfams
                    ]
                    cand_cd_list = [
                        j for j in sorted(join_state)
                        if not join_state[j].get(nid, False)
                        and j[0][0] in nfams
                        and j[1][0] in nfams
                        and not _ext_full(nid, j[0])
                        and not _ext_full(nid, j[1])
                    ]
                    matched_round: list[tuple[DirectedAdjacency, DirectedAdjacency]] = []
                    for j_cd in cand_cd_list:
                        e3, e4 = j_cd

                        def _child_has_join(ch: str, j_q: DirectedAdjacency) -> bool:
                            if ch not in internal_node_ids:
                                return j_q in l_dir.get(ch, ())
                            return bool(join_state[j_q].get(ch, False))

                        def _child_supports_join(ch: str, j_q: DirectedAdjacency, allow_tied: bool = False) -> bool:
                            if _child_has_join(ch, j_q):
                                return True
                            if ch in corrob_og_by_leaf and j_q in corrob_og_by_leaf[ch]:
                                return True
                            qe1, qe2 = j_q
                            if (
                                qe1[0] not in fams_by_node.get(ch, set())
                                or qe2[0] not in fams_by_node.get(ch, set())
                                or _ext_full(ch, qe1)
                                or _ext_full(ch, qe2)
                            ):
                                return False
                            if ch in true_pref_by_join.get(j_q, set()):
                                return True
                            return allow_tied and ch in tied_nodes_by_join.get(j_q, set())

                        if not any(_child_supports_join(ch, j_cd, allow_tied=True) for ch in child_names):
                            continue

                        matched = None
                        for j_ab in present_j:
                            e1, e2 = j_ab
                            if len({e1, e2, e3, e4}) != 4:
                                continue
                            for x1, x2 in (
                                (canonical_directed_adjacency(e1, e3), canonical_directed_adjacency(e2, e4)),
                                (canonical_directed_adjacency(e1, e4), canonical_directed_adjacency(e2, e3)),
                            ):
                                if (
                                    x1 not in join_set
                                    or x2 not in join_set
                                    or join_state[x1].get(nid, False)
                                    or join_state[x2].get(nid, False)
                                ):
                                    continue
                                anc_c = {
                                    ch for ch in child_names
                                    if _child_supports_join(ch, j_ab)
                                    and _child_supports_join(ch, j_cd, allow_tied=True)
                                    and not _child_has_join(ch, x1)
                                    and not _child_has_join(ch, x2)
                                }
                                der_c = {
                                    ch for ch in child_names
                                    if not _child_has_join(ch, j_ab)
                                    and not _child_has_join(ch, j_cd)
                                    and _child_supports_join(ch, x1)
                                    and _child_supports_join(ch, x2)
                                }
                                if any(c1 != c2 for c1 in anc_c for c2 in der_c):
                                    matched = j_ab
                                    break
                            if matched is not None:
                                break
                        if matched is not None:
                            matched_round.append((j_cd, matched))

                    if not matched_round:
                        break
                    ext_demand_2b: Counter[Extremity] = Counter()
                    for j_cd, _ in matched_round:
                        ext_demand_2b[j_cd[0]] += 1
                        ext_demand_2b[j_cd[1]] += 1
                    applied_any = False
                    for j_cd, anchor_ab in matched_round:
                        e3, e4 = j_cd
                        if (
                            occ_ext[nid][e3] + ext_demand_2b[e3] > _ext_cap(nid, e3)
                            or occ_ext[nid][e4] + ext_demand_2b[e4] > _ext_cap(nid, e4)
                        ):
                            continue
                        if _ext_full(nid, e3) or _ext_full(nid, e4):
                            continue
                        tpref_cd = true_pref_by_join.get(j_cd, set())
                        tied_cd = tied_nodes_by_join.get(j_cd, set())
                        # Set nid to True and propagate down into True-preferring or
                        # tied descendants that only held False while nid was unresolved.
                        stack = [nid]
                        while stack:
                            cur_id = stack.pop()
                            if join_state[j_cd].get(cur_id, False):
                                continue
                            cfams = fams_by_node.get(cur_id, set())
                            if (
                                e3[0] not in cfams
                                or e4[0] not in cfams
                                or _ext_full(cur_id, e3)
                                or _ext_full(cur_id, e4)
                            ):
                                continue
                            join_state[j_cd] = {**join_state[j_cd], cur_id: True}
                            occ_ext[cur_id][e3] += 1
                            occ_ext[cur_id][e4] += 1
                            amb_by_join[j_cd] = [
                                it for it in amb_by_join.get(j_cd, ()) if it.get("child") != cur_id
                            ]
                            for ch_obj in node_by_name[cur_id].children:
                                if not ch_obj.children:
                                    continue
                                if not join_state[j_cd].get(ch_obj.name, False) and (
                                    ch_obj.name in tpref_cd or ch_obj.name in tied_cd
                                ):
                                    stack.append(ch_obj.name)
                        coupled_resolutions.append({
                            "node": nid,
                            "resolved_join": [f"{e3[0]}:{e3[1]}", f"{e4[0]}:{e4[1]}"],
                            "anchor_join": [
                                f"{anchor_ab[0][0]}:{anchor_ab[0][1]}",
                                f"{anchor_ab[1][0]}:{anchor_ab[1][1]}",
                            ],
                        })
                        applied_any = True
                        outer_applied = True
                    if not applied_any:
                        break
            before_bridge = _occ_total()
            _bridge_dollo_paths()
            if not outer_applied and _occ_total() == before_bridge:
                break

    wgd_scope: set[str] = set()

    def mark_wgd_scope(node: TreeNode, inherited: bool = False) -> None:
        inherited = inherited or node.name in annotated
        if inherited:
            wgd_scope.add(node.name)
        for child in node.children:
            mark_wgd_scope(child, inherited)

    mark_wgd_scope(root)

    def node_dir_adjs(nid: str) -> set[DirectedAdjacency]:
        fh = fams_by_node[nid]
        return {j for j, st in join_state.items() if st.get(nid, False) and j[0][0] in fh and j[1][0] in fh}

    parent_of_node: dict[str, str | None] = {root.name: None}
    for n in root.traverse("preorder"):
        for ch in n.children:
            parent_of_node[ch.name] = n.name

    def _ancestor_rel_sign(start_nid: str, b1: str, b2: str) -> int | None:
        """Relative strand sign (+1 same, -1 opposite) of (b1, b2) on nearest ancestor chromosome."""
        cur = parent_of_node.get(start_nid)
        while cur is not None:
            st_cur = nodes.get(cur)
            if st_cur is not None:
                for ch_ori in st_cur.oriented_chromosomes:
                    oris_1 = [o for blk, o in ch_ori if blk == b1 and o in ("+", "-")]
                    oris_2 = [o for blk, o in ch_ori if blk == b2 and o in ("+", "-")]
                    if len(oris_1) == 1 and len(oris_2) == 1:
                        return 1 if oris_1[0] == oris_2[0] else -1
            cur = parent_of_node.get(cur)
        return None

    def _resolve_intrachrom_inversion_polarity(
        node_obj: TreeNode,
        proposed: set[DirectedAdjacency],
        fams_here: set[str],
        caps_here: dict[str, int],
    ) -> set[DirectedAdjacency]:
        """Pass 2c: Polarize single- or multi-block inversion ties via ancestor strand sign.

        Covers both interior two-flank inversions (``u~L, R~v`` vs ``u~R, L~v``)
        and terminal one-flank inversions (``u~L`` vs ``u~R``) of any maximal
        single-copy linear segment ``C = [b_0(o_0), ..., b_{k-1}(o_{k-1})]``
        whose endpoints ``L, R`` are free at ``node_obj``.  Only accepted when
        the nearest ancestor strictly polarizes ``C``'s relative strand sign
        against the flank(s); exact ties remain open (Hard Rule #7).
        """
        if len(node_obj.children) < 2 or parent_of_node.get(node_obj.name) is None:
            return proposed
        nid = node_obj.name
        updated = set(proposed)
        occ: set[Extremity] = {e for e1, e2 in updated for e in (e1, e2)}
        uf_p: dict[str, str] = {f: f for f in fams_here}

        def _uf_find(x: str) -> str:
            while uf_p[x] != x:
                uf_p[x] = uf_p[uf_p[x]]
                x = uf_p[x]
            return x

        for e1, e2 in updated:
            r1, r2 = _uf_find(e1[0]), _uf_find(e2[0])
            if r1 != r2:
                uf_p[r2] = r1

        def _linear_components() -> list[tuple[list[tuple[str, str]], Extremity, Extremity]]:
            """Extract all maximal single-copy linear components with free ends."""
            nbrs: dict[Extremity, list[Extremity]] = defaultdict(list)
            for e1, e2 in updated:
                nbrs[e1].append(e2)
                nbrs[e2].append(e1)
            visited: set[str] = set()
            comps: list[tuple[list[tuple[str, str]], Extremity, Extremity]] = []
            for b0 in sorted(fams_here):
                if b0 in visited or max(caps_here.get(b0, 1), 1) != 1:
                    continue
                deg_h = len(nbrs.get((b0, "h"), ()))
                deg_t = len(nbrs.get((b0, "t"), ()))
                if deg_h > 1 or deg_t > 1 or (deg_h == 1 and deg_t == 1):
                    continue
                # Start from a free extremity of b0
                if deg_h == 0:
                    start_ori = "+"
                    le: Extremity = (b0, "h")
                    exit_ext: Extremity = (b0, "t")
                else:
                    start_ori = "-"
                    le = (b0, "t")
                    exit_ext = (b0, "h")
                path: list[tuple[str, str]] = [(b0, start_ori)]
                seen_local = {b0}
                valid_path = True
                while True:
                    nxts = nbrs.get(exit_ext, [])
                    if not nxts:
                        re = exit_ext
                        break
                    if len(nxts) != 1:
                        valid_path = False
                        break
                    nb_b, nb_end = nxts[0]
                    if nb_b in seen_local or max(caps_here.get(nb_b, 1), 1) != 1:
                        valid_path = False
                        break
                    if len(nbrs.get((nb_b, "h"), ())) > 1 or len(nbrs.get((nb_b, "t"), ())) > 1:
                        valid_path = False
                        break
                    seen_local.add(nb_b)
                    if nb_end == "h":
                        path.append((nb_b, "+"))
                        exit_ext = (nb_b, "t")
                    else:
                        path.append((nb_b, "-"))
                        exit_ext = (nb_b, "h")
                if not valid_path:
                    continue
                visited.update(seen_local)
                # Canonicalize direction so le <= re
                if re < le:
                    path = [(b, "-" if o == "+" else "+") for b, o in reversed(path)]
                    le, re = re, le
                comps.append((path, le, re))
            return comps

        child_adj_map = {
            ch.name: (node_dir_adjs(ch.name) if ch.children else l_dir.get(ch.name, set()))
            for ch in node_obj.children
        }

        # Pass 2c-1: Interior two-flank inversion polarity for single- or multi-block segments
        for comp, le, re in _linear_components():
            if le in occ or re in occ:
                continue
            comp_blks = {b for b, _ in comp}
            flank_pairs: set[tuple[Extremity, Extremity]] = set()
            plus_children: list[str] = []
            minus_children: list[str] = []
            conflict_child = False
            for ch in node_obj.children:
                cname = ch.name
                if cname in skip_leaves:
                    continue
                cfams = fams_by_node.get(cname, set())
                if le[0] not in cfams or re[0] not in cfams:
                    continue
                cadjs = child_adj_map[cname]
                l_nbrs = [
                    (e2 if e1 == le else e1)
                    for e1, e2 in cadjs
                    if e1 == le or e2 == le
                ]
                r_nbrs = [
                    (e2 if e1 == re else e1)
                    for e1, e2 in cadjs
                    if e1 == re or e2 == re
                ]
                if len(l_nbrs) != 1 or len(r_nbrs) != 1:
                    if cname not in pos_only:
                        conflict_child = True
                        break
                    continue
                el, er = l_nbrs[0], r_nbrs[0]
                if (
                    el[0] == er[0]
                    or el[0] in comp_blks
                    or er[0] in comp_blks
                    or el[0] not in fams_here
                    or er[0] not in fams_here
                    or el in occ
                    or er in occ
                    or max(caps_here.get(el[0], 1), 1) != 1
                    or max(caps_here.get(er[0], 1), 1) != 1
                ):
                    conflict_child = True
                    break
                u_ext, v_ext = (el, er) if el < er else (er, el)
                flank_pairs.add((u_ext, v_ext))
                if el == u_ext and er == v_ext:
                    plus_children.append(cname)
                else:
                    minus_children.append(cname)
            if conflict_child or len(flank_pairs) != 1 or not plus_children or not minus_children:
                continue
            u_ext, v_ext = next(iter(flank_pairs))
            # Cycle guard: u_ext, comp, and v_ext must lie on 3 distinct components
            ru, rv, rc = _uf_find(u_ext[0]), _uf_find(v_ext[0]), _uf_find(le[0])
            if ru == rv or ru == rc or rv == rc:
                continue
            # Score ancestor relative strand sign across all blocks in comp:
            # Along u -> comp(+) -> v: u exits with s_u (+1 if 't' else -1),
            # v enters with s_v (+1 if 'h' else -1), and block b_j has orientation s_j.
            s_u = 1 if u_ext[1] == "t" else -1
            s_v = 1 if v_ext[1] == "h" else -1
            score_plus = 0
            score_minus = 0
            for blk_j, ori_j in comp:
                s_j = 1 if ori_j == "+" else -1
                anc_u = _ancestor_rel_sign(nid, u_ext[0], blk_j)
                if anc_u is not None:
                    if anc_u == s_u * s_j:
                        score_plus += 1
                    elif anc_u == -s_u * s_j:
                        score_minus += 1
                anc_v = _ancestor_rel_sign(nid, blk_j, v_ext[0])
                if anc_v is not None:
                    if anc_v == s_j * s_v:
                        score_plus += 1
                    elif anc_v == -s_j * s_v:
                        score_minus += 1
            if score_plus == score_minus:
                continue  # Exact symmetric tie stays open (Hard Rule #7)
            if score_plus > score_minus:
                j1 = canonical_directed_adjacency(u_ext, le)
                j2 = canonical_directed_adjacency(re, v_ext)
            else:
                j1 = canonical_directed_adjacency(u_ext, re)
                j2 = canonical_directed_adjacency(le, v_ext)
            updated.add(j1)
            updated.add(j2)
            occ.update((u_ext, v_ext, le, re))
            for a_b, b_b in ((u_ext[0], le[0]), (re[0], v_ext[0])):
                ra, rb = _uf_find(a_b), _uf_find(b_b)
                if ra != rb:
                    uf_p[rb] = ra
            for j_acc in (j1, j2):
                if j_acc in join_state:
                    join_state[j_acc] = {**join_state[j_acc], nid: True}
                    amb_by_join[j_acc] = [
                        it for it in amb_by_join.get(j_acc, ()) if it.get("child") != nid
                    ]
            coupled_resolutions.append({
                "node": nid,
                "kind": "intrachromosomal_inversion_polarity",
                "block": comp[0][0] if len(comp) == 1 else f"{comp[0][0]}..{comp[-1][0]}",
                "flanks": [f"{u_ext[0]}:{u_ext[1]}", f"{v_ext[0]}:{v_ext[1]}"],
                "chosen_joins": [
                    f"{j1[0][0]}:{j1[0][1]}~{j1[1][0]}:{j1[1][1]}",
                    f"{j2[0][0]}:{j2[0][1]}~{j2[1][0]}:{j2[1][1]}",
                ],
                "scores": {"plus": score_plus, "minus": score_minus},
            })

        # Pass 2c-2: Terminal single- or multi-block inversion polarity — when
        # every assessed child bonds the exact same free extremity `u_ext` to a
        # free linear segment `comp` differing solely in orientation (`u_ext~L`
        # vs `u_ext~R`), polarize via ancestor relative strand sign; unpolarized
        # ties remain open (Hard Rule #7).
        term_cands: list[tuple[list[tuple[str, str]], Extremity, DirectedAdjacency, int, int]] = []
        term_u_demand: Counter[Extremity] = Counter()
        for comp, le, re in _linear_components():
            if le in occ or re in occ:
                continue
            comp_blks = {b for b, _ in comp}
            u_cands: set[Extremity] | None = None
            child_side_by_u: dict[Extremity, dict[str, str]] = defaultdict(dict)
            conflict_child = False
            for ch in node_obj.children:
                cname = ch.name
                if cname in skip_leaves:
                    continue
                cfams = fams_by_node.get(cname, set())
                if le[0] not in cfams or re[0] not in cfams:
                    continue
                cadjs = child_adj_map[cname]
                l_nbrs = [
                    (e2 if e1 == le else e1)
                    for e1, e2 in cadjs
                    if e1 == le or e2 == le
                ]
                r_nbrs = [
                    (e2 if e1 == re else e1)
                    for e1, e2 in cadjs
                    if e1 == re or e2 == re
                ]
                cand_u = [
                    (u, "L")
                    for u in l_nbrs
                    if u[0] not in comp_blks
                    and u[0] in fams_here
                    and u not in occ
                    and max(caps_here.get(u[0], 1), 1) == 1
                ] + [
                    (u, "R")
                    for u in r_nbrs
                    if u[0] not in comp_blks
                    and u[0] in fams_here
                    and u not in occ
                    and max(caps_here.get(u[0], 1), 1) == 1
                ]
                if not cand_u:
                    if cname not in pos_only:
                        conflict_child = True
                        break
                    continue
                valid_u: list[tuple[Extremity, str]] = []
                for u, side in cand_u:
                    u_nbrs = [
                        (e2 if e1 == u else e1)
                        for e1, e2 in cadjs
                        if e1 == u or e2 == u
                    ]
                    if len(u_nbrs) == 1 and u_nbrs[0] == (le if side == "L" else re):
                        valid_u.append((u, side))
                if not valid_u:
                    if cname not in pos_only:
                        conflict_child = True
                        break
                    continue
                cur_u = {u for u, _ in valid_u}
                u_cands = cur_u if u_cands is None else (u_cands & cur_u)
                if not u_cands:
                    conflict_child = True
                    break
                for u, side in valid_u:
                    child_side_by_u[u][cname] = side
            if conflict_child or not u_cands or len(u_cands) != 1:
                continue
            u_ext = next(iter(u_cands))
            if set(child_side_by_u[u_ext].values()) != {"L", "R"}:
                continue
            if _uf_find(u_ext[0]) == _uf_find(le[0]):
                continue
            s_u = 1 if u_ext[1] == "t" else -1
            score_plus = 0
            score_minus = 0
            for blk_j, ori_j in comp:
                s_j = 1 if ori_j == "+" else -1
                anc_u = _ancestor_rel_sign(nid, u_ext[0], blk_j)
                if anc_u is not None:
                    if anc_u == s_u * s_j:
                        score_plus += 1
                    elif anc_u == -s_u * s_j:
                        score_minus += 1
            if score_plus == score_minus:
                continue
            j_acc = (
                canonical_directed_adjacency(u_ext, le)
                if score_plus > score_minus
                else canonical_directed_adjacency(u_ext, re)
            )
            term_cands.append((comp, u_ext, j_acc, score_plus, score_minus))
            term_u_demand[u_ext] += 1

        for comp, u_ext, j_acc, sp, sm in term_cands:
            if term_u_demand[u_ext] != 1:
                continue
            e1, e2 = j_acc
            if e1 in occ or e2 in occ or _uf_find(e1[0]) == _uf_find(e2[0]):
                continue
            updated.add(j_acc)
            occ.update((e1, e2))
            ra, rb = _uf_find(e1[0]), _uf_find(e2[0])
            if ra != rb:
                uf_p[rb] = ra
            if j_acc in join_state:
                join_state[j_acc] = {**join_state[j_acc], nid: True}
                amb_by_join[j_acc] = [
                    it for it in amb_by_join.get(j_acc, ()) if it.get("child") != nid
                ]
            coupled_resolutions.append({
                "node": nid,
                "kind": "terminal_inversion_polarity",
                "block": comp[0][0] if len(comp) == 1 else f"{comp[0][0]}..{comp[-1][0]}",
                "flanks": [f"{u_ext[0]}:{u_ext[1]}"],
                "chosen_joins": [f"{e1[0]}:{e1[1]}~{e2[0]}:{e2[1]}"],
                "scores": {"plus": sp, "minus": sm},
            })
        return updated

    branch_wgd_factor = _infer_branch_wgd_factors(
        root, node_counts, fams_by_node, annotated
    )
    dp_mult_by_node = _reconstruct_directed_multiplicities(
        root,
        all_joins,
        join_state,
        leaf_states_by_join,
        l_dir_mult,
        l_counts,
        node_counts,
        fams_by_node,
        branch_wgd_factor,
        pos_only,
        skip_leaves,
    )
    leaf_ext_deg: dict[str, Counter[Extremity]] = {}
    for g, mults_g in l_dir_mult.items():
        deg_g: Counter[Extremity] = Counter()
        for (e1, e2), cnt in mults_g.items():
            if cnt > 0:
                deg_g[e1] += cnt
                deg_g[e2] += cnt
        leaf_ext_deg[g] = deg_g

    def _has_shared_clean_fission(
        node_obj: TreeNode,
        j: DirectedAdjacency,
        exp_mult: int,
    ) -> bool:
        """True iff >=2 direct child clades carry non-pos_only clean free-end breaks."""
        e1, e2 = j
        b1, b2 = e1[0], e2[0]
        fission_clades = 0
        for ch in node_obj.children:
            clade_has_clean_fission = False
            for lf in _leaves(ch):
                if lf in skip_leaves or lf in pos_only or lf not in l_counts:
                    continue
                c1 = l_counts[lf].get(b1, 0)
                c2 = l_counts[lf].get(b2, 0)
                if min(c1, c2) < exp_mult:
                    continue
                obs_m = l_dir_mult.get(lf, {}).get(j, 0)
                if obs_m >= exp_mult:
                    continue
                deg_lf = leaf_ext_deg.get(lf, Counter())
                if deg_lf[e1] < c1 and deg_lf[e2] < c2:
                    clade_has_clean_fission = True
                    break
            if clade_has_clean_fission:
                fission_clades += 1
                if fission_clades >= 2:
                    return True
        return False

    nodes: dict[str, NodeState] = {}
    for node in root.traverse("preorder"):
        name = node.name
        fams = fams_by_node[name] & all_families
        proposed_d_adj = node_dir_adjs(name)
        if not node.children and corrob_by_leaf.get(name):
            # Keep physical leaf graphs unmodified when co-chromosomal spanning
            # corroboration masked an occupied-extremity join as unknown for Sankoff.
            vetoed_corrob = corrob_by_leaf[name] - l_dir.get(name, set())
            if vetoed_corrob:
                proposed_d_adj = proposed_d_adj - vetoed_corrob
        caps = {f: node_counts[name].get(f, 0) for f in fams}
        if node.children:
            # Preorder Dollo bridge: if parent accepted a join (e.g. via Pass 2c
            # or dynamic tie selection) and a direct child also carries it, bridge
            # through free uncontested extremities at `name`.
            p_nid = parent_of_node.get(name)
            if dollo_tiebreak and p_nid is not None and p_nid in nodes:
                occ_here: Counter[Extremity] = Counter()
                for e1, e2 in proposed_d_adj:
                    occ_here[e1] += 1
                    occ_here[e2] += 1
                ch_adjs_here = [
                    node_dir_adjs(ch.name)
                    if ch.children
                    else (l_dir.get(ch.name, set()) | corrob_og_by_leaf.get(ch.name, set()))
                    for ch in node.children
                ]
                pb_uf: dict[str, str] = {}
                pb_int: dict[str, int] = {}
                pb_ext: dict[str, int] = {}

                def _pb_find(x: str) -> str:
                    if x not in pb_uf:
                        pb_uf[x] = x
                        pb_int[x] = max(1, caps.get(x, 1))
                        pb_ext[x] = 0
                        return x
                    while pb_uf[x] != x:
                        pb_uf[x] = pb_uf[pb_uf[x]]
                        x = pb_uf[x]
                    return x

                for e1, e2 in proposed_d_adj:
                    r1, r2 = _pb_find(e1[0]), _pb_find(e2[0])
                    if r1 == r2:
                        pb_ext[r1] += 1
                    else:
                        pb_uf[r2] = r1
                        pb_int[r1] += pb_int.pop(r2)
                        pb_ext[r1] += pb_ext.pop(r2) + 1
                p_bridge = [
                    j for j in sorted(nodes[p_nid].directed_adjacencies)
                    if j not in proposed_d_adj
                    and j[0][0] in fams
                    and j[1][0] in fams
                    and occ_here[j[0]] < max(1, caps.get(j[0][0], 1))
                    and occ_here[j[1]] < max(1, caps.get(j[1][0], 1))
                    and any(j in ca for ca in ch_adjs_here)
                ]
                if p_bridge:
                    pb_dem: Counter[Extremity] = Counter()
                    for e1, e2 in p_bridge:
                        pb_dem[e1] += 1
                        pb_dem[e2] += 1
                    for j in p_bridge:
                        e1, e2 = j
                        cap1 = max(1, caps.get(e1[0], 1))
                        cap2 = max(1, caps.get(e2[0], 1))
                        if occ_here[e1] + pb_dem[e1] > cap1 or occ_here[e2] + pb_dem[e2] > cap2:
                            continue
                        r1, r2 = _pb_find(e1[0]), _pb_find(e2[0])
                        if r1 == r2:
                            if pb_ext[r1] + 1 >= pb_int[r1]:
                                continue
                        elif (pb_ext[r1] + pb_ext[r2] + 1) >= (pb_int[r1] + pb_int[r2]):
                            continue
                        proposed_d_adj.add(j)
                        occ_here[e1] += 1
                        occ_here[e2] += 1
                        if r1 == r2:
                            pb_ext[r1] += 1
                        else:
                            pb_uf[r2] = r1
                            pb_int[r1] += pb_int.pop(r2)
                            pb_ext[r1] += pb_ext.pop(r2) + 1
                        if j in join_state:
                            join_state[j] = {**join_state[j], name: True}
            proposed_d_adj = _resolve_intrachrom_inversion_polarity(
                node, proposed_d_adj, fams, caps
            )
        node_weights = (
            dict(adjacency_weights)
            if adjacency_weights is not None
            else _node_clade_join_weights(
                node,
                proposed_d_adj,
                l_dir_ev if node.children else l_dir,
                l_fams,
                pos_only,
                skip_leaves,
                corrob,
                leaf_weights=leaf_weights,
            )
        )
        proposed_d_mults: dict[DirectedAdjacency, int] = {}
        bonus_d_mults: dict[DirectedAdjacency, int] = {}
        if not node.children:
            for j in proposed_d_adj:
                ub = min(max(1, caps.get(j[0][0], 1)), max(1, caps.get(j[1][0], 1)))
                proposed_d_mults[j] = min(ub, max(1, l_dir_mult.get(name, {}).get(j, 1)))
        else:
            p_nid = parent_of_node.get(name)
            p_acc_mults = (
                nodes[p_nid].directed_adjacency_multiplicities
                if (p_nid is not None and p_nid in nodes)
                else {}
            )
            k_branch = branch_wgd_factor.get(name, 1)
            for j in proposed_d_adj:
                ub = min(max(1, caps.get(j[0][0], 1)), max(1, caps.get(j[1][0], 1)))
                base_m = min(ub, max(1, dp_mult_by_node.get(name, {}).get(j, 1)))
                proposed_d_mults[j] = base_m
                if ub >= 2 and p_acc_mults:
                    m_p = p_acc_mults.get(j, 0)
                    exp_v = min(ub, k_branch * m_p)
                    if exp_v > base_m and not _has_shared_clean_fission(node, j, exp_v):
                        bonus_d_mults[j] = exp_v - base_m
        selected_d_mults = _select_directed_joins_multiset(
            proposed_d_mults,
            node_weights,
            caps,
            bonus_mults=bonus_d_mults or None,
        )
        chroms, orient_chroms = _assemble_directed_chromosomes(
            selected_d_mults, fams,
            capacities=caps,
            adjacency_weights=node_weights,
        )
        for ch in chroms:
            for f, cnt in Counter(ch).items():
                if cnt > node_counts[name].get(f, 0):
                    node_counts[name][f] = cnt
        accepted_d_mults = _oriented_chromosome_adjacency_multiplicities(orient_chroms)
        accepted_d_adj = set(accepted_d_mults)
        conflicts = _directed_assembly_conflicts(name, proposed_d_adj, accepted_d_adj)
        if name not in wgd_scope:
            conflicts.extend({
                "node": name,
                "status": "conflict",
                "reason": "copy_conflict",
                "family": family,
                "observed_copies": count,
                "wgd_scope": False,
            } for family, count in sorted(node_counts[name].items()) if count > 1)
        u_adj = {frozenset((e1[0], e2[0])) for e1, e2 in accepted_d_adj}
        nodes[name] = NodeState(
            name, chroms, u_adj, dict(node_counts[name]), set(fams),
            annotated.get(name, 1), orient_chroms, accepted_d_adj,
            proposed_d_adj, conflicts, accepted_d_mults, proposed_d_mults,
        )

    events: list[BranchEvent] = []
    for parent in root.traverse("preorder"):
        pname = parent.name
        p_dir, p_fam = nodes[pname].directed_adjacencies, fams_by_node[pname]
        for child in parent.children:
            cname = child.name
            c_dir, c_fam = nodes[cname].directed_adjacencies, fams_by_node[cname]
            events.extend(
                _classify_directed_branch_events(
                    pname, cname, p_dir, c_dir,
                    nodes[pname].chromosomes, p_fam, c_fam,
                    p_oriented=nodes[pname].oriented_chromosomes,
                )
            )
            common = c_fam & p_fam
            if declared := annotated.get(cname):
                events.append(BranchEvent(pname, cname, "wgd", sorted(common), f"ploidy annotation: {declared}-fold doubling declared on the branch into {cname}"))
            else:
                doubled = [f for f in common if nodes[pname].copy_counts.get(f, 0) > 0 and nodes[cname].copy_counts.get(f, 0) >= 2 * nodes[pname].copy_counts.get(f, 0)]
                if doubled and len(doubled) >= 0.5 * len(common):
                    events.append(BranchEvent(pname, cname, "wgd", sorted(doubled), "copy counts double across the branch"))

    # Record unpolarized root-polarity ties explicitly (Hard Rule #7): when
    # Pass 1 tied at the tree root (`root.name in tied_nodes_by_join[j]`), all
    # downstream passes kept `root = False`, no derived-EEJ scar resolved it,
    # and the root splits into a symmetric 1-True vs 1-False child partition
    # without an outgroup branch to polarize fusion vs fission, flag the edge
    # as an explicit `unpolarized_root_tie` ambiguity instead of silently
    # reporting a confident gain.
    root_children = list(root.children)
    if len(root_children) == 2:
        root_child_leaves = {ch.name: _leaves(ch) for ch in root_children}
        for j in all_joins:
            if root.name not in tied_nodes_by_join.get(j, ()):
                continue
            if join_state[j].get(root.name, False) or (root.name, j) in seen_derived_eej_res:
                continue
            ls_j = leaf_states_by_join.get(j, {})
            t_ch = [ch.name for ch in root_children if join_state[j].get(ch.name, False)]
            f_ch = [
                ch.name
                for ch in root_children
                if not join_state[j].get(ch.name, False)
                and any(ls_j.get(lf) is False for lf in root_child_leaves[ch.name])
            ]
            if len(t_ch) == 1 and len(f_ch) == 1:
                (a_b, a_e), (b_b, b_e) = j
                amb_by_join[j].append({
                    "parent": root.name,
                    "child": t_ch[0],
                    "parent_state": None,
                    "reason": "unpolarized_root_tie",
                    "character": f"directed:{a_b}:{a_e}~{b_b}:{b_e}",
                })

    all_ambiguous = [item for j in all_joins for item in amb_by_join.get(j, ())]
    adjacency_conflicts = [
        conflict for name in sorted(nodes) for conflict in nodes[name].adjacency_conflicts
    ]
    return NodesResult(
        root.name, nodes, events, all_ambiguous, unused_annotations, unassessed,
        coupled_resolutions, adjacency_conflicts,
    )


def write_node_reports(result: NodesResult, out_prefix: str | Path) -> list[str]:
    """Write ``ancestors_by_node.tsv`` and ``events_by_branch.tsv`` (§3)."""
    base = Path(out_prefix)
    anc_path = base.with_name(base.name + ".ancestors_by_node.tsv")
    with open(anc_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["ancestor_node", "chr_or_fragment_id", "family_id", "copy_index", "coordinate_system", "status", "ploidy_multiple"])
        for name in sorted(result.nodes):
            st = result.nodes[name]
            for idx, comp in enumerate(sorted(st.chromosomes), start=1):
                occ: dict[str, int] = defaultdict(int)
                for f in comp:
                    occ[f] += 1
                    w.writerow([name, f"{name}_chr{idx}", f, occ[f], "family_order", "present", st.multiplicity])
    ev_path = base.with_name(base.name + ".events_by_branch.tsv")
    with open(ev_path, "w", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["parent_node", "child_node", "type", "families", "detail"])
        for ev in sorted(result.events, key=lambda e: (e.parent, e.child, e.kind, e.families)):
            w.writerow([ev.parent, ev.child, ev.kind, "|".join(ev.families), ev.detail])
    return [str(anc_path), str(ev_path)]
