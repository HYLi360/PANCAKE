#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Scale-separated backbone segmentation over anchor columns (ARCHITECTURE §2.0, §2.5)."""

from __future__ import annotations

import heapq
import logging
import warnings
from bisect import bisect_left, bisect_right
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from typing import Iterable, Mapping

from pancake.multigenome.junctions import IncrementalOrderCuts, Layout, OrderCuts, order_cuts
from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import GeneKey, Panel, RawBlock
from pancake.multigenome.profile import ColumnModel
from pancake.multigenome.tree import SpeciesTree

logger = logging.getLogger(__name__)

Locus = tuple[str, str]

COLUMN_DEFECT = "column_defect"
MINORITY_SHORT_RUN = "minority_short_run"
SUBSCALE_RUN = "subscale_run"
WEAK_LINK = "weak_link"
NONLINEAR_OCCURRENCE = "nonlinear_occurrence"
SUBSCALE_INSTANCE = "subscale_instance"
BREAKPOINT_REGION = "breakpoint_region"
CONSENSUS_REFUTED = "consensus_refuted"
PROJECTED = "projected_breakpoint"


def _chain(values: list[int]) -> list[int]:
    tails: list[int] = []
    tail_idx: list[int] = []
    prev = [-1] * len(values)
    for idx, val in enumerate(values):
        slot = bisect_left(tails, val)
        if slot == len(tails):
            tails.append(val)
            tail_idx.append(idx)
        else:
            tails[slot] = val
            tail_idx[slot] = idx
        prev[idx] = tail_idx[slot - 1] if slot else -1
    out, cur = [], (tail_idx[-1] if tail_idx else -1)
    while cur >= 0:
        out.append(cur)
        cur = prev[cur]
    return out[::-1]


def oriented_chain(positions: list[int]) -> tuple[str, list[int]]:
    n = len(positions)
    if n <= 1:
        return "ambiguous", ([0] if n == 1 else [])
    prev = positions[0]
    if positions[1] > prev:
        prev = positions[1]
        for i in range(2, n):
            cur = positions[i]
            if cur <= prev:
                break
            prev = cur
        else:
            return "+", list(range(n))
    elif positions[1] < prev:
        prev = positions[1]
        for i in range(2, n):
            cur = positions[i]
            if cur >= prev:
                break
            prev = cur
        else:
            return "-", list(range(n))
    inc, dec = _chain(positions), _chain([-v for v in positions])
    if len(inc) > len(dec):
        return "+", inc
    if len(dec) > len(inc):
        return "-", dec
    # Secondary symmetric tie-breaker: pairwise Kendall concordance is strictly
    # reversal-antisymmetric (reversing positions swaps conc <-> disc), so a
    # strict majority resolves genuine forward/reverse orientations while an
    # exact conc == disc tie remains strictly "ambiguous" (Hard Rule #7).
    conc = 0
    disc = 0
    for i in range(n):
        pi = positions[i]
        for j in range(i + 1, n):
            pj = positions[j]
            if pj > pi:
                conc += 1
            elif pj < pi:
                disc += 1
    if conc > disc:
        return "+", inc
    if disc > conc:
        return "-", dec
    return "ambiguous", inc


def _runs(
    occurrences,
    cuts,
    forced_ends: Iterable[int] = (),
    *,
    cut_tuples: set[tuple[int, int]] | None = None,
) -> list[tuple[int, int]]:
    ends = sorted(set(forced_ends))
    runs, start, f_idx = [], 0, 0
    n_ends = len(ends)
    if cut_tuples is None:
        cut_tuples = set()
        for pair in cuts:
            it = iter(pair)
            a = next(it)
            b = next(it, a)
            cut_tuples.add((a, b) if a <= b else (b, a))
    for pos in range(1, len(occurrences)):
        prev_occ = occurrences[pos - 1]
        cur_occ = occurrences[pos]
        prev_end = prev_occ.end_order
        cur_start = cur_occ.start_order
        while f_idx < n_ends and ends[f_idx] < prev_end:
            f_idx += 1
        forced_cut = f_idx < n_ends and prev_end <= ends[f_idx] < cur_start
        if forced_cut:
            runs.append((start, pos - 1))
            start = pos
            while f_idx < n_ends and ends[f_idx] < cur_start:
                f_idx += 1
            continue
        lc, rc = prev_occ.column, cur_occ.column
        if ((lc, rc) if lc <= rc else (rc, lc)) in cut_tuples:
            runs.append((start, pos - 1))
            start = pos
    if occurrences:
        runs.append((start, len(occurrences) - 1))
    return runs


def _distinct(sequence: Iterable[int]) -> tuple[int, ...]:
    return tuple(dict.fromkeys(sequence))


class _OrderNode:
    __slots__ = ("column", "left", "right")

    def __init__(self, column: int):
        self.column = column
        self.left: _OrderNode | None = None
        self.right: _OrderNode | None = None


class _RankedOrder:
    """Linked order with sparse integer ranks and on-demand renumbering."""

    def __init__(self, columns: Iterable[int], *, gap: int = 1 << 60):
        self.gap = gap
        self.position: dict[int, int] = {}
        self.nodes: dict[int, _OrderNode] = {}
        self.head: _OrderNode | None = None
        self.tail: _OrderNode | None = None
        prev = None
        for idx, col in enumerate(columns, start=1):
            node = _OrderNode(col)
            node.left = prev
            if prev is not None:
                prev.right = node
            else:
                self.head = node
            self.nodes[col] = node
            self.position[col] = idx * gap
            prev = node
        self.tail = prev

    def columns(self) -> list[int]:
        out, node = [], self.head
        while node is not None:
            out.append(node.column)
            node = node.right
        return out

    def _renumber(self) -> None:
        idx, node = self.gap, self.head
        while node is not None:
            self.position[node.column] = idx
            idx += self.gap
            node = node.right

    def insert_before(self, anchor: int, columns: Iterable[int]) -> None:
        node = self.nodes[anchor]
        self._insert_between(node.left, node, columns)

    def insert_after(self, anchor: int, columns: Iterable[int]) -> None:
        node = self.nodes[anchor]
        self._insert_between(node, node.right, columns)

    def _insert_between(self, left: _OrderNode | None, right: _OrderNode | None, columns: Iterable[int]) -> None:
        cols = tuple(columns)
        if not cols:
            return
        lo = self.position[left.column] if left is not None else 0
        hi = self.position[right.column] if right is not None else self.position[self.tail.column] + self.gap
        if hi - lo <= len(cols):
            self.gap = max(self.gap, 2 * (len(cols) + 1))
            self._renumber()
            lo = self.position[left.column] if left is not None else 0
            hi = self.position[right.column] if right is not None else self.position[self.tail.column] + self.gap
        step = (hi - lo) // (len(cols) + 1)
        for off, col in enumerate(cols, start=1):
            node = _OrderNode(col)
            node.left, node.right = left, right
            if left is not None:
                left.right = node
            else:
                self.head = node
            if right is not None:
                right.left = node
            else:
                self.tail = node
            self.nodes[col] = node
            self.position[col] = lo + off * step
            left = node


def consensus_orders(
    sequences: Iterable[tuple[int, ...]],
) -> tuple[list[list[int]], dict[tuple[int, ...], set[int]]]:
    """Merge column sequences into disjoint linear orders and report weak links."""
    unique = sorted({_distinct(s) for s in sequences if s}, key=lambda s: (-len(s), s))
    origin = {s: s for s in unique}
    weak: dict[tuple[int, ...], set[int]] = defaultdict(set)
    orders: list[list[int]] = []
    queue = list(unique)
    while queue:
        state = _RankedOrder(queue[0])
        pos = state.position
        queue = queue[1:]

        def insert(oriented: tuple[int, ...], chain: set[int]) -> None:
            before: dict[int, list[int]] = defaultdict(list)
            after: dict[int, list[int]] = defaultdict(list)
            anchors, anchor, leading = [], None, []
            for idx, col in enumerate(oriented):
                if col in pos:
                    if idx in chain:
                        if anchor is None and leading:
                            before[col].extend(leading)
                            leading = []
                        anchor = col
                        anchors.append(col)
                    continue
                (leading if anchor is None else after[anchor]).append(col)
            for col in anchors:
                state.insert_before(col, before.get(col, ()))
                state.insert_after(col, after.get(col, ()))

        while queue:
            deferred, progressed = [], False
            for seq in queue:
                shared = [i for i, c in enumerate(seq) if c in pos]
                if len(shared) == len(seq):
                    progressed = True
                    continue
                if len(shared) < 2:
                    deferred.append(seq)
                    continue
                sign, members = oriented_chain([pos[seq[i]] for i in shared])
                if sign == "ambiguous":
                    deferred.append(seq)
                    continue
                if sign == "-":
                    oriented = seq[::-1]
                    chain = {len(seq) - 1 - shared[m] for m in members}
                else:
                    oriented = seq
                    chain = {shared[m] for m in members}
                insert(oriented, chain)
                progressed = True
            queue = deferred
            if progressed:
                continue
            chosen = next(
                ((s, p) for s in queue if (p := [i for i, c in enumerate(s) if c in pos])),
                None,
            )
            if chosen is None:
                break
            seq, shared_idxs = chosen
            queue = [item for item in queue if item is not seq]
            if len(shared_idxs) == 1:
                pivot = shared_idxs[0]
                col, left, right = seq[pivot], seq[:pivot], seq[pivot + 1 :]
                at_start, at_end = state.head.column == col, state.tail.column == col
                if bool(left) != bool(right) and (at_start or at_end):
                    oriented = seq[::-1] if (bool(right) != (at_end and not at_start)) else seq
                    insert(oriented, {oriented.index(col)})
                    continue
                original = origin.pop(seq)
                weak[original].add(col)
                reduced = left + right
            else:
                # Exact orientation tie ("ambiguous") among >=2 shared columns:
                # do not guess "+" (Hard Rule #7); mark shared anchors weak and
                # keep unshared columns in their own component.
                original = origin.pop(seq)
                shared_cols = {seq[i] for i in shared_idxs}
                weak[original].update(shared_cols)
                reduced = tuple(c for c in seq if c not in shared_cols)
            if reduced and reduced not in origin:
                origin[reduced] = original
                queue.append(reduced)
        orders.append(state.columns())
    return orders, dict(weak)


def refine_order(
    order: list[int],
    sequences: Iterable[tuple[int, ...]],
    *,
    clade_by_sequence: Mapping[tuple[int, ...], frozenset[frozenset[str]]] | None = None,
    genomes_by_sequence: Mapping[tuple[int, ...], frozenset[str]] | None = None,
    species_tree: SpeciesTree | None = None,
) -> list[int]:
    """A linear extension of sequence, independent-clade, or Faith's PD precedence."""
    rank = {col: idx for idx, col in enumerate(order)}
    support: dict[tuple[int, int], set] = defaultdict(set)
    for seq in sorted({tuple(s) for s in sequences if s}):
        sign, _ = oriented_chain([rank[c] for c in seq])
        if sign == "ambiguous":
            continue
        oriented = _distinct(seq[::-1] if sign == "-" else seq)
        if genomes_by_sequence is not None and species_tree is not None:
            ids = genomes_by_sequence.get(seq) or set()
        elif clade_by_sequence is not None:
            ids = clade_by_sequence.get(seq) or {seq}
        else:
            ids = {seq}
        for lc, rc in set(zip(oriented, oriented[1:])):
            if lc != rc:
                support[(lc, rc)].update(ids)
    if genomes_by_sequence is not None and species_tree is not None:
        weight = {e: max(1, int(round(species_tree.phylogenetic_diversity(gs) * 1_000_000))) for e, gs in support.items()}
    else:
        weight = {e: len(ids) for e, ids in support.items()}
    following: dict[int, list[tuple[int, int]]] = defaultdict(list)
    pending: dict[int, int] = defaultdict(int)
    for (lc, rc), cnt in weight.items():
        following[lc].append((rc, cnt))
        pending[rc] += cnt
    total_in = dict(pending)
    ready = [(rank[c], c) for c in order if not pending[c]]
    # When breaking a cycle, prefer nodes on the active frontier (at least one
    # satisfied incoming edge) with the smallest unmet incoming weight fraction,
    # rather than untouched downstream low-coverage columns (pending == total_in).
    blocked = [
        (pending[c] == total_in[c], pending[c] / total_in[c], pending[c], rank[c], c)
        for c in order if pending[c]
    ]
    heapq.heapify(ready)
    heapq.heapify(blocked)
    emitted: set[int] = set()
    result: list[int] = []
    while len(result) < len(order):
        if ready:
            _, col = heapq.heappop(ready)
            if col in emitted:
                continue
        else:
            while True:
                _, _, unmet, _, col = heapq.heappop(blocked)
                if col not in emitted and unmet == pending[col]:
                    break
        emitted.add(col)
        result.append(col)
        for rc, cnt in following[col]:
            if rc in emitted:
                continue
            pending[rc] -= cnt
            if pending[rc]:
                heapq.heappush(
                    blocked,
                    (pending[rc] == total_in[rc], pending[rc] / total_in[rc], pending[rc], rank[rc], rc),
                )
            else:
                heapq.heappush(ready, (rank[rc], rc))
    return result


class _State:
    def __init__(self, order: OrderCuts, forced_ends: Mapping[Locus, set[int]] | None = None):
        self.order = order
        assert order.layout is not None
        self.layout: Layout = order.layout
        fends = forced_ends or {}
        cut_tuples: set[tuple[int, int]] = set()
        for pair in order.cuts:
            it = iter(pair)
            a = next(it)
            b = next(it, a)
            cut_tuples.add((a, b) if a <= b else (b, a))
        self.runs = {
            loc: _runs(occs, order.cuts, fends.get(loc, ()), cut_tuples=cut_tuples)
            for loc, occs in self.layout.sequence.items()
        }

    def genes(self, locus: Locus, positions: Iterable[int]) -> list[GeneKey]:
        occs = self.layout.sequence[locus]
        return [g for p in positions for g in occs[p].genes]

    def width(self, locus: Locus, low: int, high: int) -> int:
        return len({o.column for o in self.layout.sequence[locus][low : high + 1]})


def _defects(state: _State) -> dict[GeneKey, str]:
    layout = state.layout
    if not layout._defects:
        return {}
    return {
        g: COLUMN_DEFECT
        for loc, pos in sorted(layout._defects)
        for g in layout.sequence[loc][pos].genes
    }


def _minority_short_runs(
    state: _State, size: int, *, mode: str = "all"
) -> dict[GeneKey, str]:
    demoted: dict[GeneKey, str] = {}
    pd_aware, clade_aware = bool(state.order.pd_support), bool(state.order.clade_support)
    sup = state.order.pd_support if pd_aware else state.order.clade_support if clade_aware else state.order.support
    for locus, runs in state.runs.items():
        last = len(state.layout.sequence[locus]) - 1
        for lo, hi in runs:
            if state.width(locus, lo, hi) > size:
                continue
            flanks = ([((locus, lo - 1))] if lo > 0 else []) + ([(locus, hi)] if hi < last else [])
            if not flanks or (not pd_aware and any(k in state.order.clade_specific for k in flanks)):
                continue
            wr = [sup[k] for k in flanks]
            if all(w >= r if clade_aware else w > r for w, r in wr):
                continue
            if mode == "strict":
                if any(w >= r if clade_aware else w > r for w, r in wr):
                    continue
            elif mode == "solitary":
                if not any(w == 0 and r > 0 for w, r in wr):
                    continue
            for g in state.genes(locus, range(lo, hi + 1)):
                demoted[g] = MINORITY_SHORT_RUN
    return demoted


def _subscale_runs(state: _State, scale: int) -> dict[GeneKey, str]:
    return {
        g: SUBSCALE_RUN
        for loc, runs in state.runs.items()
        for lo, hi in runs
        if state.width(loc, lo, hi) < scale
        for g in state.genes(loc, range(lo, hi + 1))
    }


@dataclass
class Piece:
    locus: Locus
    positions: tuple[int, ...]
    orientation: str


@dataclass
class Family:
    columns: tuple[int, ...]
    pieces: list[Piece] = field(default_factory=list)


@dataclass
class Backbone:
    order: OrderCuts
    families: list[Family]
    masked: dict[GeneKey, tuple[str, int]]
    forced: set[tuple[Locus, int]]
    rounds: list[dict]
    converged: bool
    refinement: dict
    species_tree: SpeciesTree | None = None
    incremental_stats: dict[str, int] = field(default_factory=dict)
    warnings: tuple[str, ...] = ()

    @property
    def layout(self) -> Layout:
        assert self.order.layout is not None
        return self.order.layout


def _monotone_segments(places: list[int], scale: int) -> tuple[list[list[int]], set[int]]:
    segments: list[list[int]] = []
    dropped: set[int] = set()
    work = [list(range(len(places)))]
    while work:
        offs = work.pop()
        _, members = oriented_chain([places[o] for o in offs])
        if len(members) == len(offs):
            segments.append(offs)
            continue
        on_chain = set(members)
        groups: list[tuple[bool, list[int]]] = []
        for idx, off in enumerate(offs):
            kept = idx in on_chain
            if groups and groups[-1][0] == kept:
                groups[-1][1].append(off)
            else:
                groups.append((kept, [off]))
        cur: list[int] = []
        for kept, grp in groups:
            if kept:
                cur.extend(grp)
            elif len({places[o] for o in grp}) < scale:
                dropped.update(grp)
            else:
                if cur:
                    work.append(cur)
                    cur = []
                work.append(grp)
        if cur:
            work.append(cur)
    segments.sort(key=lambda s: s[0])
    return segments, dropped


def _cluster_gaps_symmetric(cands: list[int], max_gap: int) -> list[list[int]]:
    """Direction-symmetric single-linkage clustering of sorted gap coordinates.

    Two adjacent candidates stay in the same cluster iff ``cands[i+1] - cands[i] < max_gap``,
    which is strictly invariant under sequence reversal ``g -> (size - 2) - g``.
    """
    if not cands:
        return []
    clusters: list[list[int]] = [[cands[0]]]
    for gap in cands[1:]:
        if gap - clusters[-1][-1] < max_gap:
            clusters[-1].append(gap)
        else:
            clusters.append([gap])
    return clusters


def _locate(cluster: list[int], stops: Counter, begins: Counter) -> tuple[int, int]:
    stopped = [g for g in cluster if stops[g]]
    begun = [g for g in cluster if begins[g]]
    if stopped and begun:
        lo, hi = max(stopped), min(begun)
        if lo <= hi:
            return lo, hi
        max_w = max(stops[x] + begins[x] for x in cluster)
        top = [x for x in cluster if stops[x] + begins[x] == max_w]
        mid2 = cluster[0] + cluster[-1]
        min_dist = min(abs(2 * x - mid2) for x in top)
        best = [x for x in top if abs(2 * x - mid2) == min_dist]
        return min(best), max(best)
    g = max(stopped) if stopped else min(begun)
    return g, g


def _local_span_index(
    pieces: list[tuple[Locus, list[int], list[int], bool, bool]],
    max_step: int,
) -> dict[str, tuple[list[int], list[int]]]:
    """Per-genome merged sorted intervals ``(starts, ends)`` of locally spanned gaps.

    Gap ``g`` (between order positions ``g`` and ``g + 1``) is locally spanned by
    genome ``G`` iff some piece of ``G`` contains consecutive distinct marks
    ``a <= g < b`` with ``b - a <= max_step``.
    """
    raw: dict[str, list[tuple[int, int]]] = defaultdict(list)
    for loc, _, marks, _, _ in pieces:
        sm = sorted(set(marks))
        for a, b in zip(sm, sm[1:]):
            if b - a <= max_step:
                raw[loc[0]].append((a, b))
    merged: dict[str, tuple[list[int], list[int]]] = {}
    for genome, ivs in raw.items():
        ivs.sort()
        starts: list[int] = []
        ends: list[int] = []
        for a, b in ivs:
            if starts and a <= ends[-1]:
                if b > ends[-1]:
                    ends[-1] = b
            else:
                starts.append(a)
                ends.append(b)
        merged[genome] = (starts, ends)
    return merged


def _spans_gap(
    span_index: dict[str, tuple[list[int], list[int]]], genome: str, gap: int
) -> bool:
    entry = span_index.get(genome)
    if entry is None:
        return False
    starts, ends = entry
    idx = bisect_right(starts, gap) - 1
    return idx >= 0 and gap < ends[idx]


def _self_spanned_end(
    scale: int,
    span_index: dict[str, tuple[list[int], list[int]]],
    genome: str,
    gap: int,
    *,
    force: bool = False,
) -> bool:
    """Return whether a self-spanned run end should be suppressed (explicit ``force`` only)."""
    _ = scale
    return bool(force) and _spans_gap(span_index, genome, gap)


def _bounds(stops: Counter, begins: Counter, size: int, scale: int) -> list[int]:
    cands = sorted(g for g in set(stops) | set(begins) if scale - 1 <= g <= size - 1 - scale)
    bounds: list[int] = []
    for cluster in _cluster_gaps_symmetric(cands, scale):
        bounds.extend(sorted(set(_locate(cluster, stops, begins))))
    return bounds


def _refine(
    state: _State,
    scale: int,
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "root_clade",
    isolated_outgroups: frozenset[str] = frozenset(),
    filter_spanned_ends: bool = False,
    component_cache: dict | None = None,
    cache_stats: dict[str, int] | None = None,
) -> tuple[list[Family], dict[GeneKey, str], set[tuple[Locus, int]], dict]:
    layout = state.layout
    demoted: dict[GeneKey, str] = {}
    forced: set[tuple[Locus, int]] = set()
    audit: Counter = Counter()
    parent: dict[int, int] = {}

    def find(col: int) -> int:
        parent.setdefault(col, col)
        r = col
        while parent[r] != r:
            r = parent[r]
        while parent[col] != r:
            parent[col], col = r, parent[col]
        return r

    strands: list[tuple[Locus, list[int]]] = []
    bounded: list[tuple[bool, bool]] = []
    deferred_outgroup: list[tuple[Locus, list[int], tuple[bool, bool]]] = []
    ingroup_cols: set[int] = set()
    for locus in sorted(state.runs):
        occs = layout.sequence[locus]
        is_iso = bool(isolated_outgroups) and locus[0] in isolated_outgroups
        for lo, hi in state.runs[locus]:
            if state.width(locus, lo, hi) < scale:
                for g in state.genes(locus, range(lo, hi + 1)):
                    demoted[g] = SUBSCALE_RUN
                continue
            poss = list(range(lo, hi + 1))
            bnd = (lo > 0, hi + 1 < len(occs))
            if is_iso:
                deferred_outgroup.append((locus, poss, bnd))
                continue
            strands.append((locus, poss))
            bounded.append(bnd)
            first_col = occs[lo].column
            ingroup_cols.add(first_col)
            first = find(first_col)
            for pos in range(lo + 1, hi + 1):
                col = occs[pos].column
                ingroup_cols.add(col)
                other = find(col)
                if other != first:
                    lr, hr = (first, other) if first < other else (other, first)
                    parent[hr] = lr
                    first = lr
    for locus, poss, bnd in deferred_outgroup:
        occs = layout.sequence[locus]
        by_in_comp: dict[int, list[int]] = defaultdict(list)
        out_only: list[int] = []
        for pos in poss:
            col = occs[pos].column
            if col in ingroup_cols:
                by_in_comp[find(col)].append(pos)
            else:
                out_only.append(pos)
        if not by_in_comp:
            strands.append((locus, poss))
            bounded.append(bnd)
            first = find(occs[poss[0]].column)
            for pos in poss[1:]:
                other = find(occs[pos].column)
                if other != first:
                    lr, hr = (first, other) if first < other else (other, first)
                    parent[hr] = lr
                    first = lr
            continue
        if len(by_in_comp) > 1:
            audit["outgroup_component_bridge_split"] += 1
        # Keep non-overlapping component slices on this outgroup locus so an
        # isolated pre-WGD chromosome carrying interleaved orthologs from two
        # post-WGD ingroup components neither merges those components nor emits
        # overlapping plain-channel pieces on the same chromosome.
        cands: list[tuple[int, int, int, int, list[int], bool]] = []
        for c_root, sub_poss in by_in_comp.items():
            n_cols = len({occs[p].column for p in sub_poss})
            cands.append((n_cols, len(sub_poss), -c_root, c_root, sub_poss, False))
        if out_only:
            n_cols = len({occs[p].column for p in out_only})
            cands.append((n_cols, len(out_only), 0, -1, out_only, True))
        cands.sort(key=lambda item: (-item[0], -item[1], item[5], item[3]))
        accepted_spans: list[tuple[int, int]] = []
        for n_cols, _, _, _, sub_poss, is_out_only in cands:
            if n_cols < scale:
                for g in state.genes(locus, sub_poss):
                    demoted[g] = SUBSCALE_INSTANCE
                audit[SUBSCALE_INSTANCE] += 1
                continue
            lo_p, hi_p = sub_poss[0], sub_poss[-1]
            if any(not (hi_p < a_lo or lo_p > a_hi) for a_lo, a_hi in accepted_spans):
                for g in state.genes(locus, sub_poss):
                    demoted[g] = WEAK_LINK
                audit[WEAK_LINK] += 1
                continue
            accepted_spans.append((lo_p, hi_p))
            strands.append((locus, sub_poss))
            bounded.append(bnd)
            if is_out_only:
                first = find(occs[sub_poss[0]].column)
                for pos in sub_poss[1:]:
                    other = find(occs[pos].column)
                    if other != first:
                        lr, hr = (first, other) if first < other else (other, first)
                        parent[hr] = lr
                        first = lr
    by_comp: dict[int, list[int]] = defaultdict(list)
    for idx, (loc, poss) in enumerate(strands):
        by_comp[find(layout.sequence[loc][poss[0]].column)].append(idx)
    audit["components"] = len(by_comp)

    layout_seq = layout.sequence

    def cols_of(idx: int) -> tuple[int, ...]:
        loc, poss = strands[idx]
        seq = layout_seq[loc]
        return tuple([seq[p].column for p in poss])

    families: list[Family] = []
    for root in sorted(by_comp):
        members = by_comp[root]
        comp_key = (
            tuple((strands[i][0], tuple(strands[i][1]), bounded[i]) for i in members)
            if component_cache is not None else None
        )
        if comp_key is not None and (cached := component_cache.get(comp_key)) is not None:
            cf, cd, cfo, ca, _ = cached
            families.extend(cf)
            demoted.update(cd)
            forced.update(cfo)
            audit.update(ca)
            if cache_stats is not None:
                cache_stats["component_cache_hits"] = cache_stats.get("component_cache_hits", 0) + 1
            continue
        comp_families: list[Family] = []
        comp_demoted: dict[GeneKey, str] = {}
        comp_forced: set[tuple[Locus, int]] = set()
        comp_audit: Counter = Counter()

        def comp_demote(loc: Locus, poss: Iterable[int], reason: str) -> None:
            for g in state.genes(loc, poss):
                comp_demoted[g] = reason

        ingroup_members = (
            [i for i in members if strands[i][0][0] not in isolated_outgroups]
            if isolated_outgroups
            else members
        )
        order_basis = ingroup_members if ingroup_members else members
        orders, weak = consensus_orders(cols_of(i) for i in order_basis)
        home = {col: num for num, order in enumerate(orders) for col in order}
        grouped: dict[int, list[int]] = defaultdict(list)
        for idx in members:
            loc, poss = strands[idx]
            cols = cols_of(idx)
            taken = weak.get(_distinct(cols), ())
            votes = Counter(home[c] for c in cols if c in home and c not in taken)
            if not votes:
                comp_demote(loc, poss, WEAK_LINK)
                continue
            num = min(votes, key=lambda x: (-votes[x], x))
            kept = []
            for p, c in zip(poss, cols):
                if c in taken or home.get(c) != num:
                    comp_demote(loc, [p], WEAK_LINK)
                    comp_audit[WEAK_LINK] += 1
                else:
                    kept.append(p)
            strands[idx] = (loc, kept)
            grouped[num].append(idx)
        comp_audit["orders"] += len(orders)
        for num in sorted(grouped):
            in_grouped = (
                [i for i in grouped[num] if strands[i][0][0] not in isolated_outgroups]
                if isolated_outgroups
                else grouped[num]
            )
            ref_ids = in_grouped if in_grouped else grouped[num]
            comp_seqs = {i: cols_of(i) for i in ref_ids}
            clade_map = genome_map = None
            if species_tree is not None:
                carriers: dict[tuple[int, ...], set[str]] = defaultdict(set)
                for i, seq in comp_seqs.items():
                    carriers[seq].add(strands[i][0][0])
                if tree_weighting == "pd":
                    genome_map = {s: frozenset(gs) for s, gs in carriers.items()}
                else:
                    clade_map = {s: species_tree.independent_clades(gs) for s, gs in carriers.items()}
            order = refine_order(
                orders[num], comp_seqs.values(),
                clade_by_sequence=clade_map, genomes_by_sequence=genome_map,
                species_tree=species_tree if tree_weighting == "pd" else None,
            )
            pos_of = {c: i for i, c in enumerate(order)}
            pieces: list[tuple[Locus, list[int], list[int], bool, bool]] = []
            for idx in grouped[num]:
                loc, poss = strands[idx]
                places = [pos_of[c] for c in cols_of(idx)]
                segs, dropped = _monotone_segments(places, scale)
                if dropped:
                    comp_demote(loc, [poss[o] for o in sorted(dropped)], NONLINEAR_OCCURRENCE)
                    comp_audit[NONLINEAR_OCCURRENCE] += len(dropped)
                for left_seg in segs[:-1]:
                    comp_forced.add((loc, poss[left_seg[-1]]))
                comp_audit["consensus_splits"] += len(segs) - 1
                for seg_i, seg in enumerate(segs):
                    spots = [poss[o] for o in seg]
                    marks = [places[o] for o in seg]
                    if len(set(marks)) < scale:
                        comp_demote(loc, spots, SUBSCALE_INSTANCE)
                        comp_audit[SUBSCALE_INSTANCE] += 1
                        continue
                    lb = seg_i > 0 or bounded[idx][0]
                    rb = seg_i + 1 < len(segs) or bounded[idx][1]
                    if marks[0] > marks[-1]:
                        lb, rb = rb, lb
                    pieces.append((loc, spots, marks, lb, rb))
            has_ingroup = bool(isolated_outgroups) and any(
                loc[0] not in isolated_outgroups for loc, *_ in pieces
            )
            span_index = _local_span_index(pieces, 2 * scale)
            spanning_genomes = [
                g for g in span_index if not (has_ingroup and g in isolated_outgroups)
            ]
            dead: set[tuple[int, str]] = set()
            while True:
                stops, begins = Counter(), Counter()
                stop_gs: dict[int, set[str]] = defaultdict(set)
                begin_gs: dict[int, set[str]] = defaultdict(set)
                for idx, (loc, _, marks, begun, stopped) in enumerate(pieces):
                    g = loc[0]
                    if has_ingroup and g in isolated_outgroups:
                        continue
                    first, last = min(marks), max(marks)
                    if (
                        begun
                        and first > 0
                        and (idx, "begin") not in dead
                        and not _self_spanned_end(
                            scale, span_index, g, first - 1, force=filter_spanned_ends
                        )
                    ):
                        begins[first - 1] += 1
                        begin_gs[first - 1].add(g)
                    if (
                        stopped
                        and last + 1 < len(order)
                        and (idx, "stop") not in dead
                        and not _self_spanned_end(
                            scale, span_index, g, last, force=filter_spanned_ends
                        )
                    ):
                        stops[last] += 1
                        stop_gs[last].add(g)
                if len(spanning_genomes) >= 3:
                    cands = sorted(
                        gap
                        for gap in set(stops) | set(begins)
                        if scale - 1 <= gap <= len(order) - 1 - scale
                    )
                    kept_stops, kept_begins = Counter(), Counter()
                    for cluster in _cluster_gaps_symmetric(cands, scale):
                        s_gs = set().union(*(stop_gs[x] for x in cluster))
                        b_gs = set().union(*(begin_gs[x] for x in cluster))
                        all_gs = s_gs | b_gs
                        drop_deadend = False
                        if len(all_gs) == 1 and not (s_gs and b_gs):
                            g_only = next(iter(all_gs))
                            mid_lo = cluster[(len(cluster) - 1) // 2]
                            mid_hi = cluster[len(cluster) // 2]
                            n_other_span = sum(
                                1
                                for og in spanning_genomes
                                if og != g_only
                                and (
                                    _spans_gap(span_index, og, mid_lo)
                                    or _spans_gap(span_index, og, mid_hi)
                                )
                            )
                            drop_deadend = n_other_span >= 2
                        if not drop_deadend:
                            for x in cluster:
                                if stops[x]:
                                    kept_stops[x] = stops[x]
                                if begins[x]:
                                    kept_begins[x] = begins[x]
                    stops, begins = kept_stops, kept_begins
                bounds = _bounds(stops, begins, len(order), scale)
                cut, withdrawn = [], set()
                for idx, (_, _, marks, _, _) in enumerate(pieces):
                    parts, off = [], 0
                    while off < len(marks):
                        iv = bisect_left(bounds, marks[off])
                        end = off
                        while end + 1 < len(marks) and bisect_left(bounds, marks[end + 1]) == iv:
                            end += 1
                        parts.append((iv, off, end))
                        off = end + 1
                    cut.append(parts)
                    if len(parts) < 2:
                        continue
                    asc = marks[0] <= marks[-1]
                    for part, side in ((parts[0], "begin" if asc else "stop"), (parts[-1], "stop" if asc else "begin")):
                        if len(set(marks[part[1] : part[2] + 1])) < scale:
                            withdrawn.add((idx, side))
                if withdrawn <= dead:
                    break
                dead |= withdrawn
            comp_audit["run_ends"] += len(set(stops) | set(begins))
            comp_audit["breakpoints"] += len(bounds)
            starts, ends = [0, *(g + 1 for g in bounds)], [*bounds, len(order) - 1]
            members_of: dict[int, Family] = {}
            for (loc, spots, marks, _, _), parts in zip(pieces, cut):
                sign = "+" if marks[0] <= marks[-1] else "-"
                for iv, lo, hi in parts:
                    if ends[iv] - starts[iv] + 1 < scale:
                        comp_demote(loc, spots[lo : hi + 1], BREAKPOINT_REGION)
                        comp_audit[BREAKPOINT_REGION] += 1
                        continue
                    if len(set(marks[lo : hi + 1])) < scale:
                        comp_demote(loc, spots[lo : hi + 1], SUBSCALE_INSTANCE)
                        comp_audit[SUBSCALE_INSTANCE] += 1
                        continue
                    fam = members_of.setdefault(iv, Family(tuple(order[starts[iv] : ends[iv] + 1])))
                    fam.pieces.append(Piece(loc, tuple(spots[lo : hi + 1]), sign))
            comp_families.extend(members_of[iv] for iv in sorted(members_of))
        families.extend(comp_families)
        demoted.update(comp_demoted)
        forced.update(comp_forced)
        audit.update(comp_audit)
        if component_cache is not None and comp_key is not None:
            component_cache[comp_key] = (comp_families, comp_demoted, comp_forced, comp_audit, frozenset(strands[i][0] for i in members))
            if cache_stats is not None:
                cache_stats["component_cache_misses"] = cache_stats.get("component_cache_misses", 0) + 1
    audit["families"] = len(families)
    audit["instances"] = sum(len(f.pieces) for f in families)
    return families, demoted, forced, dict(sorted(audit.items()))


def build_backbone(
    panel: Panel,
    model: ColumnModel,
    blocks: list[RawBlock],
    sequences: dict[Locus, list[tuple[int, GeneKey, int]]],
    *,
    min_segment_columns: int,
    min_block_anchors: int = 8,
    atom_gap: int = 6,
    min_refuters: int = 1,
    max_rounds: int = 100,
    species_tree: SpeciesTree | None = None,
    tree_weighting: str = "root_clade",
    isolated_outgroups: frozenset[str] = frozenset(),
    filter_spanned_ends: bool = False,
    use_incremental: bool = True,
) -> Backbone:
    if min_segment_columns < 2:
        raise ValueError("min_segment_columns must be at least two")
    if max_rounds < 1:
        raise ValueError("max_rounds must be at least one")
    isolated = frozenset(isolated_outgroups)
    scale = min_segment_columns
    masked: dict[GeneKey, tuple[str, int]] = {}
    rounds: list[dict] = []
    if probe.enabled:
        probe.sample("backbone:start", placed=sum(len(pl) for pl in sequences.values()), loci=len(sequences))
    cur_seqs = {loc: list(pl) for loc, pl in sequences.items()}
    incremental = (
        IncrementalOrderCuts(
            panel, model, blocks, min_block_anchors=min_block_anchors, atom_gap=atom_gap,
            min_refuters=min_refuters, species_tree=species_tree, tree_weighting=tree_weighting,
            isolated_outgroups=isolated,
        )
        if use_incremental else None
    )
    comp_cache: dict | None = {} if use_incremental else None
    cache_stats = {"component_cache_hits": 0, "component_cache_misses": 0}
    pending_loci: set[Locus] | None = None
    pending_cols: set[int] | None = None
    forced_ends: dict[Locus, set[int]] = defaultdict(set)

    def ask() -> _State:
        nonlocal pending_loci, pending_cols
        if incremental is not None:
            dl = frozenset(pending_loci) if pending_loci is not None else None
            dc = frozenset(pending_cols) if pending_cols is not None else None
            pending_loci, pending_cols = set(), set()
            state = _State(
                incremental.evaluate(cur_seqs, frozenset(masked), dirty_loci=dl, dirty_columns=dc, include_audit=False),
                forced_ends,
            )
        else:
            cur = {loc: [it for it in pl if it[1] not in masked] for loc, pl in sequences.items()}
            state = _State(
                order_cuts(panel, model, blocks, cur, min_block_anchors=min_block_anchors, atom_gap=atom_gap, min_refuters=min_refuters, masked=frozenset(masked), species_tree=species_tree, tree_weighting=tree_weighting, isolated_outgroups=isolated),
                forced_ends,
            )
        if probe.enabled:
            probe.sample(
                "backbone:ask", round=len(rounds) + 1, cuts=len(state.order.cuts),
                runs=sum(len(r) for r in state.runs.values()), masked=len(masked),
                survey_cache=incremental._survey_cache_size if incremental is not None else 0,
            )
        return state

    def record(step: str, state: _State, demoted: dict[GeneKey, str]) -> int:
        num = len(rounds) + 1
        rounds.append({"round": num, "step": step, "cut_pairs": len(state.order.cuts), "runs": sum(len(r) for r in state.runs.values()), "demoted": dict(sorted(Counter(demoted.values()).items()))})
        rloci, rcols = set(), set()
        for g, reason in demoted.items():
            masked[g] = (reason, num)
            if (col := model.gene_column.get(g)) is not None:
                gene = panel.gene(g)
                rloci.add((gene.genome, gene.chromosome))
                rcols.add(col)
        if incremental is not None:
            for loc in rloci:
                cur_seqs[loc] = [it for it in cur_seqs[loc] if it[1] not in masked]
            if pending_loci is not None:
                pending_loci.update(rloci)
            if pending_cols is not None:
                pending_cols.update(rcols)
        if comp_cache is not None and rloci:
            for k in [k for k, v in comp_cache.items() if not v[4].isdisjoint(rloci)]:
                comp_cache.pop(k, None)
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(
                "backbone round %d step=%s cut_pairs=%d runs=%d demoted=%d "
                "by_reason=%s masked_total=%d",
                num, step, len(state.order.cuts),
                sum(len(r) for r in state.runs.values()), len(demoted),
                ",".join(f"{k}:{v}" for k, v in sorted(Counter(demoted.values()).items())) or "-",
                len(masked),
            )
        if probe.enabled:
            probe.sample(
                f"backbone:record:{step}", round=num, masked=len(masked),
                comp_cache=len(comp_cache) if comp_cache is not None else 0,
                cur_seqs=sum(len(v) for v in cur_seqs.values()),
            )
            probe.flush()
        return num

    levels = [1]
    while levels[-1] * 2 < scale - 1:
        levels.append(levels[-1] * 2)
    if levels[-1] != scale - 1:
        levels.append(scale - 1)

    peel_schedule = (
        ("strict", 1),
        ("solitary", 1),
        ("all", 2),
    )
    state, settled = ask(), True
    for mode, pass_limit in peel_schedule:
        for level in levels:
            final = mode == "all" and level == scale - 1
            passes = 0
            while final or passes < pass_limit:
                if len(rounds) >= max_rounds:
                    settled = False
                    break
                demoted = _minority_short_runs(state, level, mode=mode)
                step = (
                    f"minority_short_runs<={level}"
                    if mode == "all"
                    else f"minority_short_runs_{mode}<={level}"
                )
                if final and not demoted:
                    demoted, step = _subscale_runs(state, scale), "subscale_runs"
                demoted.update(_defects(state))
                if not demoted:
                    break
                record(step, state, demoted)
                state = None  # release the previous Layout before the next one is built
                state = ask()
                passes += 1
            if not settled:
                break
        if not settled:
            break

    converged = False
    while True:
        if probe.enabled:
            probe.sample("backbone:refine:start", round=len(rounds) + 1)
        families, demoted, forced, refinement = _refine(
            state, scale, species_tree, tree_weighting=tree_weighting,
            isolated_outgroups=isolated,
            filter_spanned_ends=filter_spanned_ends,
            component_cache=comp_cache, cache_stats=cache_stats if use_incremental else None,
        )
        if probe.enabled:
            probe.sample("backbone:refine:end", round=len(rounds) + 1, families=len(families), instances=sum(len(f.pieces) for f in families))
        if logger.isEnabledFor(logging.DEBUG):
            logger.debug(
                "backbone refine: round=%d families=%d instances=%d demoted=%d",
                len(rounds) + 1, len(families),
                sum(len(f.pieces) for f in families), len(demoted),
            )
        if not settled or len(rounds) >= max_rounds:
            break
        step = "refinement_feedback"
        fb = (
            _minority_short_runs(state, scale - 1, mode="strict")
            or _minority_short_runs(state, scale - 1, mode="solitary")
            or _minority_short_runs(state, scale - 1, mode="all")
        )
        fb.update((g, r) for g, r in demoted.items() if r in (NONLINEAR_OCCURRENCE, WEAK_LINK))
        fb.update(_defects(state))
        if not fb:
            step, fb = "subscale_runs", _subscale_runs(state, scale)
        if not fb:
            converged = True
            break
        # Preserve consensus-refuted splits discovered by `_monotone_segments`
        # across feedback rounds so split inversions do not stay glued and erode
        # one edge gene per round.
        forced_dirty: set[Locus] = set()
        for loc, pos in forced:
            occs = state.layout.sequence[loc]
            if pos < len(occs):
                end_ord = occs[pos].end_order
                if end_ord not in forced_ends[loc]:
                    forced_ends[loc].add(end_ord)
                    forced_dirty.add(loc)
        if comp_cache is not None and forced_dirty:
            for k in [k for k, v in comp_cache.items() if not v[4].isdisjoint(forced_dirty)]:
                comp_cache.pop(k, None)
        record(step, state, fb)
        families, demoted = [], {}
        state = None  # release the previous Layout before the next one is built
        state = ask()

    # Map all accumulated coordinate-level forced splits back onto the final
    # layout's occurrence positions so boundary provenance retains CONSENSUS_REFUTED.
    all_forced = set(forced)
    for loc, fends in forced_ends.items():
        occs = state.layout.sequence.get(loc)
        if not occs or not fends:
            continue
        ends_sorted = sorted(fends)
        f_idx, n_ends = 0, len(ends_sorted)
        for pos in range(len(occs) - 1):
            prev_end = occs[pos].end_order
            cur_start = occs[pos + 1].start_order
            while f_idx < n_ends and ends_sorted[f_idx] < prev_end:
                f_idx += 1
            if f_idx < n_ends and prev_end <= ends_sorted[f_idx] < cur_start:
                all_forced.add((loc, pos))
                while f_idx < n_ends and ends_sorted[f_idx] < cur_start:
                    f_idx += 1

    if probe.enabled:
        probe.sample("backbone:finalize:start", round=len(rounds) + 1, masked=len(masked))
    final_order = incremental.finalize_audit(state.layout, frozenset(masked)) if incremental is not None else state.order
    for g, reason in demoted.items():
        masked[g] = (reason, len(rounds) + 1)
    refinement["cut_pairs"] = len(final_order.cuts)
    refinement["runs"] = sum(len(r) for r in state.runs.values())
    refinement["converged"] = converged
    backbone_warnings: list[str] = []
    if not converged:
        warn_msg = (
            f"backbone did not converge within max_rounds={max_rounds} "
            f"(rounds_completed={len(rounds)}, masked={len(masked)}, families={len(families)})"
        )
        backbone_warnings.append(warn_msg)
        logger.warning("%s", warn_msg)
        warnings.warn(warn_msg, RuntimeWarning, stacklevel=2)
    refinement["warnings"] = backbone_warnings
    inc_stats = ({**incremental.stats, **cache_stats} if incremental is not None else {})
    if logger.isEnabledFor(logging.DEBUG):
        logger.debug(
            "backbone done: rounds=%d masked=%d converged=%s families=%d forced=%d "
            "junctions=%d junction_status=%s incremental_stats=%s",
            len(rounds), len(masked), converged, len(families), len(all_forced),
            len(final_order.junctions),
            ",".join(
                f"{k}:{v}" for k, v in sorted(
                    Counter(r["status"] for r in final_order.junctions).items()
                )
            ) or "-",
            ",".join(f"{k}:{v}" for k, v in sorted(inc_stats.items())) or "-",
        )
    if probe.enabled:
        probe.sample("backbone:end", rounds=len(rounds), masked=len(masked), converged=converged, families=len(families))
        probe.flush()
    return Backbone(
        final_order,
        families,
        masked,
        all_forced,
        rounds,
        converged,
        refinement,
        species_tree,
        inc_stats,
        tuple(backbone_warnings),
    )


__all__ = ["Backbone", "Family", "Piece", "build_backbone", "consensus_orders", "oriented_chain", "refine_order"]
