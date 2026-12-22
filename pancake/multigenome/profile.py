#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Signed iterative profile rescan over genome-qualified anchor columns (ARCHITECTURE §0.1, §0.4)."""

from __future__ import annotations

import hashlib
import json
import logging
import zlib
from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Iterator, Mapping

from pancake.multigenome.column_evidence import AnchorEvidence, compute_panel_ks
from pancake.multigenome.memprobe import probe
from pancake.multigenome.model import Gene, GeneKey, Panel, RawBlock, direction_sign

logger = logging.getLogger(__name__)


def _digest(prefix: str, payload: object) -> str:
    text = json.dumps(payload, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
    return prefix + hashlib.sha256(text.encode("utf-8")).hexdigest()[:16]


class _CompactConflictList:
    """Chunked zlib-compressed NDJSON store for conflict dicts (exact iteration order)."""

    __slots__ = ("_buf", "_chunks", "_chunk_size", "_type_counts", "_total")

    def __init__(self, chunk_size: int = 4096) -> None:
        self._buf: list[dict] = []
        self._chunks: list[bytes] = []
        self._chunk_size = chunk_size
        self._type_counts: Counter[str] = Counter()
        self._total = 0

    def append(self, record: dict) -> None:
        self._type_counts[record["type"]] += 1
        self._total += 1
        self._buf.append(record)
        if len(self._buf) >= self._chunk_size:
            self.flush()

    def flush(self) -> None:
        if not self._buf:
            return
        raw = "\n".join(
            json.dumps(r, ensure_ascii=False, sort_keys=True, separators=(",", ":"))
            for r in self._buf
        ).encode("utf-8")
        self._chunks.append(zlib.compress(raw, level=1))
        self._buf.clear()

    def type_counts(self) -> dict[str, int]:
        return dict(sorted(self._type_counts.items()))

    def iter_dicts(self) -> Iterator[dict]:
        for chunk in self._chunks:
            text = zlib.decompress(chunk).decode("utf-8")
            for line in text.split("\n"):
                if line:
                    yield json.loads(line)
        yield from self._buf

    def __len__(self) -> int:
        return self._total


@dataclass(slots=True)
class Column:
    number: int
    seeds: frozenset[GeneKey]
    members: dict[str, set[GeneKey]]
    column_id: str = ""

    def __post_init__(self) -> None:
        self.column_id = _digest("C", sorted(self.seeds))


class ColumnModel:
    """Position columns with copy-aware weighted linkage and Ks layer guards."""

    def __init__(
        self,
        blocks: Iterable[RawBlock],
        panel: Panel | None = None,
        *,
        allow_copies: bool = False,
        copy_genomes: Iterable[str] = (),
        merge_rule: str = "weighted",
        merge_fraction: float = 0.15,
        peak_fraction: float = 0.05,
        use_ks: bool = True,
        ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
        ks_audit: dict | None = None,
        compact_conflicts: bool = False,
        declared_pairs: Iterable[tuple[str, str]] | None = None,
        isolated_outgroups: Iterable[str] = (),
    ):
        blocks = list(blocks)
        if merge_rule not in ("weighted", "single_link"):
            raise ValueError(f"unknown column merge rule: {merge_rule}")
        if not 0 < merge_fraction <= 1:
            raise ValueError("merge_fraction must be in (0, 1]")
        if not 0 <= peak_fraction <= 1:
            raise ValueError("peak_fraction must be in [0, 1]")
        self.allow_copies = allow_copies
        self.copy_genomes = set(copy_genomes)
        self.isolated_outgroups: frozenset[str] = frozenset(isolated_outgroups)
        self.merge_rule = merge_rule
        self.merge_fraction = merge_fraction
        self.peak_fraction = min(peak_fraction, merge_fraction)
        self.use_ks = use_ks
        self._declared_pairs: frozenset[tuple[str, str]] | None = (
            frozenset((a, b) if a <= b else (b, a) for a, b in declared_pairs)
            if declared_pairs is not None
            else None
        )
        self._block_by_id = {b.block_id: b for b in blocks}
        genes = sorted({g for b in blocks for a in b.anchors for g in (a.gene1, a.gene2)})
        self.parent = {g: g for g in genes}
        self._members = {g: {g[0]: {g}} for g in genes}
        self._compact_conflicts: _CompactConflictList | None = (
            _CompactConflictList() if compact_conflicts else None
        )
        self.conflicts: list[dict] = []
        self._conflict_sink = self._compact_conflicts if compact_conflicts else self.conflicts
        weighted_copies = merge_rule == "weighted" and allow_copies and bool(self.copy_genomes)
        use_evidence = weighted_copies or (merge_rule == "weighted" and use_ks and bool(ks_index))
        self.evidence = (
            AnchorEvidence(blocks, ks_index=ks_index, use_ks=use_ks)
            if use_evidence
            else None
        )
        self.ks_index = dict(self.evidence.ks_index) if self.evidence is not None else {}
        self._layers = (
            {g: defaultdict(set) for g in genes}
            if self.evidence is not None and use_ks
            else None
        )
        self._gene_sets: dict[GeneKey, set[GeneKey]] | None = (
            {g: {g} for g in genes} if weighted_copies else None
        )
        self._internal_max: dict[GeneKey, float] | None = (
            {g: 0.0 for g in genes} if weighted_copies else None
        )
        self._weighted_scores: list[float] = []
        self._weighted_rejected = self._hub_accepted = 0
        self._union_attempts = self._union_same_column = self._union_merged = 0
        self._weak_linkage_reasons: Counter[str] = Counter()
        if ks_audit is not None:
            self._ks_audit = dict(ks_audit)
        elif not use_ks or merge_rule != "weighted":
            self._ks_audit = {"status": "disabled", "method": "NG86"}
        else:
            self._ks_audit = {"status": "supplied" if ks_index is not None else "unknown", "method": "NG86"}
        self._block_ids = [b.block_id for b in blocks]
        # Per-root map of packed side_id -> packed contiguous index span (lo << 32) | hi
        # (or -1 if a gene already occurred non-contiguously on that side before any union).
        self._block_spans: dict[GeneKey, dict[int, int]] | None = None
        if panel is not None and allow_copies and self.copy_genomes:
            gene_order = {g: panel.genes[g].order for g in genes}
            spans: dict[GeneKey, dict[int, int]] = {g: {} for g in genes}
            for idx, block in enumerate(blocks):
                ancs = block.anchors
                for side in (1, 2):
                    if side == 1:
                        ordered = sorted(
                            ancs,
                            key=lambda a: (gene_order[a.gene1], gene_order[a.gene2]),
                        )
                        side_genes = [a.gene1 for a in ordered]
                    else:
                        ordered = sorted(
                            ancs,
                            key=lambda a: (gene_order[a.gene2], gene_order[a.gene1]),
                        )
                        side_genes = [a.gene2 for a in ordered]
                    side_id = (idx << 1) | (side - 1)
                    pos = 0
                    n = len(side_genes)
                    while pos < n:
                        g = side_genes[pos]
                        end = pos
                        while end + 1 < n and side_genes[end + 1] == g:
                            end += 1
                        sg = spans[g]
                        sg[side_id] = -1 if side_id in sg else ((pos << 32) | end)
                        pos = end + 1
            self._block_spans = spans

        iso = self.isolated_outgroups
        adj = self.evidence.adjacency if self.evidence is not None else None
        # Order-invariant Kruskal-style merge schedule: prioritize ingroup edges
        # before outgroup edges, primary/recent Ks strata before ancient cross-Ks
        # paralog blocks, and highest total pair evidence mass first so strong
        # backbone edges establish component internal_max before weaker
        # cross-copy bridges are evaluated, regardless of input block/anchor order.
        candidates: list[tuple[int, int, float, int, GeneKey, GeneKey, str]] = []
        for block in blocks:
            is_iso = 1 if (iso and (block.genome1 in iso or block.genome2 in iso)) else 0
            is_ancient = (
                1
                if (self.evidence is not None and self.use_ks and self.evidence.is_ancient_cross_block(block))
                else 0
            )
            n_anc = block.n_anchors
            bid = block.block_id
            for anchor in block.anchors:
                u, v = anchor.gene1, anchor.gene2
                canon_u, canon_v = (u, v) if u <= v else (v, u)
                pw = float(adj.get(u, {}).get(v, n_anc)) if adj is not None else float(n_anc)
                candidates.append(
                    (is_iso, is_ancient, -pw, -n_anc, canon_u, canon_v, bid)
                )
        candidates.sort()
        for _iso, _anc, _neg_pw, _neg_n, g1, g2, bid in candidates:
            self._union(g1, g2, bid)

        roots: dict[GeneKey, list[GeneKey]] = {}
        for g in genes:
            roots.setdefault(self._find(g), []).append(g)
        self.columns: dict[int, Column] = {}
        self.gene_column: dict[GeneKey, int] = {}
        for num, root in enumerate(sorted(roots, key=lambda r: sorted(roots[r]))):
            members = {gn: set(ms) for gn, ms in sorted(self._members[root].items())}
            self.columns[num] = Column(num, frozenset(roots[root]), members)
            for g in roots[root]:
                self.gene_column[g] = num
        scores = sorted(self._weighted_scores)
        self.audit = {
            "merge_rule": merge_rule, "merge_fraction": merge_fraction, "peak_fraction": self.peak_fraction,
            "weighted_accepted": len(scores), "weighted_rejected": self._weighted_rejected,
            "single_copy_hub_accepted": self._hub_accepted,
            "relative_average_weight": {
                "min": scores[0] if scores else None,
                "median": scores[len(scores) // 2] if scores else None,
                "max": scores[-1] if scores else None,
            },
            "ks": {
                **self._ks_audit, "enabled": use_ks,
                "layer_report": self.evidence.layer_report if self.evidence is not None else [],
                "cross_pair_report": self.evidence.cross_pair_report if self.evidence is not None else [],
            },
            "conflicts": (
                self._compact_conflicts.type_counts()
                if self._compact_conflicts is not None
                else dict(sorted(Counter(r["type"] for r in self.conflicts).items()))
            ),
        }
        if self._compact_conflicts is not None:
            self._compact_conflicts.flush()
        self.member_source: dict[GeneKey, str] = {g: "block" for g in self.gene_column}
        # The span/linkage/union-find indexes and the weighted adjacency mass are
        # construction-only: every consumer runs inside _union during __init__.
        self._block_spans = None
        self._gene_sets = None
        self._internal_max = None
        self._members = {}
        self.parent = {}
        self._block_by_id = {}
        self._block_ids = []
        self._layers = None
        self._weighted_scores = []
        if self.evidence is not None:
            self.evidence.adjacency = {}
        if probe.enabled:
            probe.sample("column_model:linkage_indexes_released", genes=len(self.gene_column))

    def _find(self, gene: GeneKey) -> GeneKey:
        parent = self.parent
        root = gene
        while parent[root] != root:
            root = parent[root]
        while parent[gene] != root:
            parent[gene], gene = root, parent[gene]
        return root

    def _nonunique_bridge_sides(self, left: GeneKey, right: GeneKey) -> list[tuple[int, int]]:
        if self._block_spans is None:
            return []
        sl = self._block_spans[left]
        sr = self._block_spans[right]
        if not sl or not sr:
            return []
        if len(sl) > len(sr):
            sl, sr = sr, sl
        invalid: list[tuple[int, int]] = []
        for side_id, span_a in sl.items():
            span_b = sr.get(side_id)
            if span_b is not None:
                if (
                    span_a < 0
                    or span_b < 0
                    or (
                        (span_a & 0xFFFFFFFF) + 1 != (span_b >> 32)
                        and (span_b & 0xFFFFFFFF) + 1 != (span_a >> 32)
                    )
                ):
                    invalid.append((side_id >> 1, (side_id & 1) + 1))
        if len(invalid) > 1:
            invalid.sort()
        return invalid

    def _average_linkage(self, left: GeneKey, right: GeneKey) -> dict:
        assert self.evidence is not None
        assert self._gene_sets is not None and self._internal_max is not None
        adj = self.evidence.adjacency
        left_set = self._gene_sets[left]
        right_set = self._gene_sets[right]
        ml = self._members[left]
        mr = self._members[right]
        if len(left_set) <= len(right_set):
            small_set, large_set = left_set, right_set
            small_m, large_m = ml, mr
        else:
            small_set, large_set = right_set, left_set
            small_m, large_m = mr, ml
        total = maximum = 0.0
        nonzero = 0
        small_hit: GeneKey | None = None
        small_multi = False
        large_hit: GeneKey | None = None
        large_multi = False
        for first in small_set:
            fa = adj.get(first)
            if not fa:
                continue
            for second, w in fa.items():
                if second in large_set:
                    total += w
                    if w > maximum:
                        maximum = w
                    nonzero += 1
                    if small_hit is None:
                        small_hit = first
                    elif small_hit != first:
                        small_multi = True
                    if large_hit is None:
                        large_hit = second
                    elif large_hit != second:
                        large_multi = True
        il = self._internal_max[left]
        ir = self._internal_max[right]
        internal_max = il if il >= ir else ir
        declared = self._declared_pairs
        if declared is None:
            possible = len(left_set) * len(right_set)
        else:
            possible = 0
            for g1, s1 in ml.items():
                n1 = len(s1)
                for g2, s2 in mr.items():
                    key = (g1, g2) if g1 <= g2 else (g2, g1)
                    if key in declared:
                        possible += n1 * len(s2)
            if possible < nonzero:
                possible = nonzero
        mean = total / possible if possible else 0.0
        rel_avg = mean / maximum if maximum else 0.0
        rel_peak = maximum / internal_max if internal_max else 1.0
        hub = False
        if total:
            if (
                not small_multi
                and small_hit is not None
                and small_hit[0] not in large_m
                and len(small_m[small_hit[0]]) == 1
            ):
                if declared is None:
                    hub = nonzero / len(large_set) >= 0.5
                else:
                    sh_g = small_hit[0]
                    denom = sum(
                        len(s2)
                        for g2, s2 in large_m.items()
                        if ((sh_g, g2) if sh_g <= g2 else (g2, sh_g)) in declared
                    )
                    hub = denom >= 2 and nonzero / denom >= 0.5
            if (
                not hub
                and not large_multi
                and large_hit is not None
                and large_hit[0] not in small_m
                and len(large_m[large_hit[0]]) == 1
            ):
                if declared is None:
                    hub = nonzero / len(small_set) >= 0.5
                else:
                    lh_g = large_hit[0]
                    denom = sum(
                        len(s1)
                        for g1, s1 in small_m.items()
                        if ((lh_g, g1) if lh_g <= g1 else (g1, lh_g)) in declared
                    )
                    hub = denom >= 2 and nonzero / denom >= 0.5
        single_edge = not hub and len(left_set) >= 2 and len(right_set) >= 2 and nonzero < 2
        weak_peak = internal_max > 0 and rel_peak < self.peak_fraction
        if weak_peak:
            hub = False
        return {
            "total_weight": total, "mean_weight": mean, "max_weight": maximum,
            "internal_max_weight": internal_max, "relative_peak_weight": rel_peak,
            "relative_average_weight": rel_avg, "nonzero_pairs": nonzero,
            "possible_pairs": possible, "single_copy_hub": hub,
            "weak_peak": weak_peak, "multi_gene_single_edge": single_edge,
        }

    def _cross_max_weight(self, left: GeneKey, right: GeneKey) -> float:
        assert self.evidence is not None and self._gene_sets is not None
        adj = self.evidence.adjacency
        left_set = self._gene_sets[left]
        right_set = self._gene_sets[right]
        if len(left_set) <= len(right_set):
            small_set, large_set = left_set, right_set
        else:
            small_set, large_set = right_set, left_set
        cross_max = 0.0
        for first in small_set:
            fa = adj.get(first)
            if not fa:
                continue
            for second, w in fa.items():
                if second in large_set and w > cross_max:
                    cross_max = w
        return cross_max

    def _cross_ks_conflict(self, left: GeneKey, right: GeneKey, block: RawBlock) -> dict | None:
        if self.evidence is None or not self.use_ks or not self.evidence.is_ancient_cross_block(block):
            return None
        shared = self._members[left].keys() & self._members[right].keys()
        if not shared:
            return None
        block_ks = self.evidence.cross_block_ks[block.block_id]
        pair = tuple(sorted((block.genome1, block.genome2)))
        orth_ks = self.evidence.pair_ortholog_ks[pair]
        if self._layers is not None:
            younger = {}
            for gn in sorted(shared):
                layers = set(self._layers[left].get(gn, ())) | set(self._layers[right].get(gn, ()))
                young = sorted(
                    ly for ly in layers
                    if ly >= 0 and (mks := self.evidence.layer_ks_mean.get((gn, ly))) is not None
                    and mks > 0 and block_ks >= 2.0 * mks
                )
                if young:
                    younger[gn] = young
            if younger:
                return {"scope": "cross_genome_younger_layer", "pair": list(pair), "block_ks": round(block_ks, 4), "ortholog_ks": round(orth_ks, 4), "genome_layers": younger}
        if (block.genome1 in shared or block.genome2 in shared) and (orth_adj := self.evidence.cross_ortholog_edges.get(pair, {})):
            lg = self._gene_sets[left] if self._gene_sets is not None else {g for ms in self._members[left].values() for g in ms}
            rg = self._gene_sets[right] if self._gene_sets is not None else {g for ms in self._members[right].values() for g in ms}
            if any(orth_adj.get(g, frozenset()) & lg for g in lg) and any(orth_adj.get(g, frozenset()) & rg for g in rg):
                return {"scope": "cross_genome_saturated_ortholog", "pair": list(pair), "block_ks": round(block_ks, 4), "ortholog_ks": round(orth_ks, 4), "genomes": sorted(shared)}
        return None

    def _ks_conflicts(self, left: GeneKey, right: GeneKey, cur_layer: int | None, cur_genome: str | None) -> dict[str, list[int]]:
        if self._layers is None:
            return {}
        conflicts = {}
        for gn in sorted(self._members[left].keys() & self._members[right].keys()):
            layers = {ly for ly in (set(self._layers[left].get(gn, ())) | set(self._layers[right].get(gn, ()))) if ly >= 0}
            if gn == cur_genome and cur_layer is not None and cur_layer >= 0:
                layers.add(cur_layer)
            if len(layers) > 1:
                conflicts[gn] = sorted(layers)
        return conflicts

    def _union(self, first: GeneKey, second: GeneKey, block_id: str) -> bool:
        self._union_attempts += 1
        left, right = self._find(first), self._find(second)
        block = self._block_by_id[block_id]
        cur_layer = (
            self.evidence.layer(block)
            if self.evidence is not None and self._layers is not None
            else None
        )
        cur_genome = block.genome1 if cur_layer is not None else None
        if left == right:
            self._union_same_column += 1
            if self._layers is not None and cur_layer is not None:
                self._layers[left][cur_genome].add(cur_layer)
            return True
        ml, mr = self._members[left], self._members[right]
        if self.isolated_outgroups and (
            block.genome1 in self.isolated_outgroups
            or block.genome2 in self.isolated_outgroups
        ):
            if (
                any(g not in self.isolated_outgroups for g in ml)
                and any(g not in self.isolated_outgroups for g in mr)
            ):
                self._conflict_sink.append(
                    {
                        "type": "outgroup_ingroup_bridge",
                        "block_id": block_id,
                        "outgroups": sorted(
                            g
                            for g in (block.genome1, block.genome2)
                            if g in self.isolated_outgroups
                        ),
                    }
                )
                return False
        shared = ml.keys() & mr.keys()
        if shared:
            forbidden = shared - self.copy_genomes
            if not self.allow_copies or forbidden:
                self._conflict_sink.append(
                    {
                        "type": "copy_conflicting_anchor", "block_id": block_id,
                        "genomes": sorted(shared), "unannotated_genomes": sorted(forbidden),
                        "left": sorted(g for ms in ml.values() for g in ms),
                        "right": sorted(g for ms in mr.values() for g in ms),
                    }
                )
                return False
        if invalid := self._nonunique_bridge_sides(left, right):
            self._conflict_sink.append(
                {
                    "type": "nonunique_column_bridge", "block_id": block_id, "genomes": sorted(shared),
                    "existing_blocks": [
                        {"block_id": self._block_ids[i], "side": s}
                        for i, s in sorted(invalid, key=lambda k: (self._block_ids[k[0]], k[1]))
                    ],
                }
            )
            return False
        if self._layers is not None:
            if layer_conflicts := self._ks_conflicts(left, right, cur_layer, cur_genome):
                self._conflict_sink.append({"type": "ks_layer_conflict", "block_id": block_id, "genome_layers": layer_conflicts})
                return False
            if (cross_ks := self._cross_ks_conflict(left, right, block)) is not None:
                self._conflict_sink.append({"type": "cross_ks_paralog_conflict", "block_id": block_id, **cross_ks})
                return False
        cross_max: float | None = None
        if shared and self.evidence is not None and self._gene_sets is not None:
            linkage = self._average_linkage(left, right)
            reason = (
                "weak_peak_bridge" if linkage["weak_peak"]
                else "single_edge_bridge" if linkage["multi_gene_single_edge"]
                else "weak_average_weight" if not linkage["single_copy_hub"] and linkage["relative_average_weight"] < self.merge_fraction
                else None
            )
            if reason is not None:
                self._weighted_rejected += 1
                self._weak_linkage_reasons[reason] += 1
                self._conflict_sink.append(
                    {"type": "weak_average_linkage", "reason": reason, "block_id": block_id, "genomes": sorted(shared), "threshold": self.merge_fraction, "peak_threshold": self.peak_fraction, **linkage}
                )
                return False
            if linkage["single_copy_hub"]:
                self._hub_accepted += 1
            self._weighted_scores.append(linkage["relative_average_weight"])
            cross_max = linkage["max_weight"]
        root, other = (left, right) if left < right else (right, left)
        if self._internal_max is not None:
            if cross_max is None:
                cross_max = self._cross_max_weight(left, right)
            il = self._internal_max[root]
            ir = self._internal_max.pop(other)
            self._internal_max[root] = max(il, ir, cross_max)
        self.parent[other] = root
        m_root = self._members[root]
        m_other = self._members.pop(other)
        if len(m_root) < len(m_other):
            m_root, m_other = m_other, m_root
            self._members[root] = m_root
        for gn, ms in m_other.items():
            cur = m_root.get(gn)
            if cur is None:
                m_root[gn] = ms
            else:
                cur.update(ms)
        if self._gene_sets is not None:
            gs_root = self._gene_sets[root]
            gs_other = self._gene_sets.pop(other)
            if len(gs_root) < len(gs_other):
                gs_root, gs_other = gs_other, gs_root
                self._gene_sets[root] = gs_root
            gs_root.update(gs_other)
        if self._block_spans is not None:
            sa = self._block_spans[root]
            sb = self._block_spans.pop(other)
            if len(sa) < len(sb):
                sa, sb = sb, sa
                self._block_spans[root] = sa
            for side_id, span_b in sb.items():
                span_a = sa.get(side_id)
                if span_a is None:
                    sa[side_id] = span_b
                elif span_a < 0 or span_b < 0:
                    sa[side_id] = -1
                else:
                    lo_a, hi_a = span_a >> 32, span_a & 0xFFFFFFFF
                    lo_b, hi_b = span_b >> 32, span_b & 0xFFFFFFFF
                    lo = lo_a if lo_a < lo_b else lo_b
                    hi = hi_a if hi_a > hi_b else hi_b
                    sa[side_id] = (lo << 32) | hi
        if self._layers is not None:
            la = self._layers[root]
            lb = self._layers.pop(other)
            if len(la) < len(lb):
                la, lb = lb, la
                self._layers[root] = la
            for gn, ls in lb.items():
                la[gn].update(ls)
            if cur_layer is not None:
                la[cur_genome].add(cur_layer)
        self._union_merged += 1
        return True

    def add_member(self, column_number: int, gene: GeneKey, source: str) -> bool:
        if gene in self.gene_column:
            return False
        col = self.columns[column_number]
        existing = col.members.get(gene[0], set())
        if existing and (not self.allow_copies or gene[0] not in self.copy_genomes):
            self._conflict_sink.append({"type": "copy_conflicting_profile_gene", "column_id": col.column_id, "gene": gene, "existing": sorted(existing), "source": source})
            return False
        col.members.setdefault(gene[0], set()).add(gene)
        self.gene_column[gene] = column_number
        self.member_source[gene] = source
        return True

    def match_alphabet(self, neighbors: dict[GeneKey, set[GeneKey]], *, min_support: int = 1) -> dict[GeneKey, set[int]]:
        support: dict[GeneKey, dict[int, set[str]]] = {
            g: {c: set(self.columns[c].members)} for g, c in self.gene_column.items()
        }
        for gene, partners in neighbors.items():
            if gene in self.gene_column:
                continue
            for p in partners:
                if p in self.gene_column:
                    support.setdefault(gene, {}).setdefault(self.gene_column[p], set()).add(p[0])
        return {g: {c for c, gs in cols.items() if len(gs) >= min_support} for g, cols in support.items()}


@dataclass
class Level:
    level_id: str
    genome: str
    chromosome: str
    start_order: int
    end_order: int
    orientation: str
    hits: list[tuple[int, GeneKey]]
    source: str
    evidence: tuple[str, ...] = ()
    n_new: int = 0
    coordinate_system: str = "gene_order"
    status: str = "present"

    @property
    def n_anchors(self) -> int:
        return len(self.hits)


@dataclass
class ProfileBlock:
    block: RawBlock
    reversed: bool


@dataclass
class Profile:
    profile_id: str
    columns: tuple[int, ...]
    blocks: list[ProfileBlock] = field(default_factory=list)
    levels: list[Level] = field(default_factory=list)


@dataclass
class Candidate:
    profile_id: str
    columns: tuple[int, ...]
    genome: str
    chromosome: str
    start_order: int
    end_order: int
    orientation: str
    hits: list[tuple[int, GeneKey]]


@dataclass
class ProfileResult:
    model: ColumnModel
    profiles: list[Profile]
    conflicts: list[dict]
    rounds_completed: int
    _compact_model_conflicts: _CompactConflictList | None = None

    def iter_conflicts(self) -> Iterator[dict]:
        if self._compact_model_conflicts is not None:
            yield from self._compact_model_conflicts.iter_dicts()
        yield from self.conflicts


def _concordant_block_anchors(block: RawBlock, model: ColumnModel) -> tuple[list, int]:
    """Split block anchors into column-concordant (``col(g1) == col(g2)``) and discordant count."""
    concordant = []
    n_discordant = 0
    for a in block.anchors:
        if model.gene_column.get(a.gene1) == model.gene_column.get(a.gene2) and a.gene1 in model.gene_column:
            concordant.append(a)
        else:
            n_discordant += 1
    return concordant, n_discordant


def _block_sequence(block: RawBlock, panel: Panel, model: ColumnModel) -> tuple[int, ...] | None:
    """Extract a duplicate-free column sequence verified across BOTH sides of ``block``."""
    concordant, _ = _concordant_block_anchors(block, model)
    if not concordant:
        return None
    seq1: list[int] = []
    for a in sorted(concordant, key=lambda a: (panel.gene(a.gene1).order, panel.gene(a.gene2).order)):
        col = model.gene_column[a.gene1]
        if not seq1 or seq1[-1] != col:
            seq1.append(col)
    if len(set(seq1)) != len(seq1):
        return None
    seq2: list[int] = []
    for a in sorted(concordant, key=lambda a: (panel.gene(a.gene2).order, panel.gene(a.gene1).order)):
        col = model.gene_column[a.gene2]
        if not seq2 or seq2[-1] != col:
            seq2.append(col)
    if len(set(seq2)) != len(seq2):
        return None
    return tuple(seq1)


def _new_level(profile: Profile, block: RawBlock, side: int, panel: Panel, model: ColumnModel) -> Level | None:
    try:
        sign = direction_sign(block.direction)
    except ValueError:
        return None
    concordant, _ = _concordant_block_anchors(block, model)
    if not concordant:
        return None
    orient = "-" if side == 2 and sign == -1 else "+"
    if next(pb for pb in profile.blocks if pb.block is block).reversed:
        orient = "+" if orient == "-" else "-"
    hits = [(model.gene_column[g], g) for a in concordant for g in (a.gene1 if side == 1 else a.gene2,)]
    genes = [panel.gene(g) for _, g in hits]
    start, end, gene = min(g.order for g in genes), max(g.order for g in genes), genes[0]
    lid = _digest("L", [profile.profile_id, gene.genome, gene.chromosome, start, end, orient, "block"])
    return Level(lid, gene.genome, gene.chromosome, start, end, orient, hits, "block", (block.block_id,))


def build_profiles(blocks: Iterable[RawBlock], panel: Panel, model: ColumnModel, *, min_block_anchors: int = 8) -> tuple[list[Profile], list[dict]]:
    grouped: dict[tuple[str, ...], Profile] = {}
    conflicts: list[dict] = []
    for block in sorted(blocks, key=lambda b: b.block_id):
        if block.n_anchors < min_block_anchors:
            continue
        try:
            direction_sign(block.direction)
        except ValueError:
            conflicts.append({"type": "ambiguous_block_direction", "block_id": block.block_id})
            continue
        concordant, n_discordant = _concordant_block_anchors(block, model)
        if n_discordant > 0:
            conflicts.append(
                {
                    "type": "cross_column_block_anchors",
                    "block_id": block.block_id,
                    "concordant_anchors": len(concordant),
                    "discordant_anchors": n_discordant,
                }
            )
            if len(concordant) < min_block_anchors:
                conflicts.append({"type": "cross_column_block", "block_id": block.block_id})
                continue
        seq = _block_sequence(block, panel, model)
        if seq is None:
            conflicts.append({"type": "nonunique_block_columns", "block_id": block.block_id})
            continue
        fwd = tuple(model.columns[c].column_id for c in seq)
        rev = fwd[::-1] < fwd
        cids = fwd[::-1] if rev else fwd
        ccols = seq[::-1] if rev else seq
        if cids not in grouped:
            grouped[cids] = Profile(_digest("P", cids), ccols)
        grouped[cids].blocks.append(ProfileBlock(block, rev))
    profiles = sorted(grouped.values(), key=lambda p: p.profile_id)
    for prof in profiles:
        levels: dict[str, Level] = {}
        for pb in prof.blocks:
            for side in (1, 2):
                lv = _new_level(prof, pb.block, side, panel, model)
                if lv is None:
                    continue
                if lv.level_id in levels:
                    levels[lv.level_id].evidence = tuple(sorted(set(levels[lv.level_id].evidence) | set(lv.evidence)))
                else:
                    levels[lv.level_id] = lv
        prof.levels = sorted(levels.values(), key=lambda lv: (lv.genome, lv.chromosome, lv.start_order, lv.orientation))
    return profiles, conflicts


def _overlap_ratio(first: tuple[int, int], second: tuple[int, int]) -> float:
    shared = min(first[1], second[1]) - max(first[0], second[0]) + 1
    return 0.0 if shared <= 0 else shared / (min(first[1] - first[0], second[1] - second[0]) + 1)


@dataclass
class _ChainNode:
    gene_index: int
    column_index: int
    start_column: int
    value: tuple[int, int, int, int]
    parent: "_ChainNode | None"


def _better_node(cand: _ChainNode | None, cur: _ChainNode | None):
    return cur if cand is None else (cand if cur is None or cand.value > cur.value else cur)


def _scan_orientation(
    genes: tuple[Gene, ...],
    columns: tuple[int, ...],
    alphabet: dict[GeneKey, set[int]],
    *,
    profile_gap: int,
    min_match: int,
) -> list[tuple[int, int, list[tuple[int, GeneKey]]]]:
    col_idx = {c: i for i, c in enumerate(columns)}
    gene_cols = [sorted(col_idx[c] for c in alphabet.get(g.key, ()) if c in col_idx) for g in genes]
    accepted, masked = [], [False] * len(genes)
    while True:
        history: dict[int, list[_ChainNode | None]] = {}
        best = None
        for idx, cands in enumerate(gene_cols):
            if masked[idx] or not cands:
                continue
            nodes: dict[int, _ChainNode] = {}
            for ci in cands:
                pred = None
                for prev in range(max(0, idx - profile_gap - 1), idx):
                    pref = history.get(prev)
                    if pref is not None and ci:
                        pred = _better_node(pref[ci - 1], pred)
                if pred is None:
                    node = _ChainNode(idx, ci, ci, (1, 0, 0, 0), None)
                else:
                    val = (pred.value[0] + 1, pred.value[1] - (idx - pred.gene_index - 1), pred.value[2] - (ci - pred.column_index - 1), -(ci - pred.start_column))
                    node = _ChainNode(idx, ci, pred.start_column, val, pred)
                nodes[ci] = node
                best = _better_node(node, best)
            pref, cur = [], None
            for ci in range(len(columns)):
                cur = _better_node(nodes.get(ci), cur)
                pref.append(cur)
            history[idx] = pref
            history.pop(idx - profile_gap - 1, None)
        if best is None or best.value[0] < min_match:
            break
        chain, node = [], best
        while node is not None:
            chain.append(node)
            node = node.parent
        chain.reverse()
        hits = [(columns[n.column_index], genes[n.gene_index].key) for n in chain]
        first, last = chain[0].gene_index, chain[-1].gene_index
        accepted.append((genes[first].order, genes[last].order, hits))
        for idx in range(first, last + 1):
            masked[idx] = True
    return accepted


def rescan_profiles(
    profiles: list[Profile],
    panel: Panel,
    model: ColumnModel,
    neighbors: dict[GeneKey, set[GeneKey]],
    *,
    profile_gap: int = 6,
    min_match: int = 8,
    min_support: int = 2,
    max_rounds: int = 3,
) -> tuple[int, list[dict]]:
    conflicts: list[dict] = []
    rounds_completed = 0
    stop_reason = "max_rounds"
    verbose = logger.isEnabledFor(logging.DEBUG)
    req_sup = min(min_support, max(1, len(panel.genomes) - 1))
    by_profile = {p.profile_id: p for p in profiles}
    for rnd in range(1, max_rounds + 1):
        alphabet = model.match_alphabet(neighbors, min_support=req_sup)
        new_genes = sum(1 for g in alphabet if g not in model.gene_column)
        conflicts_before = len(conflicts)
        if not new_genes:
            stop_reason = "alphabet_no_new"
            break
        col_genes: dict[int, set[GeneKey]] = defaultdict(set)
        for g, gcols in alphabet.items():
            for c in gcols:
                col_genes[c].add(g)
        candidates: list[Candidate] = []
        for prof in profiles:
            if len(prof.columns) < min_match:
                continue
            known: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
            for lv in prof.levels:
                known[(lv.genome, lv.chromosome)].append((lv.start_order, lv.end_order))
            loci = {(panel.gene(g).genome, panel.gene(g).chromosome) for c in prof.columns for g in col_genes.get(c, ())}
            for locus in sorted(loci):
                genes = panel.chromosomes[locus]
                for orient, cols in (("+", prof.columns), ("-", prof.columns[::-1])):
                    for s, e, hits in _scan_orientation(genes, cols, alphabet, profile_gap=profile_gap, min_match=min_match):
                        if not any(_overlap_ratio((s, e), iv) >= 0.5 for iv in known.get(locus, ())):
                            candidates.append(Candidate(prof.profile_id, prof.columns, locus[0], locus[1], s, e, orient, hits))
        grouped: dict[tuple, list[Candidate]] = defaultdict(list)
        for c in candidates:
            grouped[(c.profile_id, c.genome, c.chromosome, c.start_order, c.end_order)].append(c)
        selected = []
        for grp in grouped.values():
            top = max(len(c.hits) for c in grp)
            best = [c for c in grp if len(c.hits) == top]
            if len({c.orientation for c in best}) > 1:
                g0 = grp[0]
                conflicts.append({"type": "orientation_tie", "profile_id": g0.profile_id, "genome": g0.genome, "chromosome": g0.chromosome, "start_order": g0.start_order, "end_order": g0.end_order})
            else:
                selected.append(best[0])
        selected.sort(key=lambda c: (-sum(g not in model.gene_column for _, g in c.hits), -len(c.hits), c.profile_id, c.genome, c.chromosome, c.start_order, c.end_order))
        occupied: dict[tuple[str, str, str], list[tuple[int, int]]] = defaultdict(list)
        additions = 0
        occupancy_skips = 0
        for c in selected:
            span, okey = (c.start_order, c.end_order), (c.profile_id, c.genome, c.chromosome)
            if any(_overlap_ratio(span, other) >= 0.5 for other in occupied.get(okey, ())):
                occupancy_skips += 1
                continue
            src = f"round{rnd}"
            added = [(col, g) for col, g in c.hits if model.add_member(col, g, src)]
            if not added:
                continue
            prof = by_profile[c.profile_id]
            lid = _digest("L", [prof.profile_id, c.genome, c.chromosome, c.start_order, c.end_order, c.orientation, src])
            prof.levels.append(Level(lid, c.genome, c.chromosome, c.start_order, c.end_order, c.orientation, c.hits, src, (prof.profile_id,), len(added), status="partial"))
            occupied[okey].append(span)
            additions += len(added)
        rounds_completed = rnd
        if probe.enabled:
            probe.sample("profiles:round_done", round=rnd, additions=additions)
        if verbose:
            logger.debug(
                "rescan round %d: alphabet=%d new_genes=%d candidates=%d "
                "selected=%d additions=%d occupancy_skips=%d orientation_ties=%d "
                "support>=%d",
                rnd, len(alphabet), new_genes, len(candidates), len(selected),
                additions, occupancy_skips, len(conflicts) - conflicts_before,
                req_sup,
            )
        if not additions:
            stop_reason = "no_additions"
            break
    if verbose:
        logger.debug(
            "rescan stopped: rounds=%d reason=%s", rounds_completed, stop_reason
        )
    return rounds_completed, conflicts


def run_profiles(
    blocks: list[RawBlock],
    panel: Panel,
    neighbors: dict[GeneKey, set[GeneKey]],
    *,
    min_block_anchors: int = 8,
    profile_gap: int = 6,
    min_match: int = 8,
    min_support: int = 2,
    max_rounds: int = 3,
    allow_copies: bool = False,
    copy_genomes: Iterable[str] = (),
    merge_rule: str = "weighted",
    merge_fraction: float = 0.15,
    use_ks: bool = True,
    ks_index: Mapping[tuple[GeneKey, GeneKey], float] | None = None,
    cds_paths: Mapping[str, str | Path] | None = None,
    ks_audit: dict | None = None,
    compact_conflicts: bool = False,
    declared_pairs: Iterable[tuple[str, str]] | None = None,
    isolated_outgroups: Iterable[str] = (),
) -> ProfileResult:
    if ks_index is not None and cds_paths is not None:
        raise ValueError("ks_index and cds_paths are mutually exclusive")
    if not use_ks and (ks_index is not None or cds_paths is not None):
        raise ValueError("Ks inputs require use_ks=True")
    if merge_rule == "single_link" and cds_paths is not None:
        raise ValueError("CDS-backed Ks requires the weighted merge rule")
    computed_ks, resolved_ks_audit = ks_index, ks_audit
    if use_ks and merge_rule == "weighted" and cds_paths is not None:
        computed_ks, resolved_ks_audit = compute_panel_ks(blocks, panel, cds_paths)
    model = ColumnModel(
        blocks, panel, allow_copies=allow_copies, copy_genomes=copy_genomes,
        merge_rule=merge_rule, merge_fraction=merge_fraction,
        use_ks=use_ks, ks_index=computed_ks, ks_audit=resolved_ks_audit,
        compact_conflicts=compact_conflicts,
        declared_pairs=declared_pairs,
        isolated_outgroups=isolated_outgroups,
    )
    if logger.isEnabledFor(logging.DEBUG):
        col_sizes = Counter(
            sum(len(members) for members in c.members.values())
            for c in model.columns.values()
        )
        col_genomes = Counter(len(c.members) for c in model.columns.values())
        multi_copy = sum(
            1 for c in model.columns.values()
            if any(len(members) > 1 for members in c.members.values())
        )
        logger.debug(
            "column model: columns=%d column_sizes=%s genomes_per_column=%s "
            "multi_copy_columns=%d unions=attempts:%d same_column:%d merged:%d "
            "weak_linkage=%s weighted=(accepted:%d rejected:%d hub:%d)",
            len(model.columns),
            ",".join(f"{k}:{v}" for k, v in sorted(col_sizes.items())) or "-",
            ",".join(f"{k}:{v}" for k, v in sorted(col_genomes.items())) or "-",
            multi_copy,
            model._union_attempts, model._union_same_column, model._union_merged,
            ",".join(f"{k}:{v}" for k, v in sorted(model._weak_linkage_reasons.items())) or "-",
            len(model._weighted_scores), model._weighted_rejected, model._hub_accepted,
        )
    if probe.enabled:
        probe.sample(
            "column_model:built", columns=len(model.columns), genes=len(model.gene_column),
        )
    profiles, build_conflicts = build_profiles(blocks, panel, model, min_block_anchors=min_block_anchors)
    rounds, scan_conflicts = rescan_profiles(
        profiles, panel, model, neighbors,
        profile_gap=profile_gap, min_match=min_match, min_support=min_support, max_rounds=max_rounds,
    )
    if model._compact_conflicts is not None:
        model._compact_conflicts.flush()
    return ProfileResult(
        model=model,
        profiles=profiles,
        conflicts=([] if model._compact_conflicts is not None else model.conflicts) + build_conflicts + scan_conflicts,
        rounds_completed=rounds,
        _compact_model_conflicts=model._compact_conflicts,
    )
