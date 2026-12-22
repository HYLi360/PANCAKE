#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""High-density oracle equivalence tests for multigenome performance optimizations."""

from __future__ import annotations

import random
from bisect import bisect_left
from collections import Counter, defaultdict

import pytest

from pancake.multigenome.atoms import AtomFamily, AtomInstance
from pancake.multigenome.backbone import _runs, build_backbone
from pancake.multigenome.column_evidence import AnchorEvidence
from pancake.multigenome.junctions import (
    IncrementalOrderCuts,
    Layout,
    Occurrence,
    Survey,
    order_cuts,
    survey,
)
from pancake.multigenome.model import Anchor, Gene, Panel, RawBlock, make_block
from pancake.multigenome.phasing import phase_copy_slots
from pancake.multigenome.profile import Column, ColumnModel
from pancake.multigenome.tree import SpeciesTree


# ---------------------------------------------------------------------------
# Reference (naive oracle) ColumnModel matching pre-optimization semantics
# ---------------------------------------------------------------------------


class _RefColumnModel:
    """Naive unoptimized ColumnModel oracle for exact behavioral verification."""

    def __init__(
        self,
        blocks,
        panel=None,
        *,
        allow_copies=False,
        copy_genomes=(),
        merge_rule="weighted",
        merge_fraction=0.15,
        peak_fraction=0.05,
        use_ks=True,
        ks_index=None,
    ):
        blocks = list(blocks)
        self.allow_copies = allow_copies
        self.copy_genomes = set(copy_genomes)
        self.merge_rule = merge_rule
        self.merge_fraction = merge_fraction
        self.peak_fraction = min(peak_fraction, merge_fraction)
        self.use_ks = use_ks
        self._block_by_id = {b.block_id: b for b in blocks}
        genes = sorted({g for b in blocks for a in b.anchors for g in (a.gene1, a.gene2)})
        self.parent = {g: g for g in genes}
        self._members = {g: {g[0]: {g}} for g in genes}
        self.conflicts = []
        self.evidence = (
            AnchorEvidence(blocks, ks_index=ks_index, use_ks=use_ks)
            if merge_rule == "weighted" and allow_copies and self.copy_genomes
            else None
        )
        self._layers = {g: defaultdict(set) for g in genes} if self.evidence is not None else None
        self._weighted_scores = []
        self._weighted_rejected = self._hub_accepted = 0
        self._block_sides = {}
        self._block_ids = [b.block_id for b in blocks]
        self._block_contexts = None
        if panel is not None and allow_copies and self.copy_genomes:
            self._block_contexts = {g: set() for g in genes}
            for idx, block in enumerate(blocks):
                for side in (1, 2):
                    ordered = sorted(
                        block.anchors,
                        key=lambda a: (
                            panel.gene(a.gene1 if side == 1 else a.gene2).order,
                            panel.gene(a.gene2 if side == 1 else a.gene1).order,
                        ),
                    )
                    members = tuple(a.gene1 if side == 1 else a.gene2 for a in ordered)
                    key = (idx, side)
                    self._block_sides[key] = members
                    for g in members:
                        self._block_contexts[g].add(key)
        adj = self.evidence.adjacency if self.evidence is not None else None
        candidates = []
        for block in blocks:
            is_ancient = (
                1
                if (self.evidence is not None and use_ks and self.evidence.is_ancient_cross_block(block))
                else 0
            )
            n_anc = block.n_anchors
            bid = block.block_id
            for anchor in block.anchors:
                u, v = anchor.gene1, anchor.gene2
                canon_u, canon_v = (u, v) if u <= v else (v, u)
                pw = float(adj.get(u, {}).get(v, n_anc)) if adj is not None else float(n_anc)
                candidates.append((0, is_ancient, -pw, -n_anc, canon_u, canon_v, bid))
        candidates.sort()
        for _iso, _anc, _neg_pw, _neg_n, g1, g2, bid in candidates:
            self._union(g1, g2, bid)
        roots = {}
        for g in genes:
            roots.setdefault(self._find(g), []).append(g)
        self.columns = {}
        self.gene_column = {}
        for num, root in enumerate(sorted(roots, key=lambda r: sorted(roots[r]))):
            members = {gn: set(ms) for gn, ms in sorted(self._members[root].items())}
            self.columns[num] = Column(num, frozenset(roots[root]), members)
            for g in roots[root]:
                self.gene_column[g] = num
        scores = sorted(self._weighted_scores)
        ks_status = (
            "disabled"
            if not use_ks or merge_rule != "weighted"
            else ("supplied" if ks_index is not None else "unknown")
        )
        self.audit = {
            "merge_rule": merge_rule,
            "merge_fraction": merge_fraction,
            "peak_fraction": self.peak_fraction,
            "weighted_accepted": len(scores),
            "weighted_rejected": self._weighted_rejected,
            "single_copy_hub_accepted": self._hub_accepted,
            "relative_average_weight": {
                "min": scores[0] if scores else None,
                "median": scores[len(scores) // 2] if scores else None,
                "max": scores[-1] if scores else None,
            },
            "ks": {
                "status": ks_status,
                "method": "NG86",
                "enabled": use_ks,
                "layer_report": self.evidence.layer_report if self.evidence is not None else [],
                "cross_pair_report": self.evidence.cross_pair_report if self.evidence is not None else [],
            },
            "conflicts": dict(sorted(Counter(r["type"] for r in self.conflicts).items())),
        }

    def _find(self, gene):
        p = self.parent[gene]
        if p != gene:
            self.parent[gene] = self._find(p)
        return self.parent[gene]

    def _nonunique_bridge_sides(self, left, right):
        if self._block_contexts is None:
            return []
        invalid = []
        for key in sorted(self._block_contexts[left] & self._block_contexts[right]):
            folded = []
            for g in self._block_sides[key]:
                root = self._find(g)
                tok = left if root in (left, right) else root
                if not folded or folded[-1] != tok:
                    folded.append(tok)
            if len(folded) != len(set(folded)):
                invalid.append(key)
        return invalid

    def _average_linkage(self, left, right):
        left_genes = [g for ms in self._members[left].values() for g in ms]
        right_genes = {g for ms in self._members[right].values() for g in ms}
        left_set = set(left_genes)
        total = maximum = internal_max = 0.0
        nonzero = 0
        for first in left_genes:
            for second, w in self.evidence.adjacency.get(first, {}).items():
                if second in right_genes:
                    total += w
                    maximum = max(maximum, w)
                    nonzero += 1
                elif second in left_set and w > internal_max:
                    internal_max = w
        for first in right_genes:
            for second, w in self.evidence.adjacency.get(first, {}).items():
                if second in right_genes and w > internal_max:
                    internal_max = w
        possible = len(left_genes) * len(right_genes)
        mean = total / possible if possible else 0.0
        rel_avg = mean / maximum if maximum else 0.0
        rel_peak = maximum / internal_max if internal_max else 1.0
        hub = False
        if total:
            for gn in sorted(set(self._members[left]) | set(self._members[right])):
                ms = set(self._members[left].get(gn, ())) | set(self._members[right].get(gn, ()))
                if len(ms) != 1:
                    continue
                gene = next(iter(ms))
                partners = right_genes if gene in left_set else left_set
                inc = [w for p, w in self.evidence.adjacency.get(gene, {}).items() if p in partners]
                if sum(inc) == total and len(inc) / len(partners) >= 0.5:
                    hub = True
                    break
        single_edge = not hub and len(left_genes) >= 2 and len(right_genes) >= 2 and nonzero < 2
        weak_peak = internal_max > 0 and rel_peak < self.peak_fraction
        if weak_peak:
            hub = False
        return {
            "total_weight": total,
            "mean_weight": mean,
            "max_weight": maximum,
            "internal_max_weight": internal_max,
            "relative_peak_weight": rel_peak,
            "relative_average_weight": rel_avg,
            "nonzero_pairs": nonzero,
            "possible_pairs": possible,
            "single_copy_hub": hub,
            "weak_peak": weak_peak,
            "multi_gene_single_edge": single_edge,
        }

    def _cross_ks_conflict(self, left, right, block):
        if self.evidence is None or not self.evidence.is_ancient_cross_block(block):
            return None
        shared = set(self._members[left]) & set(self._members[right])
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
                    ly
                    for ly in layers
                    if ly >= 0
                    and (mks := self.evidence.layer_ks_mean.get((gn, ly))) is not None
                    and mks > 0
                    and block_ks >= 2.0 * mks
                )
                if young:
                    younger[gn] = young
            if younger:
                return {
                    "scope": "cross_genome_younger_layer",
                    "pair": list(pair),
                    "block_ks": round(block_ks, 4),
                    "ortholog_ks": round(orth_ks, 4),
                    "genome_layers": younger,
                }
        if (block.genome1 in shared or block.genome2 in shared) and (
            orth_adj := self.evidence.cross_ortholog_edges.get(pair, {})
        ):
            lg = {g for ms in self._members[left].values() for g in ms}
            rg = {g for ms in self._members[right].values() for g in ms}
            if any(orth_adj.get(g, frozenset()) & lg for g in lg) and any(
                orth_adj.get(g, frozenset()) & rg for g in rg
            ):
                return {
                    "scope": "cross_genome_saturated_ortholog",
                    "pair": list(pair),
                    "block_ks": round(block_ks, 4),
                    "ortholog_ks": round(orth_ks, 4),
                    "genomes": sorted(shared),
                }
        return None

    def _ks_conflicts(self, left, right, cur_layer, cur_genome):
        if self._layers is None:
            return {}
        conflicts = {}
        for gn in sorted(set(self._members[left]) & set(self._members[right])):
            layers = {
                ly
                for ly in (set(self._layers[left].get(gn, ())) | set(self._layers[right].get(gn, ())))
                if ly >= 0
            }
            if gn == cur_genome and cur_layer is not None and cur_layer >= 0:
                layers.add(cur_layer)
            if len(layers) > 1:
                conflicts[gn] = sorted(layers)
        return conflicts

    def _union(self, first, second, block_id):
        left, right = self._find(first), self._find(second)
        block = self._block_by_id[block_id]
        cur_layer = self.evidence.layer(block) if self.evidence is not None else None
        cur_genome = block.genome1 if cur_layer is not None else None
        if left == right:
            if self._layers is not None and cur_layer is not None:
                self._layers[left][cur_genome].add(cur_layer)
            return True
        shared = set(self._members[left]) & set(self._members[right])
        forbidden = shared - self.copy_genomes
        if shared and (not self.allow_copies or forbidden):
            self.conflicts.append(
                {
                    "type": "copy_conflicting_anchor",
                    "block_id": block_id,
                    "genomes": sorted(shared),
                    "unannotated_genomes": sorted(forbidden),
                    "left": sorted(g for ms in self._members[left].values() for g in ms),
                    "right": sorted(g for ms in self._members[right].values() for g in ms),
                }
            )
            return False
        if invalid := self._nonunique_bridge_sides(left, right):
            self.conflicts.append(
                {
                    "type": "nonunique_column_bridge",
                    "block_id": block_id,
                    "genomes": sorted(shared),
                    "existing_blocks": [
                        {"block_id": self._block_ids[i], "side": s}
                        for i, s in sorted(invalid, key=lambda k: (self._block_ids[k[0]], k[1]))
                    ],
                }
            )
            return False
        if layer_conflicts := self._ks_conflicts(left, right, cur_layer, cur_genome):
            self.conflicts.append(
                {"type": "ks_layer_conflict", "block_id": block_id, "genome_layers": layer_conflicts}
            )
            return False
        if (cross_ks := self._cross_ks_conflict(left, right, block)) is not None:
            self.conflicts.append({"type": "cross_ks_paralog_conflict", "block_id": block_id, **cross_ks})
            return False
        if shared and self.evidence is not None:
            linkage = self._average_linkage(left, right)
            reason = (
                "weak_peak_bridge"
                if linkage["weak_peak"]
                else "single_edge_bridge"
                if linkage["multi_gene_single_edge"]
                else "weak_average_weight"
                if not linkage["single_copy_hub"] and linkage["relative_average_weight"] < self.merge_fraction
                else None
            )
            if reason is not None:
                self._weighted_rejected += 1
                self.conflicts.append(
                    {
                        "type": "weak_average_linkage",
                        "reason": reason,
                        "block_id": block_id,
                        "genomes": sorted(shared),
                        "threshold": self.merge_fraction,
                        "peak_threshold": self.peak_fraction,
                        **linkage,
                    }
                )
                return False
            if linkage["single_copy_hub"]:
                self._hub_accepted += 1
            self._weighted_scores.append(linkage["relative_average_weight"])
        root, other = sorted((left, right))
        self.parent[other] = root
        for gn, ms in self._members.pop(other).items():
            self._members[root].setdefault(gn, set()).update(ms)
        if self._block_contexts is not None:
            self._block_contexts[root].update(self._block_contexts.pop(other))
        if self._layers is not None:
            for gn, ls in self._layers.pop(other).items():
                self._layers[root][gn].update(ls)
            if cur_layer is not None:
                self._layers[root][cur_genome].add(cur_layer)
        return True


def _assert_column_models_equal(opt: ColumnModel, ref: _RefColumnModel) -> None:
    assert opt.gene_column == ref.gene_column
    assert len(opt.columns) == len(ref.columns)
    for num, ref_col in ref.columns.items():
        opt_col = opt.columns[num]
        assert opt_col.column_id == ref_col.column_id
        assert opt_col.seeds == ref_col.seeds
        assert opt_col.members == ref_col.members
    assert opt.conflicts == ref.conflicts
    assert opt.audit == ref.audit


def _build_random_column_scenario(seed: int, *, with_ks: bool = False):
    rng = random.Random(seed)
    n_genomes = rng.randint(3, 6)
    genomes = [f"G{i}" for i in range(n_genomes)]
    genes = []
    by_genome_chrom = {}
    for g in genomes:
        n_chroms = rng.randint(1, 3)
        for ci in range(n_chroms):
            chrom = f"c{ci}"
            length = rng.randint(6, 14)
            g_ids = []
            for order in range(1, length + 1):
                gid = f"{g}_{chrom}_{order}"
                genes.append(Gene(g, gid, chrom, order))
                g_ids.append(gid)
            by_genome_chrom[(g, chrom)] = g_ids
    panel = Panel(genes)

    # Create a mix of collinear, tandem-duplicate, paralog-bridge, and self-WGD blocks
    blocks = []
    ks_index = {}
    n_blocks = rng.randint(8, 22)
    for bi in range(n_blocks):
        g1 = rng.choice(genomes)
        g2 = rng.choice(genomes)
        c1s = [c for gg, c in by_genome_chrom if gg == g1]
        c2s = [c for gg, c in by_genome_chrom if gg == g2]
        c1 = rng.choice(c1s)
        c2 = rng.choice(c2s)
        if g1 == g2 and c1 == c2 and len(c1s) > 1:
            c2 = rng.choice([c for c in c1s if c != c1])
        l1 = by_genome_chrom[(g1, c1)]
        l2 = by_genome_chrom[(g2, c2)]
        k = rng.randint(2, min(len(l1), len(l2), 8))
        idxs1 = sorted(rng.sample(range(len(l1)), k))
        idxs2 = sorted(rng.sample(range(len(l2)), k))
        if rng.random() < 0.35:
            idxs2 = list(reversed(idxs2))
        anchors = [(l1[i], l2[j]) for i, j in zip(idxs1, idxs2) if not (g1 == g2 and l1[i] == l2[j])]
        # Inject tandem 1-to-2 duplicate anchors on the same block side
        if anchors and rng.random() < 0.45:
            a_i, a_j = rng.choice(idxs1), rng.choice(idxs2)
            extra_j = min(len(l2) - 1, a_j + 1)
            if not (g1 == g2 and l1[a_i] == l2[extra_j]):
                anchors.append((l1[a_i], l2[extra_j]))
        if anchors and rng.random() < 0.35:
            a_i, a_j = rng.choice(idxs1), rng.choice(idxs2)
            extra_i = min(len(l1) - 1, a_i + 1)
            if not (g1 == g2 and l1[extra_i] == l2[a_j]):
                anchors.append((l1[extra_i], l2[a_j]))
        # Deduplicate exact anchor pairs
        anchors = list(dict.fromkeys(anchors))
        if not anchors:
            continue
        blk = make_block(panel, g1, g2, c1, c2, anchors, source=f"s{bi}", source_index=bi)
        blocks.append(blk)
        if with_ks:
            base_ks = rng.choice([0.08, 0.35, 1.2])
            for a in blk.anchors:
                ks_index[(a.gene1, a.gene2)] = round(base_ks + rng.uniform(0.0, 0.04), 4)
    return panel, blocks, genomes, ks_index


@pytest.mark.parametrize("seed", list(range(50)))
def test_column_model_matches_oracle_weighted_randomized(seed):
    panel, blocks, genomes, _ = _build_random_column_scenario(seed, with_ks=False)
    rng = random.Random(seed + 1000)
    copy_genomes = genomes if seed % 3 != 0 else genomes[: max(1, len(genomes) // 2)]
    merge_fraction = rng.choice([0.05, 0.15, 0.35, 0.6])
    peak_fraction = rng.choice([0.02, 0.05, 0.25])
    opt = ColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=copy_genomes,
        merge_rule="weighted",
        merge_fraction=merge_fraction,
        peak_fraction=peak_fraction,
        use_ks=False,
    )
    ref = _RefColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=copy_genomes,
        merge_rule="weighted",
        merge_fraction=merge_fraction,
        peak_fraction=peak_fraction,
        use_ks=False,
    )
    _assert_column_models_equal(opt, ref)


@pytest.mark.parametrize("seed", list(range(30)))
def test_column_model_matches_oracle_with_ks_layers(seed):
    panel, blocks, genomes, ks_index = _build_random_column_scenario(seed + 500, with_ks=True)
    opt = ColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=genomes,
        merge_rule="weighted",
        merge_fraction=0.15,
        peak_fraction=0.05,
        use_ks=True,
        ks_index=ks_index,
    )
    ref = _RefColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=genomes,
        merge_rule="weighted",
        merge_fraction=0.15,
        peak_fraction=0.05,
        use_ks=True,
        ks_index=ks_index,
    )
    _assert_column_models_equal(opt, ref)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"allow_copies": False, "copy_genomes": (), "merge_rule": "weighted", "use_ks": False},
        {"allow_copies": True, "copy_genomes": ("G0", "G1", "G2"), "merge_rule": "single_link", "use_ks": False},
        {"allow_copies": True, "copy_genomes": ("G0", "G1", "G2"), "merge_rule": "weighted", "use_ks": False, "pass_panel": False},
    ],
)
def test_column_model_matches_oracle_modes(kwargs):
    pass_panel = kwargs.pop("pass_panel", True)
    panel, blocks, _, _ = _build_random_column_scenario(77, with_ks=False)
    p_arg = panel if pass_panel else None
    opt = ColumnModel(blocks, p_arg, **kwargs)
    ref = _RefColumnModel(blocks, p_arg, **kwargs)
    _assert_column_models_equal(opt, ref)


def test_column_model_handles_noncontiguous_same_gene_on_same_side():
    """Guard against synthetic blocks where two genes share the same order on one side."""
    panel = Panel(
        [
            Gene("A", "a1", "c1", 1),
            Gene("A", "a2", "c2", 1),
            Gene("B", "b1", "c1", 1),
            Gene("B", "b2", "c1", 2),
            Gene("B", "b3", "c1", 3),
        ]
    )
    # Side 1 ordered by (order1, order2) yields [a1, a2, a1] (non-contiguous a1!)
    b1 = RawBlock(
        block_id="B_synthetic",
        genome1="A",
        genome2="B",
        chromosome1="c1",
        chromosome2="c1",
        direction="plus",
        anchors=[
            Anchor(("A", "a1"), ("B", "b1")),
            Anchor(("A", "a2"), ("B", "b2")),
            Anchor(("A", "a1"), ("B", "b3")),
        ],
    )
    opt = ColumnModel([b1], panel, allow_copies=True, copy_genomes=("A", "B"), use_ks=False)
    ref = _RefColumnModel([b1], panel, allow_copies=True, copy_genomes=("A", "B"), use_ks=False)
    _assert_column_models_equal(opt, ref)


@pytest.mark.parametrize("seed", list(range(15)))
def test_column_model_weak_peak_and_internal_max_tracking_matches_oracle(seed):
    """High-contrast block sizes (2 vs 50 anchors) stressing internal_max and weak_peak_bridge."""
    rng = random.Random(seed + 9000)
    genomes = ["G0", "G1", "G2", "G3"]
    genes = []
    for g in genomes:
        for ci in (0, 1):
            for order in range(1, 55):
                genes.append(Gene(g, f"{g}_c{ci}_{order}", f"c{ci}", order))
    panel = Panel(genes)
    blocks = []
    # Long high-weight blocks (n_anchors=50) establishing strong internal_max inside components
    for g1, g2 in [("G0", "G1"), ("G1", "G2"), ("G0", "G2")]:
        c1, c2 = rng.choice([0, 1]), rng.choice([0, 1])
        anchors = [(f"{g1}_c{c1}_{o}", f"{g2}_c{c2}_{o}") for o in range(1, 51)]
        blocks.append(make_block(panel, g1, g2, f"c{c1}", f"c{c2}", anchors))
    # Tiny weak-weight cross-copy / hub-star bridges (n_anchors=2) with ratio 2/50 = 0.04 < 0.05
    for bi in range(18):
        g1, g2 = rng.sample(genomes, 2)
        c1, c2 = rng.choice([0, 1]), rng.choice([0, 1])
        o1 = rng.randint(1, 48)
        o2 = rng.randint(1, 48)
        anchors = [(f"{g1}_c{c1}_{o1}", f"{g2}_c{c2}_{o2}"), (f"{g1}_c{c1}_{o1 + 1}", f"{g2}_c{c2}_{o2 + 1}")]
        blocks.append(make_block(panel, g1, g2, f"c{c1}", f"c{c2}", anchors, source=f"tiny{bi}", source_index=bi))

    opt = ColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=genomes,
        merge_rule="weighted",
        merge_fraction=0.15,
        peak_fraction=0.05,
        use_ks=False,
    )
    ref = _RefColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=genomes,
        merge_rule="weighted",
        merge_fraction=0.15,
        peak_fraction=0.05,
        use_ks=False,
    )
    _assert_column_models_equal(opt, ref)
    assert any(
        c["type"] == "weak_average_linkage" and c["reason"] == "weak_peak_bridge"
        for c in opt.conflicts
    )


# ---------------------------------------------------------------------------
# Reference (naive oracle) Layout + Survey matching pre-optimization semantics
# ---------------------------------------------------------------------------


class _RefLayout:
    def __init__(self, sequences):
        self.sequence = {}
        self.index = {}
        self.columns = {}
        self.loci_by = {}
        self.where = {}
        self.genomes = sorted({loc[0] for loc, placed in sequences.items() if placed})
        for locus in sorted(sequences):
            occs = []
            for col, gene, order in sequences[locus]:
                if occs and occs[-1].column == col:
                    last = occs[-1]
                    occs[-1] = Occurrence(col, last.genes + (gene,), last.start_order, order)
                else:
                    occs.append(Occurrence(col, (gene,), order, order))
            if not occs:
                continue
            self.sequence[locus] = occs
            self.columns[locus] = frozenset(o.column for o in occs)
            for col in sorted(self.columns[locus]):
                self.loci_by.setdefault((locus[0], col), []).append(locus)
            for pos, occ in enumerate(occs):
                self.index.setdefault((locus, occ.column), []).append(pos)
                self.where.setdefault((locus[0], occ.column), []).append((locus, pos))
        self.genome_columns = {
            g: frozenset(col for owner, col in self.where if owner == g)
            for g in self.genomes
        }
        self._dup_columns = {
            g: frozenset(col for (owner, col), poss in self.where.items() if owner == g and len(poss) >= 2)
            for g in self.genomes
        }
        self._dup_prefix = {}
        for locus, occs in self.sequence.items():
            dup_cols = self._dup_columns.get(locus[0], frozenset())
            prefix = [0] * (len(occs) + 1)
            acc = 0
            for idx, occ in enumerate(occs):
                if occ.column in dup_cols:
                    acc += 1
                prefix[idx + 1] = acc
            self._dup_prefix[locus] = prefix
        by_col = defaultdict(Counter)
        for occs in self.sequence.values():
            for p in range(1, len(occs) - 1):
                by_col[occs[p].column][frozenset((occs[p - 1].column, occs[p + 1].column))] += 1
        self._majority = {
            col: clusters
            for col, ctxs in by_col.items()
            if (clusters := frozenset(c for c, n in ctxs.items() if n >= 2))
        }
        self._defects = self._isolated_defects()

    def context(self, locus, position):
        seq = self.sequence[locus]
        return (
            seq[position - 1].column if position > 0 else None,
            seq[position + 1].column if position + 1 < len(seq) else None,
        )

    def is_odd_at(self, locus, position):
        before, after = self.context(locus, position)
        if before is None or after is None:
            return False
        clusters = self._majority.get(self.sequence[locus][position].column)
        ctx = frozenset((before, after))
        return bool(clusters) and all(ctx != e and not (ctx & e) for e in clusters)

    def _closely_between_elsewhere(self, locus, left_col, col, right_col, max_span=5):
        genome = locus[0]
        for other in self.genomes:
            if other == genome:
                continue
            for target in self.loci_by.get((other, col), []):
                if (target, left_col) not in self.index or (target, right_col) not in self.index:
                    continue
                col_pos = self.index[(target, col)]
                for lp in self.index[(target, left_col)]:
                    for rp in self.index[(target, right_col)]:
                        lo, hi = (lp, rp) if lp < rp else (rp, lp)
                        if hi - lo <= max_span and any(lo < m < hi for m in col_pos):
                            return True
        return False

    def _isolated_defects(self):
        recurrent_nbrs = {col: frozenset().union(*clusters) for col, clusters in self._majority.items()}
        defects = set()
        for locus, occs in self.sequence.items():
            for pos, occ in enumerate(occs):
                if pos == 0 or pos + 1 >= len(occs) or not self.is_odd_at(locus, pos):
                    continue
                left, right = occs[pos - 1], occs[pos + 1]
                if self.is_odd_at(locus, pos - 1) or self.is_odd_at(locus, pos + 1):
                    continue
                if occ.start_order - left.end_order != 1 or right.start_order - occ.end_order != 1:
                    continue
                ln = recurrent_nbrs.get(left.column, frozenset())
                rn = recurrent_nbrs.get(right.column, frozenset())
                if not ((right.column in ln and left.column in rn) or ((ln & rn) - {occ.column})):
                    continue
                if not self._closely_between_elsewhere(locus, left.column, occ.column, right.column):
                    defects.add((locus, pos))
        return frozenset(defects)

    def is_defect(self, locus, column):
        poss = self.index.get((locus, column), ())
        return bool(poss) and all((locus, p) in self._defects for p in poss)

    def duplicated_near(self, locus, position, window=3):
        prefix = self._dup_prefix[locus]
        lo = max(0, position - window + 1)
        hi = min(len(prefix) - 1, position + 1 + window)
        return prefix[hi] > prefix[lo]

    def preserved_at(self, locus, first, second, visible):
        vis = frozenset(visible)
        orig_pos = tuple(pos for pos, occ in enumerate(self.sequence[locus]) if occ.column in vis)
        seq = self.sequence[locus]
        for lp in self.index[(locus, first)]:
            for rp in self.index[(locus, second)]:
                lo, hi = (lp, rp) if lp < rp else (rp, lp)
                if bisect_left(orig_pos, hi) == bisect_left(orig_pos, lo + 1) and seq[rp].column in vis:
                    return True
        return False

    def between_at(self, locus, first, second, visible):
        vis = frozenset(visible)
        orig_pos = tuple(pos for pos, occ in enumerate(self.sequence[locus]) if occ.column in vis)
        seq = self.sequence[locus]
        found = defaultdict(set)
        for lp in self.index[(locus, first)]:
            for rp in self.index[(locus, second)]:
                lo, hi = (lp, rp) if lp <= rp else (rp, lp)
                for pos in range(bisect_left(orig_pos, lo + 1), bisect_left(orig_pos, hi)):
                    found[seq[orig_pos[pos]].column].add(self.context(locus, orig_pos[pos]))
        return found


def _ref_survey(layout: _RefLayout, locus, position) -> Survey:
    seq = layout.sequence[locus]
    genome = locus[0]
    left, right = seq[position].column, seq[position + 1].column
    if (locus, position) in layout._defects or (locus, position + 1) in layout._defects:
        return Survey(defect=True)
    visible = layout.genome_columns[genome]
    duplicated = layout.duplicated_near(locus, position)
    witnesses, refuters, candidates = [], [], []
    for other in layout.genomes:
        if other == genome:
            continue
        left_loci = layout.loci_by.get((other, left), [])
        right_loci = layout.loci_by.get((other, right), [])
        if not left_loci or not right_loci:
            continue
        shared = [t for t in left_loci if (t, right) in layout.index]
        kept = None
        for target in shared:
            if layout.preserved_at(target, left, right, visible):
                kept = target
                continue
            if layout.is_defect(target, left) or layout.is_defect(target, right):
                continue
            between = layout.between_at(target, left, right, visible)
            if duplicated and between:
                candidates.append((target, frozenset(between)))
            else:
                refuters.append(target)
        if shared:
            if kept is not None:
                witnesses.append(kept)
            continue
        first, second = left_loci[0], right_loci[0]
        if layout.duplicated_near(first, layout.index[(first, left)][0]) or layout.duplicated_near(
            second, layout.index[(second, right)][0]
        ):
            continue
        refuters.append((other, "*"))
    return Survey(tuple(witnesses), tuple(refuters), tuple(candidates))


def _random_layout_sequences(seed: int):
    rng = random.Random(seed)
    n_genomes = rng.randint(3, 6)
    n_cols = rng.randint(20, 45)
    base_order = list(range(n_cols))
    seqs = {}
    for gi in range(n_genomes):
        g = f"G{gi}"
        n_loci = rng.randint(1, 3)
        for li in range(n_loci):
            loc = (g, f"chr{li}")
            # Mix conserved runs, rearrangements, gaps > 16, duplicates, tandem repeats, defects
            cols = list(base_order)
            if rng.random() < 0.5:
                cols.reverse()
            # Slice + random drops to create gaps of varying sizes (including > 16)
            keep_prob = rng.uniform(0.45, 0.95)
            chosen = [c for c in cols if rng.random() < keep_prob]
            # Inject local swaps / inversions / isolated defects / duplicates
            for _ in range(rng.randint(0, 4)):
                if len(chosen) >= 4:
                    a, b = sorted(rng.sample(range(len(chosen)), 2))
                    chosen[a:b] = reversed(chosen[a:b])
            for _ in range(rng.randint(0, 3)):
                if chosen:
                    chosen.insert(rng.randrange(len(chosen)), rng.randrange(n_cols))
            placed = []
            order = 1
            for idx, col in enumerate(chosen):
                placed.append((col, (g, f"g_{li}_{idx}"), order))
                # Contiguous order (step=1) often to exercise _isolated_defects
                order += 1 if rng.random() < 0.8 else rng.randint(2, 4)
            seqs[loc] = placed
        if seed % 5 == 0:
            seqs[(g, "empty_chr")] = []
    return seqs, n_cols


@pytest.mark.parametrize("seed", list(range(40)))
def test_layout_and_survey_exhaustive_oracle_equivalence(seed):
    seqs, n_cols = _random_layout_sequences(seed)
    opt = Layout(seqs)
    ref = _RefLayout(seqs)

    assert opt.genomes == ref.genomes
    assert opt.sequence == ref.sequence
    assert opt.columns == ref.columns
    assert opt.genome_columns == ref.genome_columns
    assert opt._dup_columns == ref._dup_columns
    assert opt._dup_prefix == ref._dup_prefix
    assert opt._defects == ref._defects
    assert dict(opt.index.items()) == ref.index
    assert len(opt.index) == len(ref.index)

    for g in opt.genomes:
        for c in range(n_cols + 2):
            assert opt.loci_with(g, c) == ref.loci_by.get((g, c), [])

    rng = random.Random(seed + 777)
    for locus, occs in opt.sequence.items():
        for pos in range(len(occs)):
            assert opt.is_odd_at(locus, pos) == ref.is_odd_at(locus, pos)
            assert opt.is_defect_at(locus, pos) == ((locus, pos) in ref._defects)
            assert opt.duplicated_near(locus, pos) == ref.duplicated_near(locus, pos)
        for pos in range(len(occs) - 1):
            assert survey(opt, locus, pos) == _ref_survey(ref, locus, pos)

        # Exhaustively test preserved_at and between_at across gap sizes (incl. ==1, <=16, >16,
        # c1 == c2, and c2 not in visible)
        cols = sorted(opt.columns[locus])
        for c in cols:
            assert opt.is_defect(locus, c) == ref.is_defect(locus, c)
            assert (locus, c) in opt.index
            assert opt.index[(locus, c)] == ref.index[(locus, c)]
            assert opt.index.get((locus, c)) == ref.index.get((locus, c))
        assert (locus, n_cols + 99) not in opt.index
        assert opt.index.get((locus, n_cols + 99), "missing") == "missing"

        # Test multiple visibility masks (both set and frozenset)
        vis_masks = [
            frozenset(cols),
            set(c for c in cols if rng.random() < 0.35),
            frozenset(c for c in cols if c % 3 == 0),
        ]
        sample_cols = cols if len(cols) <= 12 else rng.sample(cols, 12)
        for vis in vis_masks:
            vis_fs = frozenset(vis)
            for c1 in sample_cols:
                for c2 in sample_cols:
                    assert opt.preserved_at(locus, c1, c2, vis) == ref.preserved_at(locus, c1, c2, vis)
                    ref_between = ref.between_at(locus, c1, c2, vis)
                    assert opt.between_at(locus, c1, c2, vis) == ref_between
                    assert opt._between_cols_at(locus, c1, c2, vis_fs) == frozenset(ref_between)


# ---------------------------------------------------------------------------
# IncrementalOrderCuts & build_backbone full matrix parity tests
# ---------------------------------------------------------------------------


def _build_backbone_stress_panel(seed: int):
    rng = random.Random(seed)
    genomes = ["Out1", "Out2", "A", "B", "C", "Poly"]
    n_cols = 42
    genes = []
    sequences = {}
    gene_col = {}
    col_members = defaultdict(lambda: defaultdict(set))
    col_seeds = defaultdict(set)

    for g in genomes:
        copies = 2 if g == "Poly" else 1
        for copy_i in range(copies):
            chrom = f"chr{copy_i + 1}"
            cols = list(range(n_cols))
            if g == "Out1":
                cols = cols[14:28][::-1] + cols[:14] + cols[28:]
            elif g == "Out2":
                cols = cols[:10] + cols[25:] + cols[10:25]
            elif g == "B":
                cols = cols[:18] + cols[18:30][::-1] + cols[30:]
            elif g == "Poly" and copy_i == 1:
                # Fractionated second subgenome with local defect and rearrangement
                cols = [c for c in cols if c % 5 != 0]
                cols = cols[:12] + cols[12:24][::-1] + cols[24:]
            # Drop a few random genes and inject short minority noise runs
            cols = [c for c in cols if rng.random() > 0.08]
            if len(cols) > 10:
                cols.insert(5, rng.randrange(n_cols))
            placed = []
            for order, col in enumerate(cols, start=1):
                gid = f"{g}_{chrom}_g{order}"
                gk = (g, gid)
                genes.append(Gene(g, gid, chrom, order))
                placed.append((col, gk, order))
                gene_col[gk] = col
                col_members[col][g].add(gk)
                col_seeds[col].add(gk)
            sequences[(g, chrom)] = placed

    panel = Panel(genes)
    # Build pairwise blocks from shared consecutive runs
    blocks = []
    for i, g1 in enumerate(genomes):
        for g2 in genomes[i + 1 :]:
            loc1 = (g1, "chr1")
            loc2 = (g2, "chr1")
            m2 = {}
            for col, gk, _ in sequences[loc2]:
                m2.setdefault(col, gk)
            anchors = [(gk1[1], m2[col][1]) for col, gk1, _ in sequences[loc1] if col in m2]
            if len(anchors) >= 4:
                blocks.append(make_block(panel, g1, g2, "chr1", "chr1", anchors))

    # Construct minimal ColumnModel with exact columns matching sequences
    model = ColumnModel([], panel, allow_copies=True, copy_genomes=genomes, use_ks=False)
    model.columns = {
        c: Column(c, frozenset(col_seeds[c]), {gn: set(ms) for gn, ms in col_members[c].items()})
        for c in sorted(col_seeds)
    }
    model.gene_column = dict(gene_col)
    model.member_source = {g: "block" for g in gene_col}

    newick = "((Out1:0.2,Out2:0.2):0.3,((A:0.1,B:0.1):0.1,(C:0.1,Poly:0.1):0.1):0.2);"
    tree = SpeciesTree.from_newick(newick, genomes)
    return panel, model, blocks, sequences, tree


@pytest.mark.parametrize("tree_weighting", ["off", "root_clade", "pd"])
@pytest.mark.parametrize("isolate_outgroups", [False, True])
@pytest.mark.parametrize("min_refuters", [1, 2])
def test_build_backbone_incremental_vs_full_matrix(tree_weighting, isolate_outgroups, min_refuters):
    panel, model, blocks, sequences, tree = _build_backbone_stress_panel(seed=42)
    stree = None if tree_weighting == "off" else tree
    isolated = frozenset({"Out1", "Out2"}) if isolate_outgroups else frozenset()

    bb_full = build_backbone(
        panel,
        model,
        blocks,
        sequences,
        min_segment_columns=6,
        min_block_anchors=4,
        atom_gap=6,
        min_refuters=min_refuters,
        max_rounds=50,
        species_tree=stree,
        tree_weighting=tree_weighting if stree is not None else "root_clade",
        isolated_outgroups=isolated,
        use_incremental=False,
    )
    bb_inc = build_backbone(
        panel,
        model,
        blocks,
        sequences,
        min_segment_columns=6,
        min_block_anchors=4,
        atom_gap=6,
        min_refuters=min_refuters,
        max_rounds=50,
        species_tree=stree,
        tree_weighting=tree_weighting if stree is not None else "root_clade",
        isolated_outgroups=isolated,
        use_incremental=True,
    )
    assert bb_inc.families == bb_full.families
    assert bb_inc.masked == bb_full.masked
    assert bb_inc.forced == bb_full.forced
    assert bb_inc.rounds == bb_full.rounds
    assert bb_inc.converged == bb_full.converged
    assert bb_inc.refinement == bb_full.refinement
    assert bb_inc.order.cuts == bb_full.order.cuts
    assert bb_inc.order.unknown == bb_full.order.unknown
    assert bb_inc.order.continuations == bb_full.order.continuations
    assert bb_inc.order.junctions == bb_full.order.junctions
    assert dict(bb_inc.order.support) == dict(bb_full.order.support)
    assert bb_inc.order.support_genomes == bb_full.order.support_genomes
    assert bb_inc.order.clade_support == bb_full.order.clade_support
    assert bb_inc.order.pd_support == bb_full.order.pd_support
    assert bb_inc.order.clade_specific == bb_full.order.clade_specific


def test_incremental_evaluate_include_audit_false_matches_order_cuts():
    """Verify include_audit=False fast path matches full order_cuts across every round."""
    panel, model, blocks, sequences, tree = _build_backbone_stress_panel(seed=101)
    isolated = frozenset({"Out1"})
    inc = IncrementalOrderCuts(
        panel,
        model,
        blocks,
        min_block_anchors=4,
        atom_gap=6,
        min_refuters=1,
        species_tree=tree,
        tree_weighting="pd",
        isolated_outgroups=isolated,
    )
    cur_seqs = {loc: list(pl) for loc, pl in sequences.items()}
    masked = set()
    rng = random.Random(202)
    for step in range(5):
        if step == 0:
            dl = dc = None
        else:
            # Randomly demote 15 genes across loci (including all genes on one locus in step 4)
            dl_set, dc_set = set(), set()
            all_items = [(loc, it) for loc, pl in cur_seqs.items() for it in pl]
            for loc, (col, gk, _) in rng.sample(all_items, min(15, len(all_items))):
                masked.add(gk)
                dl_set.add(loc)
                dc_set.add(col)
            if step == 4 and ("Out2", "chr1") in cur_seqs:
                for col, gk, _ in cur_seqs[("Out2", "chr1")]:
                    masked.add(gk)
                    dc_set.add(col)
                dl_set.add(("Out2", "chr1"))
            for loc in dl_set:
                cur_seqs[loc] = [it for it in cur_seqs[loc] if it[1] not in masked]
            dl, dc = frozenset(dl_set), frozenset(dc_set)

        res_inc = inc.evaluate(cur_seqs, frozenset(masked), dirty_loci=dl, dirty_columns=dc, include_audit=False)
        res_full = order_cuts(
            panel,
            model,
            blocks,
            cur_seqs,
            min_block_anchors=4,
            atom_gap=6,
            min_refuters=1,
            masked=frozenset(masked),
            species_tree=tree,
            tree_weighting="pd",
            isolated_outgroups=isolated,
        )
        assert res_inc.cuts == res_full.cuts
        assert dict(res_inc.support) == dict(res_full.support)
        assert res_inc.pd_support == res_full.pd_support
        assert res_inc.clade_specific == res_full.clade_specific
        assert len(res_inc.support) == len(res_full.support)
        for k, v in res_full.support.items():
            assert res_inc.support[k] == v


def test_runs_cut_tuples_matches_frozenset_cuts():
    occs = [
        Occurrence(c, (("G", f"g{i}"),), i * 10 + 1, i * 10 + 2)
        for i, c in enumerate([1, 2, 3, 2, 4, 5, 1])
    ]
    cuts = {frozenset((2, 3)), frozenset((5, 1))}
    forced = {22, 45}
    direct = _runs(occs, cuts, forced)
    pre = _runs(occs, cuts, forced, cut_tuples={(2, 3), (1, 5)})
    assert direct == pre


def test_phase_copy_slots_complementary_fractionation_tiebreak():
    """Indexed ref_triples_by_ends picks exact same lexicographically smallest mid_atom."""
    genes = []
    for g in ("Ref1", "Ref2", "Poly"):
        for ci in (1, 2):
            for o in range(1, 100):
                genes.append(Gene(g, f"{g}_{ci}_{o}", f"c{ci}", o))
    panel = Panel(genes)
    model = ColumnModel([], panel, allow_copies=True, copy_genomes=("Ref1", "Ref2", "Poly"), use_ks=False)

    def make_inst(atom_id, iid, g, chrom, s, e):
        return AtomInstance(
            instance_id=iid,
            atom_id=atom_id,
            genome=g,
            chromosome=chrom,
            start_order=s,
            end_order=e,
            columns=(1, 2),
            genes=((g, f"{g}_{chrom[-1]}_{s}"), (g, f"{g}_{chrom[-1]}_{e}")),
            orientation="+",
            copy_status="single" if g != "Poly" else "ambiguous",
        )

    # Ref1 has (A -> M_b -> C); Ref2 has (A -> M_a -> C); Poly c1 has A..gap..C, Poly c2 has M_a and M_b
    fA = AtomFamily("S_A", frozenset(), (), [
        make_inst("S_A", "r1A", "Ref1", "c1", 1, 2),
        make_inst("S_A", "r2A", "Ref2", "c1", 1, 2),
        make_inst("S_A", "p1A", "Poly", "c1", 1, 2),
        make_inst("S_A", "p2A", "Poly", "c2", 1, 2),
    ])
    fMa = AtomFamily("S_Ma", frozenset(), (), [
        make_inst("S_Ma", "r2Ma", "Ref2", "c1", 5, 6),
        make_inst("S_Ma", "p2Ma", "Poly", "c2", 5, 6),
        make_inst("S_Ma", "p2Ma2", "Poly", "c2", 70, 71),
    ])
    fMb = AtomFamily("S_Mb", frozenset(), (), [
        make_inst("S_Mb", "r1Mb", "Ref1", "c1", 5, 6),
        make_inst("S_Mb", "p2Mb", "Poly", "c2", 15, 16),
        make_inst("S_Mb", "p2Mb2", "Poly", "c2", 80, 81),
    ])
    fC = AtomFamily("S_C", frozenset(), (), [
        make_inst("S_C", "r1C", "Ref1", "c1", 10, 11),
        make_inst("S_C", "r2C", "Ref2", "c1", 10, 11),
        make_inst("S_C", "p1C", "Poly", "c1", 18, 19),  # gap=15 <= 3*8=24 (> 8)
        make_inst("S_C", "p2C", "Poly", "c2", 25, 26),
    ])
    res = phase_copy_slots(
        panel,
        model,
        [],
        [fA, fMa, fMb, fC],
        allowed_by_locus={("Poly", "c1"): 8, ("Poly", "c2"): 8},
        min_block_anchors=2,
    )
    assert res["edges_by_evidence"].get("complementary_fractionation") == 1
    assert res["phased_instances"] >= 2


def test_compact_conflict_list_and_json_array_stream_byte_exact(tmp_path):
    """Chunked zlib conflict store + streaming JSON array writer match json.dumps byte-for-byte."""
    import json
    from pancake.multigenome.pipeline import _write_json_array_stream
    from pancake.multigenome.profile import _CompactConflictList

    # Empty array
    empty_path = tmp_path / "empty.json"
    d_empty, n_empty = _write_json_array_stream(empty_path, [])
    assert empty_path.read_text(encoding="utf-8") == "[]\n"
    assert n_empty == 3

    # Multi-chunk conflict list with nested dicts, lists, floats, newlines, unicode
    sink = _CompactConflictList(chunk_size=7)
    expected = []
    for i in range(25):
        rec = {
            "type": "weak_average_linkage" if i % 2 == 0 else "nonunique_column_bridge",
            "index": i,
            "nested": {"b": [1, 2, {"x": None, "flag": i % 3 == 0}], "a": f"line1\nline2_{i}_中"},
            "empty_list": [],
            "empty_dict": {},
            "float_val": round(i / 7.0, 6),
        }
        sink.append(rec)
        expected.append(rec)
    sink.flush()
    assert len(sink) == 25
    assert sink.type_counts() == {"nonunique_column_bridge": 12, "weak_average_linkage": 13}
    assert list(sink.iter_dicts()) == expected

    out_path = tmp_path / "conflicts.json"
    digest, nbytes = _write_json_array_stream(out_path, sink.iter_dicts())
    rendered = out_path.read_text(encoding="utf-8")
    reference = json.dumps(expected, indent=2, sort_keys=True) + "\n"
    assert rendered == reference
    assert nbytes == len(reference.encode("utf-8"))
    import hashlib
    assert digest == hashlib.sha256(reference.encode("utf-8")).hexdigest()


def test_column_model_compact_conflicts_matches_plain():
    panel, blocks, genomes, _ = _build_random_column_scenario(12, with_ks=False)
    plain = ColumnModel(blocks, panel, allow_copies=True, copy_genomes=genomes, use_ks=False, compact_conflicts=False)
    compact = ColumnModel(blocks, panel, allow_copies=True, copy_genomes=genomes, use_ks=False, compact_conflicts=True)
    assert compact.gene_column == plain.gene_column
    assert compact.audit == plain.audit
    assert compact._compact_conflicts is not None
    assert list(compact._compact_conflicts.iter_dicts()) == plain.conflicts


@pytest.mark.parametrize("seed", list(range(30)))
def test_layout_apply_dirty_multi_round_matches_fresh_layout(seed):
    """Stress-test incremental Layout.apply_dirty against fresh Layout across 8 demotion rounds."""
    seqs, n_cols = _random_layout_sequences(seed + 200)
    cur_seqs = {loc: list(pl) for loc, pl in seqs.items()}
    inc = Layout(cur_seqs)
    rng = random.Random(seed + 3000)

    for rnd in range(8):
        non_empty = [loc for loc, pl in cur_seqs.items() if pl]
        if not non_empty:
            break
        dirty: set[tuple[str, str]] = set()
        # Occasionally wipe an entire locus or genome to exercise deletion paths
        if rnd == 5 and len(non_empty) > 2:
            victim = rng.choice(non_empty)
            cur_seqs[victim] = []
            dirty.add(victim)
        else:
            n_pick = rng.randint(1, min(3, len(non_empty)))
            for loc in rng.sample(non_empty, n_pick):
                pl = cur_seqs[loc]
                n_drop = rng.randint(1, min(4, len(pl)))
                drop_idx = set(rng.sample(range(len(pl)), n_drop))
                cur_seqs[loc] = [it for i, it in enumerate(pl) if i not in drop_idx]
                dirty.add(loc)

        inc.apply_dirty(cur_seqs, frozenset(dirty))
        fresh = Layout(cur_seqs)

        assert inc.genomes == fresh.genomes
        assert inc.sequence == fresh.sequence
        assert inc.columns == fresh.columns
        assert inc.genome_columns == fresh.genome_columns
        assert inc._dup_columns == fresh._dup_columns
        assert inc._dup_prefix == fresh._dup_prefix
        assert inc._majority_nbrs == fresh._majority_nbrs
        assert inc._defects == fresh._defects
        assert inc._defects_by_locus == fresh._defects_by_locus
        assert dict(inc.index.items()) == dict(fresh.index.items())
        for g in fresh.genomes:
            for c in range(n_cols + 1):
                assert inc.loci_with(g, c) == fresh.loci_with(g, c)


@pytest.mark.parametrize("seed", list(range(20)))
@pytest.mark.parametrize("isolate", [False, True])
def test_incremental_order_cuts_reverse_index_multi_round_matches_full(seed, isolate):
    """Verify reverse-indexed IncrementalOrderCuts matches order_cuts on EVERY junction & round."""
    panel, model, blocks, sequences, _ = _build_backbone_stress_panel(seed + 700)
    isolated = frozenset({"Out1", "Out2"}) if isolate else frozenset()
    inc = IncrementalOrderCuts(
        panel,
        model,
        blocks,
        min_block_anchors=4,
        atom_gap=6,
        min_refuters=1,
        species_tree=None,
        tree_weighting="off",
        isolated_outgroups=isolated,
    )
    cur_seqs = {loc: list(pl) for loc, pl in sequences.items()}
    masked: set[tuple[str, str]] = set()
    rng = random.Random(seed + 4000)

    for rnd in range(7):
        if rnd == 0:
            dl = dc = None
        else:
            all_items = [(loc, it) for loc, pl in cur_seqs.items() for it in pl]
            if not all_items:
                break
            dl_set, dc_set = set(), set()
            if rnd == 4 and ("Out2", "chr1") in cur_seqs and cur_seqs[("Out2", "chr1")]:
                # Wipe an entire genome mid-session
                for col, gk, _ in cur_seqs[("Out2", "chr1")]:
                    masked.add(gk)
                    dc_set.add(col)
                dl_set.add(("Out2", "chr1"))
            else:
                for loc, (col, gk, _) in rng.sample(all_items, min(12, len(all_items))):
                    masked.add(gk)
                    dl_set.add(loc)
                    dc_set.add(col)
            for loc in dl_set:
                cur_seqs[loc] = [it for it in cur_seqs[loc] if it[1] not in masked]
            dl, dc = frozenset(dl_set), frozenset(dc_set)

        res_inc = inc.evaluate(cur_seqs, frozenset(masked), dirty_loci=dl, dirty_columns=dc, include_audit=False)
        res_full = order_cuts(
            panel,
            model,
            blocks,
            cur_seqs,
            min_block_anchors=4,
            atom_gap=6,
            min_refuters=1,
            masked=frozenset(masked),
            species_tree=None,
            tree_weighting="off",
            isolated_outgroups=isolated,
        )
        assert res_inc.cuts == res_full.cuts
        assert dict(res_inc.support) == dict(res_full.support)
        fresh_layout = Layout(cur_seqs)
        for loc, occs in fresh_layout.sequence.items():
            for pos in range(len(occs) - 1):
                assert inc._last_surveyed[(loc, pos)] == survey(fresh_layout, loc, pos)

    # Verify finalize_audit exact match at the end of the session
    final_inc = inc.finalize_audit(inc._layout, frozenset(masked))
    final_full = order_cuts(
        panel,
        model,
        blocks,
        cur_seqs,
        min_block_anchors=4,
        atom_gap=6,
        min_refuters=1,
        masked=frozenset(masked),
        species_tree=None,
        tree_weighting="off",
        isolated_outgroups=isolated,
    )
    assert final_inc.cuts == final_full.cuts
    assert final_inc.unknown == final_full.unknown
    assert final_inc.continuations == final_full.continuations
    assert final_inc.junctions == final_full.junctions
    assert final_inc.local_continuations == final_full.local_continuations
    assert dict(final_inc.support) == dict(final_full.support)


@pytest.mark.parametrize("seed", range(15))
def test_preserved_or_blockers_matches_preserved_at_and_gap_thresholds(seed: int):
    """_preserved_or_blockers must agree with preserved_at across short and >64 gaps."""
    rng = random.Random(9000 + seed)
    # Build a long chromosome (>100 occurrences) with duplicates and sparse visibility
    cols_pool = list(range(1, 140))
    seq_a = []
    order = 1
    for i in range(110):
        col = rng.choice(cols_pool[:95])
        seq_a.append((col, ("A", f"g{i}"), order))
        order += 1
    visible_cols = frozenset(rng.sample(cols_pool, k=rng.randint(15, 70)))
    seq_b = [(c, ("B", f"b{i}"), i + 1) for i, c in enumerate(sorted(visible_cols))]
    layout = Layout({("A", "chr1"): seq_a, ("B", "chr1"): seq_b})
    vis = layout.genome_columns["B"]
    present = sorted(layout.columns[("A", "chr1")] & vis)
    for _ in range(80):
        if len(present) < 2:
            break
        first, second = rng.sample(present, 2)
        expected_pres = layout.preserved_at(("A", "chr1"), first, second, vis)
        blockers = layout._preserved_or_blockers(("A", "chr1"), first, second, vis)
        if expected_pres:
            assert blockers is None
        else:
            assert blockers is not None and len(blockers) >= 1
            between = layout._between_cols_at(("A", "chr1"), first, second, vis)
            for b in blockers:
                assert b in vis
                assert b in between


@pytest.mark.parametrize("seed", range(15))
def test_pair_survey_cache_matches_uncached_survey(seed: int):
    """Cached _survey_with_deps(..., pair_cache) must match uncached survey bit-for-bit."""
    from pancake.multigenome.junctions import _survey_with_deps

    seqs, _ = _random_layout_sequences(seed + 500)
    layout = Layout(seqs)
    pair_cache: dict = {}
    for locus, occs in layout.sequence.items():
        for pos in range(len(occs) - 1):
            cached = _survey_with_deps(layout, locus, pos, pair_cache)
            direct = _survey_with_deps(layout, locus, pos, None)
            assert cached == direct


def test_oriented_chain_fast_paths_match_reference():
    """oriented_chain monotone fast paths must match pure _chain on all edge cases."""
    from pancake.multigenome.backbone import _chain, oriented_chain

    def ref(vals: list[int]) -> tuple[str, list[int]]:
        inc, dec = _chain(vals), _chain([-v for v in vals])
        if len(inc) > len(dec):
            return "+", inc
        if len(dec) > len(inc):
            return "-", dec
        conc = sum(1 for i in range(len(vals)) for j in range(i + 1, len(vals)) if vals[j] > vals[i])
        disc = sum(1 for i in range(len(vals)) for j in range(i + 1, len(vals)) if vals[j] < vals[i])
        if conc > disc:
            return "+", inc
        if disc > conc:
            return "-", dec
        return "ambiguous", inc

    cases = [
        [],
        [0],
        [42],
        [1, 2],
        [2, 1],
        [5, 5],
        [1, 2, 3, 4, 5],
        [5, 4, 3, 2, 1],
        [1, 2, 2, 3],
        [3, 2, 2, 1],
        [1, 3, 2, 4, 5],
        [5, 3, 4, 2, 1],
    ]
    rng = random.Random(2026)
    for _ in range(200):
        n = rng.randint(0, 15)
        cases.append([rng.randint(-5, 10) for _ in range(n)])
    for vals in cases:
        assert oriented_chain(vals) == ref(vals)


def test_gzip_outputs_byte_exact_deterministic_and_downstream_compatible(tmp_path):
    """gzip_outputs=True must produce deterministic .gz files that decompress byte-identically
    to plain outputs and work transparently with build_atlas and ancestral bridges."""
    import gzip
    import hashlib
    import itertools
    import json

    from pancake.ancestral.contiguous import reconstruct_contiguous_karyotypes
    from pancake.ancestral.multigenome_bridge import reconstruct_multigenome_karyotypes
    from pancake.multigenome.adjacency_export import write_adjacency_export
    from pancake.multigenome.pipeline import run_multigenome
    from pancake.report.atlas import build_atlas

    def run_once(out_dir, *, gz: bool):
        p, _m, blks, _s, tr = _build_backbone_stress_panel(seed=7)
        prs = list(itertools.combinations_with_replacement(sorted(p.genomes), 2))
        res = run_multigenome(
            panel=p,
            blocks=blks,
            provided_pairs=prs,
            min_block_anchors=4,
            min_block_density=0.0,
            block_filter="density",
            require_self=True,
            allow_copies=True,
            copy_genomes=sorted(p.genomes),
            tree_newick=tr.newick,
            tree_weighting="off",
            use_ks=False,
            cut_rule="backbone",
            min_segment_columns=4,
            max_rounds=0,
            release_block_anchors=True,
            outdir=out_dir,
            gzip_outputs=gz,
        )
        write_adjacency_export(
            res.export_adjacency(channel="plain"),
            out_dir / "adjacency_plain",
            gzip_outputs=gz,
        )
        return res

    plain_dir = tmp_path / "plain"
    gz_dir1 = tmp_path / "gz1"
    gz_dir2 = tmp_path / "gz2"

    run_once(plain_dir, gz=False)
    run_once(gz_dir1, gz=True)
    run_once(gz_dir2, gz=True)

    # 1. run_manifest.json stays plain JSON and run_id is invariant to gzip_outputs
    m_plain = json.loads((plain_dir / "run_manifest.json").read_text(encoding="utf-8"))
    m_gz1 = json.loads((gz_dir1 / "run_manifest.json").read_text(encoding="utf-8"))
    assert m_gz1["run_id"] == m_plain["run_id"]
    assert not (gz_dir1 / "run_manifest.json.gz").exists()

    # 2. Every output entry in gzipped manifest ends in .gz and matches on-disk sha256 & bytes
    for entry in m_gz1["outputs"]:
        p = gz_dir1 / entry["path"]
        assert p.name.endswith(".gz")
        assert p.is_file()
        raw = p.read_bytes()
        assert len(raw) == entry["bytes"]
        assert hashlib.sha256(raw).hexdigest() == entry["sha256"]

    # 3. Decompressed bytes of every .gz file match plain outputs 100% byte-for-byte,
    #    and two independent gzip runs are byte-for-byte identical (mtime=0 determinism)
    plain_files = sorted(
        p.relative_to(plain_dir)
        for p in plain_dir.rglob("*")
        if p.is_file() and p.name != "run_manifest.json"
    )
    assert len(plain_files) >= 12
    for rel in plain_files:
        gz_rel = rel.with_name(rel.name + ".gz")
        assert not (gz_dir1 / rel).exists(), f"unexpected uncompressed file {rel}"
        raw1 = (gz_dir1 / gz_rel).read_bytes()
        raw2 = (gz_dir2 / gz_rel).read_bytes()
        assert raw1 == raw2, f"non-deterministic gzip output for {gz_rel}"
        assert gzip.decompress(raw1) == (plain_dir / rel).read_bytes()

    # 4. Downstream consumers read gzipped runs transparently with identical results
    atlas_plain = build_atlas(plain_dir)
    atlas_gz = build_atlas(gz_dir1)
    assert {k: v for k, v in atlas_gz.summary.items() if k != "dataset"} == {
        k: v for k, v in atlas_plain.summary.items() if k != "dataset"
    }

    contig_plain = reconstruct_contiguous_karyotypes(plain_dir)
    contig_gz = reconstruct_contiguous_karyotypes(gz_dir1)
    assert contig_gz.run_id == contig_plain.run_id
    assert contig_gz.msus == contig_plain.msus
    assert contig_gz.nodes == contig_plain.nodes
    assert contig_gz.branches == contig_plain.branches

    msu_plain = reconstruct_multigenome_karyotypes(plain_dir, skeleton="hierarchical")
    msu_gz = reconstruct_multigenome_karyotypes(gz_dir1, skeleton="hierarchical")
    assert msu_gz.run_id == msu_plain.run_id
    assert msu_gz.msus == msu_plain.msus
    assert msu_gz.nodes == msu_plain.nodes
    assert msu_gz.branches == msu_plain.branches
