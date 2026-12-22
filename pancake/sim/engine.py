#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Karyotype evolution engine.

The event model follows the published karyotype-evolution literature
behind WGDI's karyotype analysis (reciprocal translocation RTA,
end-to-end joining EEJ, nested chromosome fusion NCF, inversions and
WGD; see the WGDI ``Karyotype_Evolution`` documentation and the NCF
review in The Plant Cell, doi:10.1093/plcell/koac116), extended with an
explicit ``fission`` event. Benchmark-design devices are PANCAKE's own:

* phase-split event budgets — a WGD branch is split into pre/post
  phases with per-phase probabilities, so events can be budgeted on
  both sides of a WGD;
* sister-fusion deduplication — the two root children avoid reusing the
  same fusion pair, keeping benchmark fusions lineage-diagnostic;
* an isolated outgroup branch — the outgroup is an ordinary lineage
  diverged from the ingroup root by running the same event machinery
  for ``outgroup_event_rounds`` phases.

Structural markers (centromere ``CEN``, interstitial-telomere scar
``ITS``) travel inside the chromosome lists — breakpoints are chosen in
gene space and cut between genes, markers staying with the left
fragment of their gap. All randomness flows through one
``random.Random`` handed to the engine, so a seed fully determines a
scenario. Event positions in the log are gene-space coordinates (gene
index within the chromosome *before* the event), stable for evaluation.

The event vocabulary is deliberately shared with
``SunPengChuan/karyotype-phylogenomics-simulator`` so its reconstructor
can serve as an external oracle on simulated data; that repository is
never vendored or imported here (``references/`` is untracked), and
only text-format interop adapters are provided.
"""

from __future__ import annotations

import copy
import itertools
import random
import string
from dataclasses import dataclass, field

from .model import (
    CEN,
    ITS,
    Item,
    Karyotype,
    gene_names,
    is_gene,
    reverse_segment,
)
from .tree import TreeNode


def chr_labels(n: int) -> list[str]:
    base = list(string.ascii_uppercase)
    if n <= 26:
        return base[:n]
    return base + [a + b for a in base for b in base][: n - 26]


@dataclass
class EvolutionConfig:
    num_species: int = 9
    num_ancestor_chromosomes: int = 13
    min_genes_per_chr: int = 100
    max_genes_per_chr: int = 1000
    inversion_prob: float = 0.8
    rct_prob: float = 0.4
    ncf_prob: float = 0.2
    eej_prob: float = 0.3
    fission_prob: float = 0.1
    fission_min_genes: int = 8
    its_prob: float = 0.5
    wgd_probability: float = 0.05
    force_wgd_nodes: list[str] = field(default_factory=list)
    enable_pre_wgd_nodes: bool = True
    wgd_pre_event_fraction: float = 0.5
    avoid_duplicate_root_fusions: bool = True
    rct_pairing_mode: str = "random"  # "random" | "tailswap_only" | "alt_only"
    eej_end_mode: str = "random"  # "random" | "HH" | "HT" | "TH" | "TT"
    centromere: bool = True
    outgroup: bool = True
    outgroup_event_rounds: int = 6

    def rearrangement_plan(self) -> dict[str, float]:
        return dict(
            inversion_prob=self.inversion_prob,
            rct_prob=self.rct_prob,
            ncf_prob=self.ncf_prob,
            eej_prob=self.eej_prob,
            fission_prob=self.fission_prob,
        )


@dataclass
class Event:
    node: str
    etype: str
    chromosomes: list[str]
    position: str
    details: str


class EvolutionEngine:
    """Apply karyotype evolution along a tree, logging every event."""

    def __init__(self, config: EvolutionConfig, rng: random.Random):
        self.cfg = config
        self.rng = rng
        self.events: list[Event] = []
        self.node_karyotypes: dict[str, Karyotype] = {}
        self.wgd_nodes: set[str] = set()
        self.used_root_child_fusion_pairs: set[frozenset[str]] = set()
        self.used_root_child_rct_pairs: set[frozenset[str]] = set()

    # ------------------------------------------------------------- root
    def init_root(self) -> Karyotype:
        """Protochromosomes ``A``.. with genes ``<family><index>`` and one
        centromere marker at a random interior gene gap."""
        cfg = self.cfg
        rng = self.rng
        root: Karyotype = {}
        for family in chr_labels(cfg.num_ancestor_chromosomes):
            n_genes = rng.randint(cfg.min_genes_per_chr, cfg.max_genes_per_chr)
            items: list[Item] = [(f"{family}{i + 1}", "+") for i in range(n_genes)]
            if cfg.centromere and n_genes >= 2:
                cut = rng.randint(1, n_genes - 1)
                items.insert(cut, CEN)
            root[family] = items
        return root

    # ---------------------------------------------------------- evolution
    def apply_evolution(
        self,
        tree: TreeNode,
        root_karyo: Karyotype,
        wgd_targets: set[str] | None = None,
        event_plan: dict[str, dict[str, float]] | None = None,
    ) -> None:
        wgd_targets = set(wgd_targets or [])
        event_plan = event_plan or {}
        suffix = "_preWGD"
        for node in tree.traverse("preorder"):
            if node.is_root():
                self.node_karyotypes[node.name] = copy.deepcopy(root_karyo)
                continue
            curr = copy.deepcopy(self.node_karyotypes[node.parent.name])
            is_root_child = node.parent is not None and node.parent.is_root()

            if node.name.endswith(suffix) and node.children and node.children[0].name in wgd_targets:
                self._log(node.name, "PreWGD", list(curr.keys()), "Before WGD",
                          f"Split to {node.children[0].name}")

            if node.name in wgd_targets and not (
                node.parent is not None and node.parent.name == f"{node.name}{suffix}"
            ):
                pre_name = f"{node.name}{suffix}"
                self._log(pre_name, "PreWGD", list(curr.keys()), "Before WGD",
                          f"Split from {node.parent.name}->{node.name}")
                self._apply_plan(curr, pre_name, event_plan.get(pre_name, {}),
                                 is_root_child=is_root_child)
                self.node_karyotypes[pre_name] = copy.deepcopy(curr)

            if node.name in wgd_targets:
                curr = self._apply_wgd(curr, node.name)
                self.wgd_nodes.add(node.name)

            self._apply_plan(curr, node.name, event_plan.get(node.name, {}),
                             is_root_child=is_root_child)
            self.node_karyotypes[node.name] = curr

    # ------------------------------------------------------- event plan
    def choose_wgd_targets(self, tree: TreeNode) -> set[str]:
        rng = self.rng
        targets: set[str] = set()
        forced = set(self.cfg.force_wgd_nodes)
        for node in tree.traverse("preorder"):
            if node.is_root():
                continue
            if node.name in forced:
                targets.add(node.name)
                continue
            if rng.random() < self.cfg.wgd_probability:
                targets.add(node.name)
        return targets

    def insert_pre_wgd_nodes(self, tree: TreeNode, wgd_targets: set[str]) -> TreeNode:
        existing = {n.name for n in tree.traverse("preorder")}
        for name in sorted(wgd_targets):
            matches = [n for n in tree.traverse("preorder") if n.name == name]
            if not matches:
                continue
            node = matches[0]
            if node.is_root() or node.parent is None:
                continue
            parent = node.parent
            mid_name = f"{name}_preWGD"
            if mid_name in existing:
                continue
            dist = node.dist
            node.detach()
            mid = parent.add_child(TreeNode(name=mid_name, dist=dist))
            mid.add_child(node)
            existing.add(mid_name)
        return tree

    def build_event_plan(
        self, tree: TreeNode, wgd_targets: set[str]
    ) -> dict[str, dict[str, float]]:
        base = self.cfg.rearrangement_plan()
        pre_frac = self.cfg.wgd_pre_event_fraction

        def split(prob: float) -> tuple[float, float]:
            pre = 1.0 - (1.0 - prob) ** pre_frac
            post = 1.0 - (1.0 - prob) ** (1.0 - pre_frac)
            return pre, post

        plan: dict[str, dict[str, float]] = {}
        for node in tree.traverse("preorder"):
            if node.is_root():
                continue
            plan.setdefault(node.name, dict(base))
        for target in sorted(wgd_targets):
            pre_plan, post_plan = dict(base), dict(base)
            for key in ("rct_prob", "ncf_prob", "eej_prob", "fission_prob"):
                pre_plan[key], post_plan[key] = split(base[key])
            plan[target] = post_plan
            plan[f"{target}_preWGD"] = pre_plan
        return plan

    # ------------------------------------------------------------ events
    def _log(self, node: str, etype: str, chrs: list[str], pos: str, ctx: str) -> None:
        self.events.append(Event(node, etype, list(chrs), pos, ctx))

    def _apply_wgd(self, karyo: Karyotype, node: str) -> Karyotype:
        new_k: Karyotype = {}
        for cid, items in karyo.items():
            new_k[f"{cid}_1"] = copy.deepcopy(items)
            new_k[f"{cid}_2"] = copy.deepcopy(items)
        self._log(node, "WGD", list(karyo.keys()), "Doubled",
                  f"{len(karyo)}->{len(new_k)} chromosomes")
        return new_k

    def _apply_inversion(self, karyo: Karyotype, node: str) -> None:
        if not karyo:
            return
        cid = self.rng.choice(sorted(karyo.keys()))
        n_genes = len(gene_names(karyo[cid]))
        if n_genes < 2:
            return
        p1, p2 = sorted(self.rng.sample(range(n_genes + 1), 2))
        if p1 == p2:
            return
        lo, hi = _list_span(karyo[cid], p1, p2)
        karyo[cid] = karyo[cid][:lo] + reverse_segment(karyo[cid][lo:hi]) + karyo[cid][hi:]
        self._log(node, "Inversion", [cid], f"{p1}-{p2}", "Inverted")

    def _apply_fission(self, karyo: Karyotype, node: str) -> None:
        if not karyo:
            return
        candidates = [c for c in sorted(karyo) if len(gene_names(karyo[c])) >= self.cfg.fission_min_genes]
        if not candidates:
            return
        cid = self.rng.choice(candidates)
        n_genes = len(gene_names(karyo[cid]))
        cut = self.rng.randint(1, n_genes - 1)
        lo = _list_span(karyo[cid], cut, cut)[0]
        left, right = karyo[cid][:lo], karyo[cid][lo:]
        del karyo[cid]
        karyo[f"{cid}.1"] = left
        karyo[f"{cid}.2"] = right
        self._log(node, "Fission", [cid], f"{cid}:{cut}", "Split into two chromosomes")

    def _apply_rct(self, karyo: Karyotype, node: str) -> frozenset[str] | None:
        if len(karyo) < 2:
            return None
        c1, c2 = self.rng.sample(sorted(karyo.keys()), 2)
        g1, g2 = karyo[c1], karyo[c2]
        if len(gene_names(g1)) < 4 or len(gene_names(g2)) < 4:
            return None
        b1 = self.rng.randint(2, len(gene_names(g1)) - 2)
        b2 = self.rng.randint(2, len(gene_names(g2)) - 2)
        aL, aR = _split(karyo, c1, b1)
        bL, bR = _split(karyo, c2, b2)

        mode = self.cfg.rct_pairing_mode
        if mode == "random":
            mode = self.rng.choice(["tailswap_only", "alt_only"])

        if mode == "alt_only":
            new1 = aL + reverse_segment(bL)
            new2 = reverse_segment(aR) + bR
            cut1, cut2 = len(aL), len(aR)
            pairing, ctx = "AL-BL/AR-BR", "Swapped with alternate end pairing"
        else:
            new1 = aL + bR
            new2 = bL + aR
            cut1, cut2 = len(aL), len(bL)
            pairing, ctx = "AL-BR/BL-AR", "Swapped tails"
        self._maybe_scar_list(new1, cut1, count=1)
        self._maybe_scar_list(new2, cut2, count=1)
        karyo[c1] = new1
        karyo[c2] = new2
        self._log(node, "RCT", [c1, c2], f"{c1}:{b1}|{c2}:{b2}", f"{ctx}; pairing={pairing}")
        return frozenset((c1, c2))

    def _apply_ncf(
        self, karyo: Karyotype, node: str, forbidden_pairs: set[frozenset[str]] | None = None
    ) -> frozenset[str] | None:
        if len(karyo) < 2:
            return None
        forbidden_pairs = forbidden_pairs or set()
        candidates = [
            (a, b)
            for a, b in itertools.combinations(sorted(karyo.keys()), 2)
            if frozenset((a, b)) not in forbidden_pairs
        ]
        if not candidates:
            self._log(node, "NCF", [], "Skipped", "Skipped: no available unique chromosome pair")
            return None
        a, b = self.rng.choice(candidates)
        base_pair = frozenset((a, b))
        recipient_cid, donor_cid = (a, b) if self.rng.random() < 0.5 else (b, a)
        recipient = karyo[recipient_cid]
        donor = karyo[donor_cid]
        if len(gene_names(recipient)) < 2:
            return None

        n_rec = len(gene_names(recipient))
        insert_pos = self.rng.randint(1, n_rec - 1)
        lo = _list_span(recipient, insert_pos, insert_pos)[0]
        if self.rng.random() < 0.5:
            donor = reverse_segment(donor)
            donor_orient = "TH"
        else:
            donor_orient = "HT"

        merged = recipient[:lo] + donor + recipient[lo:]
        right_cut = lo + len(donor)
        before = len(merged)
        self._maybe_scar_list(merged, lo, count=1)
        shift = len(merged) - before
        self._maybe_scar_list(merged, right_cut + shift, count=1)
        karyo[recipient_cid] = merged
        del karyo[donor_cid]
        self._log(node, "NCF", [recipient_cid, donor_cid], f"{recipient_cid}:{insert_pos}",
                  f"Inserted donor={donor_cid} into recipient={recipient_cid}; donor_orient={donor_orient}")
        return base_pair

    def _apply_eej(
        self, karyo: Karyotype, node: str, forbidden_pairs: set[frozenset[str]] | None = None
    ) -> frozenset[str] | None:
        if len(karyo) < 2:
            return None
        forbidden_pairs = forbidden_pairs or set()
        candidates = [
            (a, b)
            for a, b in itertools.combinations(sorted(karyo.keys()), 2)
            if frozenset((a, b)) not in forbidden_pairs
        ]
        if not candidates:
            self._log(node, "EEJ", [], "Skipped", "Skipped: no available unique chromosome pair")
            return None
        c1, c2 = self.rng.choice(candidates)
        base_pair = frozenset((c1, c2))
        g1, g2 = karyo[c1], karyo[c2]

        mode = self.cfg.eej_end_mode
        if mode == "random":
            end1 = self.rng.choice(["H", "T"])
            end2 = self.rng.choice(["H", "T"])
        else:
            end1, end2 = mode[0], mode[1]

        if end1 == "H":
            g1 = reverse_segment(g1)
        if end2 == "T":
            g2 = reverse_segment(g2)

        merged = g1 + g2
        self._maybe_scar_list(merged, len(g1), count=1)
        karyo[c1] = merged
        del karyo[c2]
        self._log(node, "EEJ", [c1, c2], "End-End", f"Fused; mode={end1}{end2}")
        return base_pair

    # ------------------------------------------------------------ plan
    def _apply_plan(
        self,
        karyo: Karyotype,
        name_for_log: str,
        plan: dict[str, float],
        *,
        is_root_child: bool = False,
    ) -> None:
        if self.rng.random() < float(plan.get("inversion_prob", 0.0)):
            self._apply_inversion(karyo, name_for_log)
        if self.rng.random() < float(plan.get("fission_prob", 0.0)):
            self._apply_fission(karyo, name_for_log)
        if self.rng.random() < float(plan.get("rct_prob", 0.0)):
            used_pair = self._apply_rct(karyo, name_for_log)
            if used_pair is not None and is_root_child and self.cfg.avoid_duplicate_root_fusions:
                self.used_root_child_rct_pairs.add(used_pair)
        if self.rng.random() < float(plan.get("ncf_prob", 0.0)):
            forbidden = None
            if is_root_child and self.cfg.avoid_duplicate_root_fusions:
                forbidden = self.used_root_child_fusion_pairs | self.used_root_child_rct_pairs
            used_pair = self._apply_ncf(karyo, name_for_log, forbidden_pairs=forbidden)
            if used_pair is not None and forbidden is not None:
                self.used_root_child_fusion_pairs.add(used_pair)
        if self.rng.random() < float(plan.get("eej_prob", 0.0)):
            forbidden = None
            if is_root_child and self.cfg.avoid_duplicate_root_fusions:
                forbidden = self.used_root_child_fusion_pairs | self.used_root_child_rct_pairs
            used_pair = self._apply_eej(karyo, name_for_log, forbidden_pairs=forbidden)
            if used_pair is not None and forbidden is not None:
                self.used_root_child_fusion_pairs.add(used_pair)

    # ------------------------------------------------------------ scars
    def _maybe_scar_list(self, items: list[Item], cut: int, count: int) -> None:
        """Insert ITS markers at ``cut`` gaps (donor junctions of a fusion)."""
        offset = 0
        for _ in range(count):
            if self.rng.random() < self.cfg.its_prob:
                items.insert(cut + offset, ITS)
                offset += 1

    # --------------------------------------------------------- outgroup
    def build_outgroup(self, root_karyo: Karyotype) -> Karyotype:
        """Diverge an isolated outgroup lineage from the ingroup root.

        The outgroup is an ordinary lineage: the same event machinery
        runs for ``outgroup_event_rounds`` phases on a private copy of
        the root karyotype (root-child dedup does not apply). Every
        event type here is conservative for the gene multiset, so the
        result carries exactly the root's gene content in a heavily
        reshuffled, genuinely rearranged karyotype.
        """
        cfg = self.cfg
        curr = copy.deepcopy(root_karyo)
        plan = dict(
            inversion_prob=cfg.inversion_prob,
            fission_prob=cfg.fission_prob,
            rct_prob=cfg.rct_prob,
            ncf_prob=cfg.ncf_prob,
            eej_prob=cfg.eej_prob,
        )
        for _ in range(max(1, cfg.outgroup_event_rounds)):
            self._apply_plan(curr, "Outgroup", plan)
        return curr


# ------------------------------------------------------------------ helpers
def _gene_positions(items: list[Item]) -> list[int]:
    """List indices of the gene items."""
    return [i for i, item in enumerate(items) if is_gene(item)]


def _list_span(items: list[Item], p1: int, p2: int) -> tuple[int, int]:
    """Convert a gene-space interval [p1, p2) to list-space [lo, hi).

    Markers sitting in the cut gap stay with the LEFT fragment for the
    right cut and with the right fragment's gap for the left cut —
    concretely, ``lo`` is the list index of gene ``p1`` and ``hi`` the
    list index after gene ``p2 - 1``.
    """
    positions = _gene_positions(items)
    lo = positions[p1]
    if p2 >= len(positions):
        hi = len(items)
    else:
        hi = positions[p2]
    return lo, hi


def _split(karyo: Karyotype, cid: str, cut_genes: int) -> tuple[list[Item], list[Item]]:
    """Split a chromosome after ``cut_genes`` genes (list-space aware)."""
    items = karyo[cid]
    positions = _gene_positions(items)
    lo = positions[cut_genes]
    return items[:lo], items[lo:]


# ------------------------------------------------------------------- tree
def build_tree(cfg: EvolutionConfig, rng: random.Random) -> TreeNode:
    """Random strict-binary tree: ``Sp1``.. leaves, ``Anc1``.. internals."""
    tree = TreeNode(name="Root")
    tree.populate(cfg.num_species, [f"Sp{i}" for i in range(1, cfg.num_species + 1)], rng)
    counter = 0
    for node in tree.traverse("preorder"):
        if node.is_leaf() or node.is_root():
            continue
        if not node.name:
            counter += 1
            node.name = f"Anc{counter}"
    return tree


def collapse_unary(tree: TreeNode) -> TreeNode:
    """Drop unary internal nodes."""
    changed = True
    while changed:
        changed = False
        for node in list(tree.traverse("postorder")):
            if node.is_leaf() or len(node.children) != 1:
                continue
            child = node.children[0]
            if node.is_root():
                child.detach()
                tree = child
            else:
                parent = node.parent
                child.detach()
                if parent is not None:
                    parent.add_child(child)
                node.detach()
            changed = True
    return tree
