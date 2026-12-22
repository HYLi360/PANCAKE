#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Validated species-tree evidence for the multigenome pipeline."""

from __future__ import annotations

import hashlib
from collections import Counter
from typing import Iterable, Mapping

from pancake.sim.tree import TreeNode


class SpeciesTree:
    """A rooted tree whose labelled leaves exactly cover a genome panel."""

    def __init__(self, root: TreeNode, genomes: Iterable[str]):
        self.root = root
        self.genomes = tuple(sorted(genomes))
        leaves = list(root.iter_leaves())
        if any(not leaf.name for leaf in leaves):
            raise ValueError("species tree leaves must all be named")
        counts = Counter(leaf.name for leaf in leaves)
        duplicated = sorted(name for name, count in counts.items() if count > 1)
        if duplicated:
            raise ValueError(f"duplicate species tree leaves: {duplicated}")
        expected = set(self.genomes)
        observed = set(counts)
        if observed != expected:
            missing = sorted(expected - observed)
            extra = sorted(observed - expected)
            raise ValueError(
                "species tree leaves must match the panel exactly: "
                f"missing={missing}, extra={extra}"
            )
        labels = [node.name for node in root.traverse("preorder") if node.name]
        duplicated_labels = sorted(
            name for name, count in Counter(labels).items() if count > 1
        )
        if duplicated_labels:
            raise ValueError(
                f"duplicate species tree node labels: {duplicated_labels}"
            )
        self._labels = {
            node.name: node for node in root.traverse("preorder") if node.name
        }
        self._leaves: dict[int, frozenset[str]] = {}
        for node in root.traverse("postorder"):
            if node.is_leaf():
                self._leaves[id(node)] = frozenset((node.name,))
            else:
                self._leaves[id(node)] = frozenset(
                    leaf
                    for child in node.children
                    for leaf in self._leaves[id(child)]
                )
        self.newick = root.write_newick()
        self.sha256 = hashlib.sha256(self.newick.encode("utf-8")).hexdigest()
        self._root_clade: dict[str, frozenset[str]] = {}
        if root.is_leaf():
            self._root_clade[root.name] = frozenset((root.name,))
        for child in root.children:
            members = self._leaves[id(child)]
            for leaf in child.iter_leaves():
                self._root_clade[leaf.name] = members
        self._node_id: dict[int, str] = {}
        for node in root.traverse("preorder"):
            if node.name:
                self._node_id[id(node)] = node.name
            else:
                digest = hashlib.sha256(
                    ",".join(sorted(self._leaves[id(node)])).encode("utf-8")
                ).hexdigest()[:10]
                self._node_id[id(node)] = f"N_{digest}"
        self._pd_lengths: dict[int, float] = self._compute_pd_lengths()

    def _compute_pd_lengths(self) -> dict[int, float]:
        """Effective branch lengths for Faith's PD.

        When the input Newick carries positive branch lengths, use them
        directly; on topology-only trees (all ``dist == 0``), assign
        equal-height ultrametric branch lengths so shallow outgroup leaves and
        deeply nested clades have identical root-to-tip height.
        """
        nodes = list(self.root.traverse("postorder"))
        has_positive = any(
            node.dist > 0 for node in nodes if not node.is_root()
        )
        if has_positive:
            return {
                id(node): (0.0 if node.is_root() else max(0.0, float(node.dist)))
                for node in nodes
            }
        height: dict[int, float] = {}
        for node in nodes:
            if node.is_leaf():
                height[id(node)] = 0.0
            else:
                height[id(node)] = 1.0 + max(
                    height[id(child)] for child in node.children
                )
        lengths: dict[int, float] = {id(self.root): 0.0}
        for node in nodes:
            if not node.is_root():
                assert node.parent is not None
                lengths[id(node)] = height[id(node.parent)] - height[id(node)]
        return lengths

    def phylogenetic_diversity(self, genomes: Iterable[str]) -> float:
        """Continuous Faith's PD weight of a genome subset rooted at ``self.root``."""
        selected = set(genomes)
        if not selected:
            return 0.0
        total = 0.0
        for node in self.root.traverse("postorder"):
            if node.is_root():
                continue
            if self._leaves[id(node)] & selected:
                total += self._pd_lengths[id(node)]
        return total

    def pd_support(
        self, witnesses: Iterable[str], refuters: Iterable[str]
    ) -> tuple[float, float]:
        """Continuous Faith's PD support for (witnesses, refuters)."""
        return (
            self.phylogenetic_diversity(witnesses),
            self.phylogenetic_diversity(refuters),
        )

    def internal_nodes(
        self,
    ) -> list[tuple[str, frozenset[str], frozenset[str], bool]]:
        """Internal nodes in postorder: ``(node_id, subtree_leaves, outgroup_leaves, is_root)``."""
        all_leaves = self._leaves[id(self.root)]
        result: list[tuple[str, frozenset[str], frozenset[str], bool]] = []
        for node in self.root.traverse("postorder"):
            if node.is_leaf():
                continue
            leaves = self._leaves[id(node)]
            result.append(
                (self._node_id[id(node)], leaves, all_leaves - leaves, node.is_root())
            )
        return result

    def root_clade(self, genome: str) -> frozenset[str]:
        """Return the root-child clade carrying a genome."""
        return self._root_clade[genome]

    def basal_outgroup_leaves(self) -> frozenset[str]:
        """Identify basal outgroup leaves attached directly to or as the smallest basal clade.

        Matches :func:`pancake.ancestral.outgroup._basal_outgroup_leaves`, with an
        explicit guard requiring at least two remaining ingroup leaves so ingroup
        synteny and refutations are always well-defined.
        """
        root_children = self.root.children
        if len(root_children) < 2:
            return frozenset()
        ch_leaves = [
            (c, self._leaves[id(c)])
            for c in root_children
            if self._leaves[id(c)]
        ]
        if len(ch_leaves) < 2:
            return frozenset()
        total_obs = sum(len(lvs) for _, lvs in ch_leaves)
        direct = [(c, lvs) for c, lvs in ch_leaves if c.is_leaf()]
        if len(direct) == 1:
            candidate = direct[0][1]
        elif len(direct) > 1:
            return frozenset()
        else:
            clades = sorted(
                ch_leaves,
                key=lambda item: (len(item[1]), item[0].name),
            )
            small = clades[0][1]
            second = clades[1][1]
            if len(small) <= 2 and len(small) < len(second):
                candidate = small
            elif (
                len(small) >= 3
                and len(second) >= 3 * len(small)
                and len(small) <= max(4, total_obs // 4)
            ):
                candidate = small
            else:
                return frozenset()
        return candidate if len(self.genomes) - len(candidate) >= 2 else frozenset()

    def independent_clades(self, genomes: Iterable[str]) -> frozenset[frozenset[str]]:
        """Collapse genomes to their independent root-child evidence units."""
        return frozenset(self.root_clade(genome) for genome in genomes)

    def independent_support(
        self, witnesses: Iterable[str], refuters: Iterable[str]
    ) -> tuple[int, int]:
        return len(self.independent_clades(witnesses)), len(
            self.independent_clades(refuters)
        )

    def is_clade_specific(
        self, carrier: str, witnesses: Iterable[str], refuters: Iterable[str]
    ) -> bool:
        """Whether carrier/witnesses and refuters split clean root-child clades."""
        supporting = self.independent_clades(witnesses) | {
            self.root_clade(carrier)
        }
        refuting = self.independent_clades(refuters)
        return bool(refuting and not (supporting & refuting))

    @classmethod
    def from_newick(cls, text: str, genomes: Iterable[str]) -> "SpeciesTree":
        return cls(TreeNode.from_newick(text), genomes)

    def leaves_below(self, label: str) -> frozenset[str]:
        """Return the observed leaf set of one named node."""
        if label not in self._labels:
            raise ValueError(f"unknown species tree node: {label}")
        return self._leaves[id(self._labels[label])]

    def propagate_epochs(
        self, declarations: Mapping[str, tuple[str, ...]]
    ) -> dict[str, tuple[str, ...]]:
        """Expand branch-local WGD declarations into root-to-leaf epoch paths."""
        unknown = set(declarations) - set(self._labels)
        if unknown:
            raise ValueError(f"copy epochs outside the species tree: {sorted(unknown)}")
        paths: dict[str, tuple[str, ...]] = {}
        for leaf in self.root.iter_leaves():
            lineage = [*reversed(leaf.ancestors()), leaf]
            path = tuple(
                epoch
                for node in lineage
                for epoch in declarations.get(node.name, ())
            )
            if path:
                paths[leaf.name] = path
        return paths


__all__ = ["SpeciesTree"]
