#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Ploidy events and tree-aware WGD epoch annotations."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class WGDEvent:
    """One declared WGD/WGT event on a terminal or ancestral branch."""

    parent_node: str
    child_node: str
    event: str
    epoch: str
    copies: int
    source: str


@dataclass(frozen=True)
class PloidyModel:
    """Declared ploidy events without inferred single-copy closure."""

    events: tuple[WGDEvent, ...]

    def genome_epochs(
        self, tree_newick: str
    ) -> dict[str, tuple[str, str]]:
        """Propagate declared events to descendant leaves; deepest event wins."""
        from pancake.sim.tree import TreeNode

        root = TreeNode.from_newick(tree_newick)
        name_nodes: dict[str, list[TreeNode]] = {}
        for node in root.traverse("preorder"):
            if node.name:
                name_nodes.setdefault(node.name, []).append(node)

        resolved: list[tuple[int, str, str, WGDEvent, TreeNode]] = []
        for event in self.events:
            for node in name_nodes.get(event.child_node, ()):
                resolved.append(
                    (
                        len(node.ancestors()),
                        event.parent_node,
                        event.epoch,
                        event,
                        node,
                    )
                )
        resolved.sort(key=lambda item: item[:3])
        assignments: dict[str, tuple[str, str]] = {}
        for _depth, _parent, _epoch, event, node in resolved:
            reason = f"{event.event}@{event.parent_node}->{event.child_node}"
            for leaf in node.iter_leaves():
                if leaf.name:
                    assignments[leaf.name] = (event.epoch, reason)
        return assignments

    def family_epoch(
        self,
        seed_genome: str,
        default_epoch: str,
        genome_epochs: dict[str, tuple[str, str]] | None = None,
    ) -> tuple[str, str]:
        """Assign a declared epoch, preferring a tree-propagated leaf epoch."""
        if genome_epochs and seed_genome in genome_epochs:
            return genome_epochs[seed_genome]
        matches = [event for event in self.events if event.child_node == seed_genome]
        if not matches:
            return default_epoch, "default_epoch"
        event = matches[-1]
        return event.epoch, f"{event.event}@{event.parent_node}->{event.child_node}"

    def node_branch_multipliers(self, tree_newick: str) -> dict[str, int]:
        """Return per-branch copy-number multipliers keyed by tree node name.

        Each ``WGDEvent`` applies to the branch entering ``event.child_node``.
        When ``event.parent_node`` names a node in the tree, the branch parent
        must match (wildcard ``"*"``, empty strings, or panel scope tags like
        ``"ancestral_node"`` match any parent of ``event.child_node``).
        Multiple events on the same branch multiply deterministically.
        """
        from pancake.sim.tree import TreeNode

        root = TreeNode.from_newick(tree_newick)
        nodes_by_name: dict[str, list[TreeNode]] = {}
        all_names: set[str] = set()
        for node in root.traverse("preorder"):
            if node.name:
                nodes_by_name.setdefault(node.name, []).append(node)
                all_names.add(node.name)

        mult: dict[str, int] = {name: 1 for name in all_names}
        for event in self.events:
            copies = max(1, int(event.copies))
            if copies <= 1:
                continue
            targets = nodes_by_name.get(event.child_node, ())
            if not targets:
                continue
            check_parent = (
                bool(event.parent_node)
                and event.parent_node != "*"
                and event.parent_node in all_names
            )
            for node in targets:
                if check_parent:
                    parent_name = node.parent.name if node.parent is not None else ""
                    if parent_name != event.parent_node:
                        continue
                mult[node.name] *= copies
        return mult

    def genome_copies(
        self,
        tree_newick: str,
        *,
        anchor_node: str | None = None,
    ) -> dict[str, int]:
        """Propagate multiplicative WGD/WGT copy factors from root/anchor to leaves.

        When ``anchor_node`` is omitted, every leaf receives the cumulative
        product of branch multipliers along ``(root -> ... -> leaf]`` (including
        any event declared directly on the root node). When ``anchor_node`` is
        given, only leaves below ``anchor_node`` are returned, accumulating
        strictly below ``anchor_node`` down to each leaf.
        """
        from pancake.sim.tree import TreeNode

        root = TreeNode.from_newick(tree_newick)
        branch_mult = self.node_branch_multipliers(tree_newick)

        start = root
        include_start = True
        if anchor_node is not None:
            matched = [n for n in root.traverse("preorder") if n.name == anchor_node]
            if not matched:
                raise ValueError(f"unknown anchor_node in tree: {anchor_node!r}")
            start = matched[0]
            include_start = False

        copies: dict[str, int] = {}

        def _walk(node: TreeNode, acc: int) -> None:
            cur = acc * branch_mult.get(node.name, 1) if (include_start or node is not start) else acc
            if node.is_leaf():
                if node.name:
                    copies[node.name] = cur
                return
            for child in node.children:
                _walk(child, cur)

        _walk(start, 1)
        return dict(sorted(copies.items()))

    def pairwise_quotas(
        self,
        tree_newick: str,
        genomes: Iterable[str] | None = None,
        *,
        self_scope: str = "terminal",
    ) -> dict[tuple[str, str], tuple[int, int]]:
        """Compute LCA-relative pairwise copy quotas ``(q1, q2)`` for ``block_filter``.

        For distinct leaves ``(g1, g2)`` with lowest common ancestor ``L``:
        let ``m1`` be the cumulative WGD multiplier strictly below ``L`` down to
        ``g1``, and ``m2`` strictly below ``L`` down to ``g2``. One gene at ``L``
        maps to up to ``m2`` co-orthologs in ``g2`` (so ``q1 = m2``) and up to
        ``m1`` co-orthologs in ``g1`` (so ``q2 = m1``).

        For example, on Poales ``(Ananas, ((Os, Bd)BOP, (Sb, Zm)Pan)AGK12)Poales``
        with ``Poales->AGK12 (2x)`` and ``Pan->Zm (2x)``:
        - ``(Ananas, Os)`` -> ``(2, 1)`` (1:2 Ananas-to-rice)
        - ``(Ananas, Zm)`` -> ``(4, 1)`` (1:4 Ananas-to-maize)
        - ``(Os, Sb)``     -> ``(1, 1)`` (post-rho diploids; blocks ancient rho shadows)
        - ``(Sb, Zm)``     -> ``(2, 1)`` (1:2 Sorghum-to-maize)

        For self-pairs ``(g, g)``:
        - ``self_scope="terminal"`` (default): uses ``branch_multiplier(g) - 1``
          (0 rejects diploid-post-shared-WGD self paralogs such as ``Os x Os``
          while keeping terminal WGD ``Zm x Zm`` at ``(1, 1)``).
        - ``self_scope="root"``: uses ``cumulative_copies(g) - 1`` from the tree
          root (e.g. ``Os x Os -> (1, 1)``, ``Zm x Zm -> (3, 3)``).
        """
        if self_scope not in ("terminal", "root"):
            raise ValueError(f"unknown self_scope: {self_scope!r}; expected 'terminal' or 'root'")

        from pancake.sim.tree import TreeNode

        root = TreeNode.from_newick(tree_newick)
        branch_mult = self.node_branch_multipliers(tree_newick)

        # Build root-to-leaf node chains for fast exact LCA lookup.
        lineages: dict[str, list[TreeNode]] = {}
        for leaf in root.iter_leaves():
            if leaf.name:
                lineages[leaf.name] = [*reversed(leaf.ancestors()), leaf]

        selected = (
            sorted(set(genomes))
            if genomes is not None
            else sorted(lineages)
        )
        if unknown := set(selected) - set(lineages):
            raise ValueError(f"genomes absent from tree: {sorted(unknown)}")

        def _path_product(nodes: list[TreeNode], start_idx: int) -> int:
            prod = 1
            for node in nodes[start_idx:]:
                prod *= branch_mult.get(node.name, 1)
            return prod

        quotas: dict[tuple[str, str], tuple[int, int]] = {}
        for g in selected:
            chain = lineages[g]
            if self_scope == "terminal":
                m_self = branch_mult.get(chain[-1].name, 1)
            else:
                m_self = _path_product(chain, 0)
            q_self = max(0, m_self - 1)
            quotas[(g, g)] = (q_self, q_self)

        for i, g1 in enumerate(selected):
            c1 = lineages[g1]
            for g2 in selected[i + 1 :]:
                c2 = lineages[g2]
                lca_idx = 0
                limit = min(len(c1), len(c2))
                while lca_idx + 1 < limit and c1[lca_idx + 1] is c2[lca_idx + 1]:
                    lca_idx += 1
                m1 = _path_product(c1, lca_idx + 1)
                m2 = _path_product(c2, lca_idx + 1)
                quotas[(g1, g2)] = (m2, m1)
                quotas[(g2, g1)] = (m1, m2)
        return quotas

    def copy_epoch_declarations(self) -> dict[str, tuple[str, ...]]:
        """Convert declared events into node -> epoch-tuple mapping for ``SpeciesTree.propagate_epochs``."""
        decls: dict[str, list[str]] = {}
        for ev in self.events:
            if not ev.child_node or int(ev.copies) <= 1:
                continue
            epoch = ev.epoch or ev.event or "post_WGD"
            decls.setdefault(ev.child_node, []).append(epoch)
        return {node: tuple(epochs) for node, epochs in sorted(decls.items())}


def _infer_event_copies(event_name: str) -> int:
    """Infer multiplicative copy factor from a textual ploidy event label."""
    low = event_name.lower()
    if any(tok in low for tok in ("octoploid", "2xwgd", "2x_wgd", "4x")):
        return 4
    if any(tok in low for tok in ("wgt", "hexaploid", "triplication", "3x")):
        return 3
    return 2


def _is_ploidy_event_row(event_name: str, raw_copies: str = "") -> bool:
    """Return True when a row declares a WGD/WGT/polyploidy event."""
    if raw_copies:
        try:
            if int(raw_copies) > 1:
                return True
        except ValueError:
            pass
    low = event_name.lower()
    return any(
        tok in low
        for tok in (
            "wgd",
            "wgt",
            "tetraploid",
            "hexaploid",
            "octoploid",
            "polyploid",
            "triplication",
        )
    )


def load_ploidy_annotations(path: str | Path) -> PloidyModel:
    """Read branch events or the panel's label/scope annotation format."""
    import pandas as pd

    frame = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
    events = []
    for row in frame.to_dict(orient="records"):
        name = row.get("event", "").strip()
        raw_copies = row.get("copies", "").strip()
        if not _is_ploidy_event_row(name, raw_copies):
            continue
        if "parent_node" in row:
            parent, child = row["parent_node"], row["child_node"]
            epoch, source = row["epoch"], row.get("source", "")
            copies = int(raw_copies) if raw_copies else _infer_event_copies(name)
        else:
            parent, child = row.get("scope", ""), row["label"]
            epoch = row.get("event_epoch", "") or "unspecified"
            source = row.get("source", "")
            copies = int(raw_copies) if raw_copies else _infer_event_copies(name)
        events.append(
            WGDEvent(
                parent_node=parent,
                child_node=child,
                event=name,
                epoch=epoch,
                copies=copies,
                source=source,
            )
        )
    return PloidyModel(tuple(events))


__all__ = [
    "PloidyModel",
    "WGDEvent",
    "load_ploidy_annotations",
]
