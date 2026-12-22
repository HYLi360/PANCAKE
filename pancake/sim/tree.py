#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Minimal phylogenetic tree for the simulator.

A tiny ordered-forest replacement for ``ete3.Tree`` covering exactly what
the karyotype simulator and the future reconstructor need: named nodes,
parent/children links, branch distances, preorder/postorder/leaf
traversals, lowest common ancestor, random binary ``populate`` and
Newick round-tripping (names with distances, format-1 style). No
distances-based logic anywhere — branch lengths are carried for output
compatibility only.
"""

from __future__ import annotations

import random
from collections import deque
from typing import Iterator


class TreeNode:
    """A named tree node with ordered children and a branch distance."""

    __slots__ = ("name", "children", "parent", "dist")

    def __init__(self, name: str = "", dist: float = 0.0):
        self.name = name
        self.children: list[TreeNode] = []
        self.parent: TreeNode | None = None
        self.dist = float(dist)

    # ------------------------------------------------------------ structure
    def add_child(self, child: "TreeNode") -> "TreeNode":
        child.parent = self
        self.children.append(child)
        return child

    def detach(self) -> None:
        if self.parent is not None:
            self.parent.children.remove(self)
            self.parent = None

    def is_leaf(self) -> bool:
        return not self.children

    def is_root(self) -> bool:
        return self.parent is None

    def ensure_node_names(self, prefix: str = "N") -> "TreeNode":
        """Assign deterministic neutral IDs (``N01``, ``N02``, ...) to unnamed internal nodes.

        Existing names on leaves and internal nodes are preserved verbatim; new IDs
        skip any label already present in the tree so collisions cannot occur.
        """
        used = {n.name for n in self.traverse("preorder") if n.name}
        idx = 1
        for node in self.traverse("preorder"):
            if node.is_leaf() or node.name:
                continue
            while f"{prefix}{idx:02d}" in used:
                idx += 1
            node.name = f"{prefix}{idx:02d}"
            used.add(node.name)
            idx += 1
        return self

    # ----------------------------------------------------------- traversal
    def traverse(self, order: str = "preorder") -> Iterator["TreeNode"]:
        if order == "preorder":
            stack: list[TreeNode] = [self]
            while stack:
                node = stack.pop()
                yield node
                stack.extend(reversed(node.children))
        elif order == "postorder":
            stack: list[TreeNode] = [self]
            visited: set[int] = set()
            while stack:
                node = stack[-1]
                if id(node) in visited:
                    yield node
                    stack.pop()
                    continue
                visited.add(id(node))
                for child in reversed(node.children):
                    stack.append(child)
        else:
            raise ValueError(f"unknown traversal order: {order!r}")

    def iter_leaves(self) -> Iterator["TreeNode"]:
        stack = [self]
        while stack:
            node = stack.pop()
            if node.is_leaf():
                yield node
            else:
                stack.extend(reversed(node.children))

    def get_leaves(self) -> list["TreeNode"]:
        return list(self.iter_leaves())

    def leaf_count(self) -> int:
        return sum(1 for _ in self.iter_leaves())

    def ancestors(self) -> list["TreeNode"]:
        out = []
        node = self.parent
        while node is not None:
            out.append(node)
            node = node.parent
        return out

    def get_common_ancestor(self, *nodes: "TreeNode") -> "TreeNode":
        """Lowest common ancestor of the given nodes (self included)."""
        if not nodes:
            raise ValueError("get_common_ancestor needs at least one node")

        def with_self(node: TreeNode) -> set[int]:
            return {id(a) for a in node.ancestors()} | {id(node)}

        by_id: dict[int, TreeNode] = {}

        def index(node: TreeNode) -> None:
            by_id[id(node)] = node
            for child in node.children:
                index(child)

        index(self)
        candidates: set[int] | None = None
        for node in nodes:
            ids = with_self(node)
            candidates = ids if candidates is None else candidates & ids
            if not candidates:
                raise ValueError("nodes do not share a common ancestor")
        best = max(candidates, key=lambda i: len(by_id[i].ancestors()))
        return by_id[best]

    # ------------------------------------------------------------ populate
    def populate(self, size: int, names_library: list[str], rng: random.Random) -> None:
        """Grow a random strictly-binary tree until there are ``size`` leaves.

        Only unnamed leaves are expanded, so the root keeps its name and
        every library name lands on exactly one leaf; after the loop any
        remaining unnamed leaf takes the next library name. End state:
        leaves ``Sp1``.. ``SpN``, internal nodes unnamed (the caller's
        rename pass assigns ``Anc1``..), root as constructed.
        """
        library = deque(names_library)

        def expandable(node: TreeNode) -> bool:
            return node.is_leaf() and (not node.name or not node.name.startswith("Sp"))

        while self.leaf_count() < size:
            expandable_leaves = [n for n in self.get_leaves() if expandable(n)]
            if not expandable_leaves:
                break
            leaf = rng.choice(expandable_leaves)
            child1: TreeNode = TreeNode(dist=1.0)
            child2: TreeNode = TreeNode(dist=1.0)
            if library:
                child1.name = library.popleft()
            leaf.add_child(child1)
            leaf.add_child(child2)
        for leaf in self.get_leaves():
            if not leaf.name and library:
                leaf.name = library.popleft()

    # ------------------------------------------------------------- newick
    def write_newick(self) -> str:
        parts: list[str] = []

        def visit(node: TreeNode) -> None:
            if node.children:
                parts.append("(")
                for i, child in enumerate(node.children):
                    if i:
                        parts.append(",")
                    visit(child)
                parts.append(")")
            label = node.name or ""
            dist = f"{node.dist:g}"
            parts.append(f"{label}:{dist}")

        visit(self)
        return "".join(parts) + ";"

    @staticmethod
    def from_newick(text: str) -> "TreeNode":
        """Parse a Newick string (names, distances, nested commas)."""
        body = text.strip().rstrip(";")
        pos = 0

        def skip_whitespace() -> None:
            nonlocal pos
            while pos < len(body) and body[pos].isspace():
                pos += 1

        def parse_node() -> TreeNode:
            nonlocal pos
            skip_whitespace()
            if pos < len(body) and body[pos] == "(":
                pos += 1
                node = TreeNode()
                while True:
                    child = parse_node()
                    node.add_child(child)
                    skip_whitespace()
                    if pos < len(body) and body[pos] == ",":
                        pos += 1
                        continue
                    if pos < len(body) and body[pos] == ")":
                        pos += 1
                        break
                    raise ValueError(f"malformed newick near offset {pos}")
            else:
                node = TreeNode()
            start = pos
            while pos < len(body) and body[pos] not in ",()":
                pos += 1
            label = body[start:pos].strip()
            if ":" in label:
                name, dist = label.rsplit(":", 1)
                node.name = name.strip()
                try:
                    node.dist = float(dist)
                except ValueError:
                    node.dist = 0.0
            else:
                node.name = label
            return node

        root = parse_node()
        skip_whitespace()
        if pos != len(body):
            raise ValueError(f"trailing newick content near offset {pos}")
        return root
