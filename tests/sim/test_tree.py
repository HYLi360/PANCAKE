#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for the minimal tree module."""

import random

import pytest

from pancake.sim.tree import TreeNode


def test_populate_makes_a_binary_tree_with_library_leaves():
    rng = random.Random(1)
    tree = TreeNode(name="Root")
    tree.populate(6, [f"Sp{i}" for i in range(1, 7)], rng)
    leaves = tree.get_leaves()
    assert len(leaves) == 6
    assert sorted(leaf.name for leaf in leaves) == [f"Sp{i}" for i in range(1, 7)]
    for node in tree.traverse("preorder"):
        if not node.is_leaf():
            assert len(node.children) in (0, 2)
            if not node.is_root():
                assert not node.name  # internals unnamed until the caller renames


def test_newick_roundtrip():
    rng = random.Random(3)
    tree = TreeNode(name="Root")
    tree.populate(5, [f"Sp{i}" for i in range(1, 6)], rng)
    counter = 0
    for node in tree.traverse("preorder"):
        if not node.is_leaf() and not node.is_root() and not node.name:
            counter += 1
            node.name = f"Anc{counter}"
    newick = tree.write_newick()
    parsed = TreeNode.from_newick(newick)
    assert parsed.write_newick() == newick
    assert parsed.leaf_count() == 5
    assert sorted(leaf.name for leaf in parsed.get_leaves()) == sorted(
        leaf.name for leaf in tree.get_leaves()
    )


def test_newick_parses_distances_and_names():
    parsed = TreeNode.from_newick("((A:1,B:2)X:3,C:0.5)R:0;")
    assert parsed.name == "R"
    assert parsed.dist == 0.0
    children = parsed.children
    assert [c.name for c in children] == ["X", "C"]
    assert children[0].children[1].name == "B"
    assert children[0].children[1].dist == 2.0
    assert children[1].dist == 0.5


def test_newick_accepts_whitespace_and_polytomy():
    parsed = TreeNode.from_newick("(\n  (A, B)X,\n  (C, D, E)Y\n)R;")
    assert parsed.name == "R"
    assert [child.name for child in parsed.children] == ["X", "Y"]
    assert [child.name for child in parsed.children[1].children] == ["C", "D", "E"]
    assert sorted(leaf.name for leaf in parsed.iter_leaves()) == ["A", "B", "C", "D", "E"]


def test_common_ancestor_is_the_lowest():
    parsed = TreeNode.from_newick("((A,B)X,(C,D)Y)R;")
    a = parsed.children[0].children[0]
    b = parsed.children[0].children[1]
    c = parsed.children[1].children[0]
    assert parsed.get_common_ancestor(a, b) is parsed.children[0]
    assert parsed.get_common_ancestor(a, b, c) is parsed
    assert parsed.get_common_ancestor(a, a) is a


def test_traversals_visit_every_node_once():
    parsed = TreeNode.from_newick("((A,B)X,(C,D)Y)R;")
    for order in ("preorder", "postorder"):
        seen = [n.name or "?" for n in parsed.traverse(order)]
        assert len(seen) == 7
        assert len(set(map(id, parsed.traverse(order)))) == 7
    with pytest.raises(ValueError):
        list(parsed.traverse("inorder"))


def test_ensure_node_names_assigns_deterministic_neutral_ids_without_collisions():
    parsed = TreeNode.from_newick("(Out,((A,B)N02,(C,D)));")
    parsed.ensure_node_names()
    internal_names = [n.name for n in parsed.traverse("preorder") if not n.is_leaf()]
    assert internal_names == ["N01", "N03", "N02", "N04"]
    assert sorted(lf.name for lf in parsed.iter_leaves()) == ["A", "B", "C", "D", "Out"]
