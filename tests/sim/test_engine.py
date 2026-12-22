#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Engine semantics: event invariants, determinism, marker behaviour."""

import random

from pancake.sim.engine import (
    EvolutionConfig,
    EvolutionEngine,
    build_tree,
    collapse_unary,
)
from pancake.sim.model import CEN, ITS, fusion_points, gene_multiset
from pancake.sim.tree import TreeNode


def _engine(**overrides) -> EvolutionEngine:
    cfg = EvolutionConfig(
        num_species=4,
        num_ancestor_chromosomes=3,
        min_genes_per_chr=40,
        max_genes_per_chr=60,
        outgroup=False,
        **overrides,
    )
    return EvolutionEngine(cfg, random.Random(11))


def _run(engine, seed=11):
    rng = random.Random(seed)
    tree = collapse_unary(build_tree(engine.cfg, rng))
    wgd = engine.choose_wgd_targets(tree)
    tree = engine.insert_pre_wgd_nodes(tree, wgd)
    plan = engine.build_event_plan(tree, wgd)
    root = engine.init_root()
    engine.apply_evolution(tree, root, wgd, plan)
    return tree, root


def test_root_karyotype_shape_and_centromere():
    engine = _engine()
    root = engine.init_root()
    assert len(root) == 3
    total = 0
    for family, items in root.items():
        genes = [i for i in items if i not in (CEN, ITS)]
        assert all(name.startswith(family) for name, _ in genes)
        assert items.count(CEN) == 1  # exactly one centromere per protochromosome
        total += len(genes)
    assert engine.cfg.min_genes_per_chr * 3 <= total <= engine.cfg.max_genes_per_chr * 3


def test_events_preserve_the_gene_multiset_modulo_wgd():
    engine = _engine(inversion_prob=1.0, rct_prob=1.0, ncf_prob=1.0, eej_prob=1.0,
                     fission_prob=1.0, wgd_probability=0.0)
    _run(engine)
    root_multiset = gene_multiset(engine.node_karyotypes["Root"])
    leaves = [n.name for n in collapse_unary(build_tree(engine.cfg, random.Random(11))).iter_leaves()]
    for leaf in leaves:
        assert gene_multiset(engine.node_karyotypes[leaf]) == root_multiset, leaf


def test_wgd_doubles_the_gene_multiset():
    engine = _engine(wgd_probability=1.0, inversion_prob=0.0, rct_prob=0.0,
                     ncf_prob=0.0, eej_prob=0.0, fission_prob=0.0)
    tree, _root = _run(engine)
    assert engine.wgd_nodes, "expected at least one WGD"
    root_multiset = gene_multiset(engine.node_karyotypes["Root"])
    # first WGD node in preorder: exactly one doubling on top of the root
    first_wgd = next(n for n in tree.traverse("preorder") if n.name in engine.wgd_nodes)
    assert gene_multiset(engine.node_karyotypes[first_wgd.name]) == (
        root_multiset + root_multiset
    )


def test_leaf_gene_counts_follow_the_wgd_ancestry():
    engine = _engine(wgd_probability=1.0, inversion_prob=0.0, rct_prob=0.0,
                     ncf_prob=0.0, eej_prob=0.0, fission_prob=0.0)
    tree, _root = _run(engine)
    root_multiset = gene_multiset(engine.node_karyotypes["Root"])
    for leaf in tree.get_leaves():
        wgd_ancestors = sum(
            1 for node in ([leaf] + leaf.ancestors()) if node.name in engine.wgd_nodes
        )
        # k nested WGDs ⇒ each root gene present 2**k times
        from collections import Counter

        expected: Counter[str] = Counter()
        for _ in range(2 ** wgd_ancestors):
            expected = expected + root_multiset
        assert gene_multiset(engine.node_karyotypes[leaf.name]) == expected, leaf.name


def test_determinism_same_seed_same_scenario():
    e1 = _engine(wgd_probability=0.5)
    _run(e1)
    e2 = _engine(wgd_probability=0.5)
    _run(e2)
    assert [(e.node, e.etype, e.position) for e in e1.events] == [
        (e.node, e.etype, e.position) for e in e2.events
    ]
    assert e1.node_karyotypes.keys() == e2.node_karyotypes.keys()


def test_scars_travel_with_fusions():
    """With its_prob=1 every fusion junction on the root→leaf path keeps a
    scar: EEJ adds 1 junction, NCF 2, RCT 2 (one per product)."""
    engine = _engine(its_prob=1.0, eej_prob=1.0, ncf_prob=1.0, rct_prob=1.0,
                     inversion_prob=0.0, fission_prob=0.0, wgd_probability=0.0)
    tree, _root = _run(engine)
    junctions: dict[str, int] = {}
    for ev in engine.events:
        if not ev.chromosomes:
            continue  # "Skipped" log rows carry no chromosomes
        per_event = {"EEJ": 1, "NCF": 2, "RCT": 2}.get(ev.etype, 0)
        junctions[ev.node] = junctions.get(ev.node, 0) + per_event
    for leaf in tree.get_leaves():
        path = [leaf.name] + [n.name for n in leaf.ancestors()]
        expected = sum(junctions.get(node, 0) for node in path)
        got = sum(
            items.count(ITS) for items in engine.node_karyotypes[leaf.name].values()
        )
        assert got == expected, leaf.name


def test_ncf_places_one_its_scar_on_each_side_of_donor():
    """NCF inserts two ITS scars flanking the donor, never both at the same gap."""
    engine = _engine(its_prob=1.0, ncf_prob=1.0, eej_prob=0.0, rct_prob=0.0,
                     inversion_prob=0.0, fission_prob=0.0, wgd_probability=0.0)
    karyo = {
        "A": [("A1", "+"), ("A2", "+"), ("A3", "+"), ("A4", "+")],
        "B": [("B1", "+"), ("B2", "+"), ("B3", "+")],
    }
    pair = engine._apply_ncf(karyo, "N1")
    assert pair == frozenset(("A", "B"))
    assert len(karyo) == 1
    recipient_cid, items = next(iter(karyo.items()))
    donor_cid = "B" if recipient_cid == "A" else "A"
    its_positions = [i for i, item in enumerate(items) if item == ITS]
    assert len(its_positions) == 2
    left_its, right_its = its_positions
    assert right_its - left_its > 1
    between = items[left_its + 1 : right_its]
    assert len(between) == 3 if donor_cid == "B" else len(between) == 4
    assert all(
        isinstance(item, tuple) and item[0].startswith(donor_cid)
        for item in between
    )
    outside = items[:left_its] + items[right_its + 1 :]
    assert all(
        isinstance(item, tuple) and item[0].startswith(recipient_cid)
        for item in outside
    )


def test_fission_never_leaves_a_scar():
    engine = _engine(fission_prob=1.0, eej_prob=0.0, ncf_prob=0.0, rct_prob=0.0,
                     inversion_prob=0.0, wgd_probability=0.0, its_prob=1.0)
    _run(engine)
    assert any(e.etype == "Fission" for e in engine.events)
    leaves = [n.name for n in collapse_unary(build_tree(engine.cfg, random.Random(11))).iter_leaves()]
    for leaf in leaves:
        for items in engine.node_karyotypes[leaf].values():
            assert items.count(ITS) == 0


def test_cross_family_fusion_points_decline_after_eej():
    engine = _engine(eej_prob=1.0, ncf_prob=0.0, rct_prob=0.0, inversion_prob=0.0,
                     fission_prob=0.0, wgd_probability=0.0, its_prob=0.0)
    rng = random.Random(11)
    tree = collapse_unary(build_tree(engine.cfg, rng))
    wgd = engine.choose_wgd_targets(tree)
    plan = engine.build_event_plan(tree, wgd)
    root = engine.init_root()
    assert len(root) > 1
    # deep root: no cross-family points; after fusions on every branch, the
    # root children must show some
    engine.apply_evolution(tree, root, wgd, plan)
    root_children = tree.children
    cross = [fusion_points(engine.node_karyotypes[c.name]) for c in root_children]
    assert any(len(points) > 0 for points in cross)


def test_unary_collapse_keeps_leaves():
    tree = TreeNode.from_newick("((A,B)M1)R;")
    collapsed = collapse_unary(tree)
    assert collapsed.leaf_count() == 2
