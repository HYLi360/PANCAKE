#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json

import pytest

from pancake.multigenome.backbone import (
    _bounds,
    _monotone_segments,
    _RankedOrder,
    consensus_orders,
    oriented_chain,
    refine_order,
)
from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome

GENOMES = ("A", "B", "C", "D")


def _panel(orders):
    return Panel(
        Gene(genome, gene_id, chromosome, order)
        for genome, chromosomes in orders.items()
        for chromosome, genes in chromosomes.items()
        for order, gene_id in enumerate(genes, start=1)
    )


def _genes(genome, markers):
    return [f"{genome}_{marker:03d}" for marker in markers]


def _all_pairs_blocks(panel, orders):
    """Pairwise collinear chains over the shared markers, as an engine would."""
    blocks = []
    for first, second in itertools.combinations(sorted(orders), 2):
        where = {
            gene.split("_", 1)[1]: (chromosome, index)
            for chromosome, genes in orders[second].items()
            for index, gene in enumerate(genes)
        }
        for chromosome, genes in orders[first].items():
            run: list[tuple[str, str, str, int]] = []

            def flush():
                if len(run) >= 8:
                    blocks.append(
                        make_block(
                            panel,
                            first,
                            second,
                            chromosome,
                            run[0][2],
                            [(left, right) for left, right, _c, _i in run],
                        )
                    )

            for gene in genes:
                hit = where.get(gene.split("_", 1)[1])
                if hit is None:
                    continue
                other, index = hit
                if run:
                    step = index - run[-1][3]
                    sign = run[1][3] - run[0][3] if len(run) > 1 else step
                    if (
                        other != run[-1][2]
                        or not 0 < abs(step) <= 3
                        or (step > 0) != (sign > 0)
                    ):
                        flush()
                        run = []
                run.append((gene, orders[second][other][index], other, index))
            flush()
    return blocks


def _run(orders, **kwargs):
    panel = _panel(orders)
    blocks = kwargs.pop("blocks", None)
    if blocks is None:
        blocks = _all_pairs_blocks(panel, orders)
    elif callable(blocks):
        blocks = blocks(panel)
    return run_multigenome(
        panel,
        blocks,
        list(itertools.combinations(sorted(orders), 2)),
        max_rounds=0,
        **kwargs,
    )


def _instances(result, genome):
    return sorted(
        (
            instance
            for family in result.atoms.families
            for instance in family.instances
            if instance.genome == genome
        ),
        key=lambda instance: instance.start_order,
    )


def _transposition_orders():
    """Marker 10 of D sits between 30 and 31; everything else is collinear."""
    moved = [*range(1, 10), *range(11, 31), 10, *range(31, 41)]
    return {
        **{genome: {"chr": _genes(genome, range(1, 41))} for genome in "ABC"},
        "D": {"chr": _genes("D", moved)},
    }


def _transposition_blocks(panel):
    """The moved gene is anchored: it heads the chain that follows it in D."""

    def block(first, second, markers):
        return make_block(
            panel,
            first,
            second,
            "chr",
            "chr",
            [(f"{first}_{m:03d}", f"{second}_{m:03d}") for m in markers],
        )

    blocks = [
        block(first, second, range(1, 41))
        for first, second in itertools.combinations("ABC", 2)
    ]
    for genome in "ABC":
        blocks.append(block(genome, "D", [*range(1, 10), *range(11, 31)]))
        blocks.append(block(genome, "D", [10, *range(31, 41)]))
    return blocks


def _transposition(**kwargs):
    # The chain that carries the moved gene is sparse, so density is not gated.
    return _run(
        _transposition_orders(),
        blocks=_transposition_blocks,
        min_block_density=0.0,
        **kwargs,
    )


def _inversion_orders(lost=()):
    """D inverts markers 21-40; C optionally lacks the markers in ``lost``."""
    inverted = [*range(1, 21), *range(40, 20, -1), *range(41, 61)]
    return {
        "A": {"chr": _genes("A", range(1, 61))},
        "B": {"chr": _genes("B", range(1, 61))},
        "C": {"chr": _genes("C", [m for m in range(1, 61) if m not in lost])},
        "D": {"chr": _genes("D", inverted)},
    }


def _signature(result):
    return (
        sorted(
            (
                family.atom_id,
                family.canonical_column_ids,
                tuple(
                    (
                        instance.instance_id,
                        instance.orientation,
                        instance.unit_status,
                        instance.start_order,
                        instance.end_order,
                    )
                    for instance in family.instances
                ),
            )
            for family in result.atoms.families
        ),
        sorted(
            (
                row["genome"],
                row["chromosome"],
                row["start_order"],
                row["end_order"],
                row["reason"],
                row["round"],
            )
            for row in result.atoms.overlays
        ),
    )


def test_one_transposed_gene_splits_every_genome_under_the_order_rule():
    result = _transposition(cut_rule="order")

    # One moved gene cuts every genome, also the three that did not change.
    assert result.atoms.cuts
    assert all(len(_instances(result, genome)) == 2 for genome in GENOMES)


def test_backbone_demotes_the_transposed_gene_only_where_it_moved():
    result = _transposition(cut_rule="backbone")

    assert len(result.atoms.families) == 1
    for genome in GENOMES:
        (instance,) = _instances(result, genome)
        assert instance.unit_status == "segment"
        assert instance.orientation in "+-"
        assert instance.ambiguity_reasons == ()
    # The three genomes that keep marker 10 in place still carry it.
    for genome in "ABC":
        assert (genome, f"{genome}_010") in _instances(result, genome)[0].genes
    (overlay,) = result.atoms.overlays
    assert (overlay["genome"], overlay["genes"]) == ("D", [("D", "D_010")])
    assert overlay["reason"] in {"column_defect", "minority_short_run"}
    assert overlay["relation"] == "nested"
    assert overlay["host_instance_id"] == _instances(result, "D")[0].instance_id
    # Nothing is hidden: the full channel carries the overlay on top of the
    # partition and the skeleton carries the partition alone.
    channels = dual_channels(result)
    full = channels.full.sequences["D"]["chr"]
    assert [entry["kind"] for entry in full] == ["atom", "overlay"]
    assert (full[1]["start_order"], full[1]["relation"]) == (30, "nested")
    assert [entry["kind"] for entry in channels.plain.sequences["D"]["chr"]] == ["atom"]
    assert result.atoms.backbone["converged"] is True
    coverage = result.atoms.backbone["overlays"]
    assert coverage["complete"] is True
    assert coverage["stretches"] == 1
    assert coverage["genes"] == coverage["unique_genes"] == 1
    assert coverage["demoted_genes"] == 1
    assert coverage["by_reason"] == {overlay["reason"]: 1}
    assert coverage["by_relation"] == {"nested": 1}
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}


def test_backbone_keeps_a_segmental_inversion_and_signs_it():
    result = _run(_inversion_orders(), cut_rule="backbone")

    assert result.atoms.overlays == []
    assert len(result.atoms.families) == 3
    for family in result.atoms.families:
        assert family.support_genomes == GENOMES
        assert len(family.instances) == 4
        assert len(family.column_ids) == 20
    signs = {
        genome: [instance.orientation for instance in _instances(result, genome)]
        for genome in GENOMES
    }
    assert signs["A"] == signs["B"] == signs["C"]
    assert signs["D"][0] == signs["A"][0] and signs["D"][2] == signs["A"][2]
    assert {signs["D"][1], signs["A"][1]} == {"+", "-"}
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}


def test_gene_loss_at_a_breakpoint_does_not_move_the_partition():
    # C lacks the two markers flanking the left breakpoint, so its own cut is
    # the column pair (19, 22), which no other genome has.
    result = _run(_inversion_orders(lost=(20, 21)), cut_rule="backbone")

    assert len(result.atoms.families) == 3
    for family in result.atoms.families:
        assert family.support_genomes == GENOMES
    spans = [
        (instance.start_order, instance.end_order)
        for instance in _instances(result, "C")
    ]
    assert spans == [(1, 19), (20, 38), (39, 58)]
    assert result.atoms.overlays == []
    coverage = result.atoms.backbone["overlays"]
    assert coverage["complete"] is True
    assert coverage["stretches"] == coverage["genes"] == 0
    assert coverage["demoted_genes"] == 0
    assert dual_channels(result).partition_violations == {}


def test_backbone_is_deterministic_and_ignores_block_order():
    orders = _inversion_orders(lost=(20, 21))
    panel = _panel(orders)
    blocks = _all_pairs_blocks(panel, orders)
    first = _run(orders, cut_rule="backbone", blocks=blocks)
    second = _run(orders, cut_rule="backbone", blocks=blocks[::-1])

    assert _signature(first) == _signature(second)
    assert first.atoms.backbone == second.atoms.backbone


def test_round_limit_reports_non_convergence_but_still_partitions():
    result = _transposition(cut_rule="backbone", backbone_max_rounds=1)

    assert result.atoms.backbone["converged"] is False
    assert len(result.atoms.backbone["rounds"]) == 1
    assert dual_channels(result).partition_violations == {}
    assert all(len(_instances(result, genome)) == 1 for genome in GENOMES)


def test_tandem_copy_stays_inside_a_plain_instance():
    orders = {
        "A": {"chr": [*_genes("A", range(1, 16)), "A_015b", *_genes("A", range(16, 31))]},
        "B": {"chr": _genes("B", range(1, 31))},
    }
    panel = _panel(orders)
    anchors = [(f"A_{m:03d}", f"B_{m:03d}") for m in range(1, 16)]
    anchors += [("A_015b", "B_015")]
    anchors += [(f"A_{m:03d}", f"B_{m:03d}") for m in range(16, 31)]
    block = make_block(panel, "A", "B", "chr", "chr", anchors)

    def run(rule):
        return run_multigenome(
            panel,
            [block],
            [("A", "B")],
            max_rounds=0,
            allow_copies=True,
            copy_genomes={"A", "B"},
            cut_rule=rule,
        )

    assert "repeated_column_instances" in dual_channels(run("order")).partition_violations
    result = run("backbone")
    (instance,) = _instances(result, "A")
    assert instance.unit_status == "segment"
    assert ("A", "A_015b") in instance.genes
    assert dict(instance.column_multiplicity)[
        result.profile.model.columns[
            result.profile.model.gene_column[("A", "A_015")]
        ].column_id
    ] == 2
    coverage = result.atoms.backbone["overlays"]
    assert coverage["complete"] is True
    assert coverage["stretches"] == coverage["genes"] == 0
    assert dual_channels(result).partition_violations == {}


def test_backbone_outputs_are_written_and_listed(tmp_path):
    result = _transposition(cut_rule="backbone")
    result.write(tmp_path)

    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    names = {row["path"] for row in manifest["outputs"]}
    assert {"overlays.tsv", "backbone.json", "atoms.tsv"} <= names
    assert manifest["parameters"]["min_segment_columns"] == 8
    assert manifest["parameters"]["filter_spanned_ends"] is False
    assert "reattach_overlays" not in manifest["parameters"]
    assert "reattached.tsv" not in names
    channels = json.loads((tmp_path / "channels_manifest.json").read_text())
    assert channels["partition_violations"] == {}
    assert channels["plain"]["units"] == channels["full"]["units"] == 4
    assert channels["full"]["complete"] is True
    assert channels["plain"]["complete"] is False
    assert sum(channels["full"]["overlays"].values()) == 1
    assert channels["plain"]["excluded_overlays"] == channels["full"]["overlays"]
    rows = (tmp_path / "overlays.tsv").read_text().splitlines()
    assert len(rows) == 2 and "gene_order" in rows[1]
    audit = json.loads((tmp_path / "backbone.json").read_text())
    assert audit["demoted_genes"] == 1
    assert audit["placed_genes"] == 160
    assert audit["overlays"]["complete"] is True
    assert audit["overlays"]["stretches"] == 1
    assert audit["overlays"]["genes"] == audit["overlays"]["unique_genes"] == 1
    assert sum(audit["overlays"]["by_reason"].values()) == 1
    assert "reattach" not in audit


def test_spanned_end_filter_opt_in_is_recorded(tmp_path):
    result = _transposition(cut_rule="backbone", filter_spanned_ends=True)
    result.write(tmp_path)

    manifest = json.loads((tmp_path / "run_manifest.json").read_text())
    assert manifest["parameters"]["filter_spanned_ends"] is True


def test_other_rules_keep_their_parameter_set():
    result = _transposition(cut_rule="order")

    assert "min_segment_columns" not in result.parameters
    assert result.atoms.overlays == [] and result.atoms.backbone == {}


def test_backbone_arguments_are_validated():
    with pytest.raises(ValueError, match="min_segment_columns"):
        _transposition(cut_rule="backbone", min_segment_columns=1)
    with pytest.raises(ValueError, match="backbone_max_rounds"):
        _transposition(cut_rule="backbone", backbone_max_rounds=0)


def test_oriented_chain_reports_sign_and_members():
    assert oriented_chain([1, 2, 9, 3, 4]) == ("+", [0, 1, 3, 4])
    assert oriented_chain([9, 8, 1, 7, 6])[0] == "-"
    assert oriented_chain([5])[0] == "ambiguous"


def test_ranked_order_renumbers_without_changing_insertion_semantics():
    state = _RankedOrder([1, 4, 6], gap=2)
    state.insert_after(1, [2])
    state.insert_after(2, [3])
    state.insert_before(1, [0])
    state.insert_after(6, [7, 8])

    assert state.columns() == [0, 1, 2, 3, 4, 6, 7, 8]
    ranks = [state.position[column] for column in state.columns()]
    assert ranks == sorted(set(ranks))
    for node in state.nodes.values():
        if node.left is not None:
            assert node.left.right is node
        if node.right is not None:
            assert node.right.left is node


def test_consensus_merges_runs_that_lost_different_columns():
    orders, weak = consensus_orders([(1, 2, 4, 5), (1, 3, 4, 5, 6), (6, 5, 4, 2, 1)])

    assert weak == {}
    (order,) = orders
    assert sorted(order) == [1, 2, 3, 4, 5, 6]
    for sequence in ((1, 2, 4, 5), (1, 3, 4, 5, 6)):
        places = [order.index(column) for column in sequence]
        assert places == sorted(places)


def test_consensus_extends_at_an_end_but_splits_a_weak_link():
    orders, weak = consensus_orders([(1, 2, 3), (3, 4, 5)])
    assert orders == [[1, 2, 3, 4, 5]] and weak == {}

    orders, weak = consensus_orders([(1, 2, 3, 4, 5), (10, 11, 3, 12)])
    assert orders == [[1, 2, 3, 4, 5], [10, 11, 12]]
    assert weak == {(10, 11, 3, 12): {3}}


def test_refine_order_follows_the_stated_precedence():
    # Columns 2 and 3 were inserted in an arbitrary relative order.
    assert refine_order([1, 3, 2, 4], [(1, 2, 3, 4), (1, 3, 4), (1, 2, 4)]) == [1, 2, 3, 4]
    # A cycle is broken in favour of the precedence more sequences state.
    refined = refine_order([1, 2, 3, 4], [(1, 2, 3, 4), (2, 3, 4), (1, 3, 2)])
    assert refined.index(2) < refined.index(3)


def test_monotone_segments_split_long_stretches_and_drop_short_ones():
    # One stray position is dropped; the run stays whole.
    segments, dropped = _monotone_segments([0, 1, 2, 50, 3, 4, 5], scale=3)
    assert segments == [[0, 1, 2, 4, 5, 6]] and dropped == {3}
    # An inserted stretch at the scale splits the run around it.
    places = [0, 1, 2, 3, 40, 41, 42, 43, 4, 5, 6, 7]
    segments, dropped = _monotone_segments(places, scale=3)
    assert segments == [[0, 1, 2, 3], [4, 5, 6, 7], [8, 9, 10, 11]]
    assert dropped == set()


def test_run_ends_within_the_scale_are_one_breakpoint():
    from collections import Counter

    # Runs stop at gaps 19 and 20 and the next ones begin after gap 22: one
    # breakpoint between the last stop and the first begin; columns 21 and 22
    # are its region.
    stops = Counter({19: 1, 20: 3})
    begins = Counter({22: 2})
    assert _bounds(stops, begins, size=60, scale=8) == [20, 22]
    # Stops and begins that agree leave no region.
    assert _bounds(Counter({20: 3}), Counter({20: 2}), size=60, scale=8) == [20]
    # Interleaved ends are several events below the scale: one gap stands in.
    assert _bounds(Counter({24: 1}), Counter({20: 5}), size=60, scale=8) == [20]
    # Ends near the ends of the order are the ends of the order.
    assert _bounds(Counter({3: 1}), Counter({55: 1}), size=60, scale=8) == []
    # Ends a scale apart are two breakpoints.
    assert _bounds(Counter({20: 1, 30: 1}), Counter(), size=60, scale=8) == [20, 30]


def test_refine_order_weights_independent_clades_instead_of_sequence_count():
    order = [1, 2, 3, 4]
    sequences = [(1, 2, 3, 4), (1, 3, 2, 4), (1, 3, 2), (3, 2, 4)]
    outgroup = frozenset(("D",))
    nicotiana = frozenset(("A", "B", "C"))
    clade_by_sequence = {
        sequence: frozenset((outgroup if index == 0 else nicotiana,))
        for index, sequence in enumerate(sequences)
    }

    legacy = refine_order(order, sequences)
    weighted = refine_order(
        order, sequences, clade_by_sequence=clade_by_sequence
    )

    assert legacy.index(3) < legacy.index(2)
    assert weighted == [1, 2, 3, 4]


def test_tree_labels_outgroup_clade_inversion_while_retaining_observed_cuts():
    orders = _inversion_orders()
    plain = _run(orders, cut_rule="backbone")
    tree = _run(
        orders,
        cut_rule="backbone",
        tree_newick="((A,B,C)Nicotiana,D)Root;",
        tree_weighting="root_clade",
    )

    assert sum(row["status"] == "breakpoint" for row in plain.atoms.junctions) == 8
    assert len(tree.atoms.cuts) == len(plain.atoms.cuts) == 4
    assert sum(
        row["status"] == "clade_specific_synteny"
        for row in tree.atoms.junctions
    ) == 8
    assert tree.atoms.backbone["tree"]["clade_specific_junctions"] == 8
    assert tree.parameters["tree_weighting"] == "root_clade_v1"
    assert dual_channels(tree, require_unique_partition=True).partition_violations == {}


def test_refine_order_does_not_teleport_low_coverage_columns_across_cycles():
    """Neither tandem wrap-around nor a minority micro-inversion teleports downstream singletons."""
    base = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 99, 15, 16, 17, 18, 19]
    majority = [tuple(c for c in range(20) if c != i) for i in range(10, 19)]
    with_singleton = (0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 99, 15, 16, 17, 18, 19)

    # Case 1: two sequences carry a local tandem repeat [3, 4, 5, 3, 4, 5]
    tandem = [
        (0, 1, 2, 3, 4, 5, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18),
        (0, 1, 2, 3, 4, 5, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19),
    ]
    assert refine_order(base, majority + [with_singleton] + tandem) == base

    # Case 2: two sequences carry a genuine micro-inversion [5, 4, 3] creating a cycle at col 3
    micro_inv = [
        (0, 1, 2, 5, 4, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18),
        (0, 1, 2, 5, 4, 3, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 19),
    ]
    assert refine_order(base, majority + [with_singleton] + micro_inv) == base


def test_runs_respects_forced_coordinate_splits_across_masking():
    """Coordinate-level forced_ends persist as run cuts even if boundary genes are masked."""
    from pancake.multigenome.backbone import _runs
    from pancake.multigenome.junctions import Occurrence

    occs = [
        Occurrence(column=i, genes=(("G", f"g{i}"),), start_order=i, end_order=i)
        for i in (1, 2, 3, 5, 6, 7)
    ]
    # Split recorded after order 3 (or 4, even when order 4 was later masked)
    assert _runs(occs, set(), forced_ends={3}) == [(0, 2), (3, 5)]
    assert _runs(occs, set(), forced_ends={4}) == [(0, 2), (3, 5)]
    assert _runs(occs, set(), forced_ends={1, 4}) == [(0, 0), (1, 2), (3, 5)]


def test_species_tree_basal_outgroup_leaves():
    from pancake.multigenome.tree import SpeciesTree

    assert SpeciesTree.from_newick(
        "(OG,(A,B,C)In)Root;", ("OG", "A", "B", "C")
    ).basal_outgroup_leaves() == frozenset(("OG",))
    assert SpeciesTree.from_newick(
        "((OG1,OG2)Out,(A,B,C)In)Root;", ("OG1", "OG2", "A", "B", "C")
    ).basal_outgroup_leaves() == frozenset(("OG1", "OG2"))
    assert SpeciesTree.from_newick(
        "((A,B),(C,D))Root;", ("A", "B", "C", "D")
    ).basal_outgroup_leaves() == frozenset()
    assert SpeciesTree.from_newick(
        "(A,B,C)Root;", ("A", "B", "C")
    ).basal_outgroup_leaves() == frozenset()
    assert SpeciesTree.from_newick(
        "(A,B)Root;", ("A", "B")
    ).basal_outgroup_leaves() == frozenset()


def test_isolate_basal_outgroups_blocks_outgroup_only_cuts_and_bounds_projection():
    """Basal outgroup inversions (order_cuts) and two-sided splits (_bounds)
    must not shatter conserved ingroup families when ``isolate_basal_outgroups=True``."""
    # Chr1: Out has an inversion [1..12, 24..13, 25..36] (order_cuts path)
    # Chr2: Out has a two-sided split missing 118..119 ([101..117]+chr3 on chr2a and
    #       chr4+[120..136] on chr2b), so order_cuts does not fire on (117,118)/(119,120)
    #       while Out emits both stop(117) and begin(120) in the same _bounds cluster.
    c1 = list(range(1, 37))
    c2 = list(range(101, 137))
    c3 = list(range(201, 213))
    c4 = list(range(301, 313))
    orders = {
        "In1": {"chr1": _genes("In1", c1), "chr2": _genes("In1", c2), "chr3": _genes("In1", c3), "chr4": _genes("In1", c4)},
        "In2": {"chr1": _genes("In2", c1), "chr2": _genes("In2", c2), "chr3": _genes("In2", c3), "chr4": _genes("In2", c4)},
        "In3": {"chr1": _genes("In3", c1), "chr2": _genes("In3", c2), "chr3": _genes("In3", c3), "chr4": _genes("In3", c4)},
        "Out": {
            "chr1": _genes("Out", [*range(1, 13), *range(24, 12, -1), *range(25, 37)]),
            "chr2a": _genes("Out", [*range(101, 118), *range(201, 213)]),
            "chr2b": _genes("Out", [*range(301, 313), *range(120, 137)]),
        },
    }
    tree = "(Out,(In1,In2,In3)Ingroup)Root;"
    panel = _panel(orders)
    blocks = _all_pairs_blocks(panel, orders)
    pairs = list(itertools.combinations(sorted(orders), 2))

    # Default (isolate_basal_outgroups=False) preserves legacy global cuts & two-sided projections
    legacy = run_multigenome(
        panel, blocks, pairs,
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8, tree_newick=tree,
    )
    assert len(legacy.atoms.families) == 7  # chr1 -> 3, chr2 -> 2, chr3 = 1, chr4 = 1

    # Isolated basal outgroup: ingroup stays 4 intact families (chr1, chr2, chr3, chr4)
    iso = run_multigenome(
        panel, blocks, pairs,
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
        tree_newick=tree, isolate_basal_outgroups=True,
    )
    assert len(iso.atoms.families) == 4
    assert iso.parameters["isolate_basal_outgroups"] is True
    assert iso.parameters["isolated_outgroups"] == ["Out"]
    assert iso.atoms.backbone["outgroup_isolation"]["isolated_outgroups"] == ["Out"]
    assert iso.atoms.backbone["outgroup_isolation"]["outgroup_only_refutations"] > 0
    assert any(
        row["status"] == "outgroup_only_refutation"
        and any(r.startswith("Out:") for r in row["refuters"])
        for row in iso.atoms.junctions
    )
    # Outgroup still retains its signed pieces inside the intact ingroup families
    out_instances = [
        inst
        for fam in iso.atoms.families
        for inst in fam.instances
        if inst.genome == "Out"
    ]
    assert len(out_instances) == 7  # 3 pieces on Out chr1 + 2 on chr2a + 2 on chr2b
    assert dual_channels(iso, require_unique_partition=True).partition_violations == {}

    with pytest.raises(ValueError, match="isolate_basal_outgroups requires tree_newick"):
        run_multigenome(
            panel, blocks, pairs,
            min_block_anchors=8, min_block_density=0.0, max_rounds=0,
            cut_rule="backbone", min_segment_columns=8,
            isolate_basal_outgroups=True,
        )


def test_refine_suppresses_spanned_one_sided_singleton_deadends_and_keeps_two_sided_splits():
    """One-sided single-genome dead-ends spanned by >=2 other genomes do not shatter
    conserved families, whereas single-genome two-sided splits and >=2-genome boundaries stay."""
    c1 = list(range(1, 41))
    c2 = list(range(201, 213))
    c3 = list(range(301, 313))

    # Case 1: Single-genome 12-marker deletion on G4 creates two one-sided dead-ends
    # (stop at 12, begin at 25 — > scale apart) while G1, G2, G3 locally span across both.
    orders_deadend = {
        "G1": {"chr1": _genes("G1", c1), "chr2": _genes("G1", c2), "chr3": _genes("G1", c3)},
        "G2": {"chr1": _genes("G2", c1), "chr2": _genes("G2", c2), "chr3": _genes("G2", c3)},
        "G3": {"chr1": _genes("G3", c1), "chr2": _genes("G3", c2), "chr3": _genes("G3", c3)},
        "G4": {
            "chr1a": _genes("G4", [*range(1, 13), *range(201, 213)]),
            "chr1b": _genes("G4", [*range(301, 313), *range(25, 41)]),
        },
    }
    p1 = _panel(orders_deadend)
    b1 = _all_pairs_blocks(p1, orders_deadend)
    r1 = run_multigenome(
        p1, b1, list(itertools.combinations(sorted(orders_deadend), 2)),
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
    )
    assert len(r1.atoms.families) == 3  # chr1 stays intact (1), plus chr2 (1) and chr3 (1)
    assert dual_channels(r1, require_unique_partition=True).partition_violations == {}

    # Case 2: Single-genome TWO-SIDED split on G4 (missing 18..19, stop 17 & begin 20 in same cluster)
    # MUST still split chr1 into 2 families (genuine lineage-specific translocation).
    orders_twosided = {
        "G1": {"chr1": _genes("G1", c1), "chr2": _genes("G1", c2), "chr3": _genes("G1", c3)},
        "G2": {"chr1": _genes("G2", c1), "chr2": _genes("G2", c2), "chr3": _genes("G2", c3)},
        "G3": {"chr1": _genes("G3", c1), "chr2": _genes("G3", c2), "chr3": _genes("G3", c3)},
        "G4": {
            "chr1a": _genes("G4", [*range(1, 18), *range(201, 213)]),
            "chr1b": _genes("G4", [*range(301, 313), *range(20, 41)]),
        },
    }
    p2 = _panel(orders_twosided)
    b2 = _all_pairs_blocks(p2, orders_twosided)
    r2 = run_multigenome(
        p2, b2, list(itertools.combinations(sorted(orders_twosided), 2)),
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
    )
    assert len(r2.atoms.families) == 4  # chr1 -> 2, chr2 -> 1, chr3 -> 1
    assert dual_channels(r2, require_unique_partition=True).partition_violations == {}

    # Case 3: Shared one-sided deletion in TWO genomes (G3 and G4) MUST still split chr1.
    orders_shared = {
        "G1": {"chr1": _genes("G1", c1), "chr2": _genes("G1", c2), "chr3": _genes("G1", c3)},
        "G2": {"chr1": _genes("G2", c1), "chr2": _genes("G2", c2), "chr3": _genes("G2", c3)},
        "G3": {
            "chr1a": _genes("G3", [*range(1, 13), *range(201, 213)]),
            "chr1b": _genes("G3", [*range(301, 313), *range(25, 41)]),
        },
        "G4": {
            "chr1a": _genes("G4", [*range(1, 13), *range(201, 213)]),
            "chr1b": _genes("G4", [*range(301, 313), *range(25, 41)]),
        },
    }
    p3 = _panel(orders_shared)
    b3 = _all_pairs_blocks(p3, orders_shared)
    r3 = run_multigenome(
        p3, b3, list(itertools.combinations(sorted(orders_shared), 2)),
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
    )
    assert len(r3.atoms.families) == 5  # chr1 -> 3 (1..12, 13..24, 25..40), chr2 -> 1, chr3 -> 1
    assert dual_channels(r3, require_unique_partition=True).partition_violations == {}


def test_local_span_index_distinguishes_local_span_from_long_jump():
    from pancake.multigenome.backbone import _local_span_index, _self_spanned_end, _spans_gap

    # Piece on G1 has local marks [0..10] and a long jump to [100..110] (step 90 > max_step=16)
    pieces = [
        (("G1", "chr1"), list(range(22)), [*range(0, 11), *range(100, 111)], False, False),
    ]
    idx = _local_span_index(pieces, max_step=16)
    assert _spans_gap(idx, "G1", 5) is True
    assert _spans_gap(idx, "G1", 105) is True
    # Must NOT falsely claim to span across the 90-column jump between 10 and 100
    assert _spans_gap(idx, "G1", 50) is False
    assert _spans_gap(idx, "G2", 5) is False
    # No scale < 8 discontinuous cliff: explicit force controls suppression smoothly
    assert _self_spanned_end(4, idx, "G1", 5) is False
    assert _self_spanned_end(7, idx, "G1", 5) is False
    assert _self_spanned_end(8, idx, "G1", 5) is False
    assert _self_spanned_end(4, idx, "G1", 5, force=True) is True
    assert _self_spanned_end(8, idx, "G1", 5, force=True) is True
    assert _self_spanned_end(4, idx, "G1", 50, force=True) is False


def test_minority_short_runs_causal_peeling_spares_conserved_endcap():
    """Peeling strictly two-sided isolated noise across all levels before one-sided
    runs spares a 1-gene conserved end-cap next to a real breakpoint while a 2-gene
    isolated insertion in another genome is peeled first so the noisy cut heals."""
    # G1..G4 share intact [1..18] on chr1 and [101..118] on chr2.
    # G5 has a genuine fusion [1..18] + [101..118] (breakpoint at 18|101).
    # G6 has a 2-gene transposed insertion [105, 106] between 17 and 18.
    # On G5, [18] is a 1-gene conserved end-cap with left flank (17,18) conserved
    # (4 witnesses vs 1 refuter G6) and right flank (18,101) refuted (0 vs 5).
    # Under the old schedule, [18] (width 1) was demoted at level=1 BEFORE G6's
    # 2-gene insertion [105, 106] was peeled at level=2. Causal peeling peels
    # G6's strictly two-sided [105, 106] first, healing (17,18) and keeping G5_018.
    base1 = list(range(1, 19))
    base2 = list(range(101, 119))
    orders = {
        "G1": {"chr1": _genes("G1", base1), "chr2": _genes("G1", base2)},
        "G2": {"chr1": _genes("G2", base1), "chr2": _genes("G2", base2)},
        "G3": {"chr1": _genes("G3", base1), "chr2": _genes("G3", base2)},
        "G4": {"chr1": _genes("G4", base1), "chr2": _genes("G4", base2)},
        "G5": {"chr1": _genes("G5", [*base1, *base2])},
        "G6": {
            "chr1": _genes("G6", [*range(1, 18), 105, 106, 18]),
            "chr2": _genes("G6", [m for m in base2 if m not in (105, 106)]),
        },
    }
    panel = _panel(orders)
    blocks = _all_pairs_blocks(panel, orders)
    # Place G6's transposed 2-gene insertion into the corresponding chr2 columns
    blocks.append(
        make_block(
            panel, "G1", "G6", "chr2", "chr1",
            [("G1_105", "G6_105"), ("G1_106", "G6_106")],
        )
    )
    pairs = list(itertools.combinations(sorted(orders), 2))
    res = run_multigenome(
        panel, blocks, pairs,
        min_block_anchors=2, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
    )
    assert dual_channels(res, require_unique_partition=True).partition_violations == {}
    g5_genes = {
        g
        for fam in res.atoms.families
        for inst in fam.instances
        if inst.genome == "G5"
        for g in inst.genes
    }
    assert ("G5", "G5_018") in g5_genes
    g6_ov = [ov for ov in res.atoms.overlays if ov["genome"] == "G6"]
    assert any(
        {("G6", "G6_105"), ("G6", "G6_106")} <= set(ov["genes"])
        for ov in g6_ov
    )


def test_isolate_basal_outgroups_preserves_ingroup_rearrangements_and_inc_parity():
    """Ingroup rearrangements still split normally, and incremental == full backbone."""
    from pancake.multigenome.atoms import _placed_sequences
    from pancake.multigenome.backbone import build_backbone

    base = list(range(1, 37))
    inv = [*range(1, 13), *range(24, 12, -1), *range(25, 37)]
    orders = {
        "In1": {"chr1": _genes("In1", base)},
        "In2": {"chr1": _genes("In2", base)},
        "In3": {"chr1": _genes("In3", inv)},
        "Out": {"chr1": _genes("Out", base)},
    }
    tree = "(Out,(In1,In2,In3)Ingroup)Root;"
    panel = _panel(orders)
    blocks = _all_pairs_blocks(panel, orders)
    pairs = list(itertools.combinations(sorted(orders), 2))

    iso = run_multigenome(
        panel, blocks, pairs,
        min_block_anchors=8, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
        tree_newick=tree, isolate_basal_outgroups=True,
    )
    assert len(iso.atoms.families) == 3
    assert dual_channels(iso, require_unique_partition=True).partition_violations == {}

    seqs = _placed_sequences(panel, iso.profile.model)
    bb_inc = build_backbone(
        panel, iso.profile.model, iso.active_blocks, seqs,
        min_segment_columns=8, min_block_anchors=8, atom_gap=6, min_refuters=1,
        isolated_outgroups=frozenset(("Out",)), use_incremental=True,
    )
    bb_full = build_backbone(
        panel, iso.profile.model, iso.active_blocks, seqs,
        min_segment_columns=8, min_block_anchors=8, atom_gap=6, min_refuters=1,
        isolated_outgroups=frozenset(("Out",)), use_incremental=False,
    )
    assert bb_inc.masked == bb_full.masked
    assert bb_inc.forced == bb_full.forced
    assert bb_inc.order.cuts == bb_full.order.cuts
    assert [f.columns for f in bb_inc.families] == [f.columns for f in bb_full.families]


def test_isolated_outgroup_pre_wgd_interleaving_cannot_merge_ingroup_components():
    """A pre-WGD isolated outgroup strand carrying interleaved genes from two
    disjoint post-WGD ingroup chromosomes must never merge those two ingroup
    components into one conflated two-copy atom family."""
    # Two disjoint post-WGD ingroup chromosomes: A = genes 1..12, B = genes 101..112.
    # Pre-WGD outgroup 'Out' carries interleaved retained orthologs of A and B
    # along a single chromosome (12 from A interleaved with 4 from B, or 10 + 10).
    a_genes = list(range(1, 13))
    b_genes = list(range(101, 113))
    out_interleaved = []
    for i in range(10):
        out_interleaved.append(a_genes[i])
        if i < 4:
            out_interleaved.append(b_genes[i])
    orders = {
        "In1": {"chrA": _genes("In1", a_genes), "chrB": _genes("In1", b_genes)},
        "In2": {"chrA": _genes("In2", a_genes), "chrB": _genes("In2", b_genes)},
        "In3": {"chrA": _genes("In3", a_genes), "chrB": _genes("In3", b_genes)},
        "Out": {"chrP": _genes("Out", out_interleaved)},
    }
    tree = "(Out,(In1,In2,In3)Ingroup)Root;"
    panel = _panel(orders)
    blocks = _all_pairs_blocks(panel, orders)
    pairs = list(itertools.combinations(sorted(orders), 2))

    iso = run_multigenome(
        panel, blocks, pairs,
        min_block_anchors=4, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
        tree_newick=tree, isolate_basal_outgroups=True,
    )
    # Ingroup chrA and chrB must remain two distinct single-copy atom families!
    assert len(iso.atoms.families) == 2
    for fam in iso.atoms.families:
        in_counts = {g: sum(1 for inst in fam.instances if inst.genome == g) for g in ("In1", "In2", "In3")}
        assert in_counts == {"In1": 1, "In2": 1, "In3": 1}
    # Outgroup retains its clean 10-column piece in the chrA family while its
    # 4 interleaved chrB columns (< scale=8) are cleanly demoted instead of bridging.
    out_pieces = [inst for fam in iso.atoms.families for inst in fam.instances if inst.genome == "Out"]
    assert len(out_pieces) == 1
    assert len(out_pieces[0].columns) == 10
    assert dual_channels(iso, require_unique_partition=True).partition_violations == {}

    # Even when BOTH interleaved paralog subsets exceed scale (10 from A + 9 from B),
    # the isolated outgroup must neither merge chrA/chrB nor emit overlapping plain pieces.
    out_heavy = []
    for i in range(10):
        out_heavy.append(a_genes[i])
        if i < 9:
            out_heavy.append(b_genes[i])
    orders_heavy = {**orders, "Out": {"chrP": _genes("Out", out_heavy)}}
    panel_h = _panel(orders_heavy)
    blocks_h = _all_pairs_blocks(panel_h, orders_heavy)
    iso_h = run_multigenome(
        panel_h, blocks_h, pairs,
        min_block_anchors=4, min_block_density=0.0, max_rounds=0,
        cut_rule="backbone", min_segment_columns=8,
        tree_newick=tree, isolate_basal_outgroups=True,
    )
    assert len(iso_h.atoms.families) == 2
    assert dual_channels(iso_h, require_unique_partition=True).partition_violations == {}


def test_ambiguous_orientation_preserved_and_reversal_symmetric():
    """true LIS/LDS + Kendall ties stay 'ambiguous', never coerced to '+',
    and symmetric gap clustering is mirror-invariant under order reversal."""
    from pancake.multigenome.backbone import _cluster_gaps_symmetric, _locate
    from collections import Counter

    # [1, 3, 0, 2]: LIS=2 ([1,3] or [0,2]), LDS=2 ([3,0] or [3,2]),
    # concordant pairs=(1,3),(1,2),(0,2)=3, discordant=(1,0),(3,0),(3,2)=3 -> exact tie!
    ori, chain = oriented_chain([1, 3, 0, 2])
    assert ori == "ambiguous"
    assert len(chain) == 2

    # Asymmetric LIS==LDS ([1, 3, 2]) resolved by reversal-antisymmetric Kendall sign.
    ori_f, _ = oriented_chain([1, 3, 2])
    ori_r, _ = oriented_chain([2, 3, 1])
    assert ori_f == "+"
    assert ori_r == "-"

    # consensus_orders and refine_order must not fabricate '+' precedence from an
    # ambiguous sequence when inserting unshared columns.
    base = [0, 1, 2, 3, 5, 6]
    ambig = [1, 3, 0, 2, 4]
    orders, weak = consensus_orders([base, ambig])
    # Base order preserved as first order; ambiguous sequence recorded in weak
    # and unshared column 4 split cleanly rather than silently coerced into '+'.
    assert orders[0] == base
    assert tuple(ambig) in weak
    assert weak[tuple(ambig)] == {0, 1, 2, 3}
    assert orders[1] == [4]

    # Mirror symmetry of single-linkage gap clustering & midpoint tie-breaking.
    gaps = [2, 6, 11, 20, 24]
    max_gap = 30
    scale = 6
    fwd = _cluster_gaps_symmetric(gaps, scale)
    rev_gaps = [max_gap - g for g in reversed(gaps)]
    rev = _cluster_gaps_symmetric(rev_gaps, scale)
    mirrored = [[max_gap - g for g in reversed(c)] for c in reversed(rev)]
    assert fwd == mirrored

    # Equal-weight conflict tie-break inside _locate must also be mirror-symmetric.
    cluster = [4, 5, 6, 7]
    stops = Counter({7: 2})
    begins = Counter({4: 2})
    lo_f, hi_f = _locate(cluster, stops, begins)
    rev_cluster = [max_gap - g for g in reversed(cluster)]
    rev_stops = Counter({max_gap - g: c for g, c in begins.items()})
    rev_begins = Counter({max_gap - g: c for g, c in stops.items()})
    lo_r, hi_r = _locate(rev_cluster, rev_stops, rev_begins)
    assert (lo_f, hi_f) == (max_gap - hi_r, max_gap - lo_r)


def test_non_convergence_emits_warning_and_records_in_summary(tmp_path):
    """hitting max_rounds without convergence emits RuntimeWarning and
    records the warning in atoms backbone summary and written backbone.json."""
    with pytest.warns(RuntimeWarning, match="did not converge within max_rounds=1"):
        res = _transposition(cut_rule="backbone", backbone_max_rounds=1)

    assert res.atoms.backbone["converged"] is False
    assert len(res.atoms.backbone["warnings"]) == 1
    assert "max_rounds=1" in res.atoms.backbone["warnings"][0]
    res.write(tmp_path)
    audit = json.loads((tmp_path / "backbone.json").read_text())
    assert audit["converged"] is False
    assert audit["warnings"] == res.atoms.backbone["warnings"]

