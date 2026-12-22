#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
from collections import defaultdict
from unittest.mock import patch

import pancake.multigenome.junctions as junctions
from pancake.multigenome.atoms import _placed_sequences
from pancake.multigenome.junctions import Layout
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome

GENOMES = ("A", "B", "C")


def _panel(orders):
    return Panel(
        Gene(genome, gene_id, chromosome, order)
        for genome, chromosomes in orders.items()
        for chromosome, genes in chromosomes.items()
        for order, gene_id in enumerate(genes, start=1)
    )


def _block(panel, first, second, first_chromosome, second_chromosome, pairs):
    return make_block(
        panel, first, second, first_chromosome, second_chromosome, pairs
    )


def _pair(result, first, second):
    model = result.profile.model
    return frozenset(
        (model.gene_column[first], model.gene_column[second])
    )


def _anchor_gap_panel():
    """A carries 1-20; B only 1-10; C 1-9 and 11-20 (no gene 10)."""
    panel = _panel(
        {
            "A": {"chr": [f"A_{index:03d}" for index in range(1, 21)]},
            "B": {"chr": [f"B_{index:03d}" for index in range(1, 11)]},
            "C": {"chr": [
                *(f"C_{index:03d}" for index in range(1, 10)),
                *(f"C_{index:03d}" for index in range(11, 21)),
            ]},
        }
    )
    blocks = [
        _block(
            panel, "A", "B", "chr", "chr",
            [(f"A_{i:03d}", f"B_{i:03d}") for i in range(1, 11)],
        ),
        _block(
            panel, "A", "C", "chr", "chr",
            [(f"A_{i:03d}", f"C_{i:03d}") for i in range(1, 10)],
        ),
        _block(
            panel, "A", "C", "chr", "chr",
            [(f"A_{i:03d}", f"C_{i:03d}") for i in range(11, 21)],
        ),
        _block(
            panel, "B", "C", "chr", "chr",
            [(f"B_{i:03d}", f"C_{i:03d}") for i in range(1, 10)],
        ),
    ]
    return panel, blocks


def test_anchor_gap_is_not_a_boundary_by_default():
    """A block endpoint no genome can test must not become a breakpoint.

    No other genome carries both A_010 and A_011, so the only evidence at the
    10|11 junction is block endpoints.  Missing anchors are not an order
    difference and the default keeps one atom.
    """
    panel, blocks = _anchor_gap_panel()
    result = run_multigenome(
        panel, blocks, itertools.combinations(GENOMES, 2),
        max_rounds=0, min_block_anchors=2,
    )

    gap = _pair(result, ("A", "A_010"), ("A", "A_011"))
    assert gap in result.atoms.unknown_cuts
    assert gap not in result.atoms.cuts
    assert len(result.atoms.families) == 1
    assert len(result.atoms.families[0].column_ids) == 20
    assert any(
        row["status"] == "unknown" and row["endpoint_blocks"]
        for row in result.atoms.junctions
    )


def test_split_unknown_restores_anchor_endpoint_splitting():
    panel, blocks = _anchor_gap_panel()
    result = run_multigenome(
        panel, blocks, itertools.combinations(GENOMES, 2),
        max_rounds=0, min_block_anchors=2, cut_rule="order", split_unknown=True,
    )

    gap = _pair(result, ("A", "A_010"), ("A", "A_011"))
    assert gap in result.atoms.cuts
    entries = [
        entry
        for entry in result.atoms.sequences["A"]["chr"]
        if entry["kind"] == "atom"
    ]
    assert [entry["n_columns"] for entry in entries] == [10, 10]


def test_isolated_column_defect_does_not_call_a_boundary():
    """One false homology edge merges two markers; it must not split anything.

    A, D and the A-B block put the merged column at position 5; B alone puts
    its occurrence at position 17, between normal flanks.  That occurrence is
    an isolated column identity defect, not an order difference, so it cannot
    testify against the 5|6 junction either.
    """
    panel = _panel(
        {
            "A": {"chr": [f"A_{index:03d}" for index in range(1, 21)]},
            "B": {"chr": [f"B_{index:03d}" for index in range(1, 21)]},
            "D": {"chr": [f"D_{index:03d}" for index in range(1, 21)]},
        }
    )
    blocks = [
        _block(
            panel, "A", "D", "chr", "chr",
            [(f"A_{i:03d}", f"D_{i:03d}") for i in range(1, 21)],
        ),
        _block(
            panel, "A", "B", "chr", "chr",
            [
                (f"A_{i:03d}", f"B_{i:03d}")
                for i in range(1, 21)
                if i not in (5, 17)
            ]
            + [("A_005", "B_017"), ("A_017", "B_005")],
        ),
        _block(
            panel, "B", "D", "chr", "chr",
            [
                (f"B_{i:03d}", f"D_{i:03d}")
                for i in range(1, 21)
                if i not in (5, 17)
            ],
        ),
    ]
    result = run_multigenome(
        panel, blocks, itertools.combinations(("A", "B", "D"), 2),
        max_rounds=0, min_block_anchors=2, cut_rule="order",
    )

    assert any(
        row["status"] == "column_defect" for row in result.atoms.junctions
    )
    assert result.atoms.cuts == {}
    assert len(result.atoms.families) == 1


def test_polyploid_column_defect_detected_without_flagging_double_flank_gene_loss():
    """Polyploid columns (1:2:1:1) must still detect isolated false-homology
    defects in round 1, while double-flank gene loss on a fractionated sister
    copy is NOT falsely branded as a column defect.
    """
    # 1. Polyploid P carries 2 normal copies of markers 1..10 (chr1, chr2);
    #    A and B carry 1 normal copy; C has marker 8 hijacked into col(3).
    def seq_normal(g: str, c: str):
        return [(i, (g, f"{g}_{c}_{i}"), i) for i in range(1, 11)]
    seq_c = [
        (3 if i == 8 else i, ("C", f"C_{i}"), i)
        for i in range(1, 11)
    ]
    layout = Layout(
        {
            ("A", "chr"): seq_normal("A", "chr"),
            ("B", "chr"): seq_normal("B", "chr"),
            ("P", "chr1"): seq_normal("P", "chr1"),
            ("P", "chr2"): seq_normal("P", "chr2"),
            ("C", "chr"): seq_c,
        }
    )
    # Column 3 occurs 5 times across 4 genomes (polyploid 1:2:1:1); C pos 7 (order 8) is a defect!
    assert layout.is_defect_at(("C", "chr"), 7)
    assert not layout.is_defect_at(("C", "chr"), 2)  # normal copy of col 3 on SAME chromosome!
    assert not layout.is_defect_at(("P", "chr1"), 2)
    assert not layout.is_defect_at(("P", "chr2"), 2)

    # 2. Double-flank gene loss: P_chr2 lost markers 4 and 6 so (3, 5, 7) are consecutive in order!
    seq_loss = [
        (col, ("P", f"P2_{order}"), order)
        for order, col in enumerate([1, 2, 3, 5, 7, 8, 9, 10], start=1)
    ]
    layout_loss = Layout(
        {
            ("A", "chr"): seq_normal("A", "chr"),
            ("B", "chr"): seq_normal("B", "chr"),
            ("P", "chr1"): seq_normal("P", "chr1"),
            ("P", "chr2"): seq_loss,
        }
    )
    # Position 3 is column 5 between 3 and 7, consecutive in gene order: must NOT be flagged!
    assert not layout_loss.is_defect_at(("P", "chr2"), 3)


def test_duplicated_region_blocker_is_copy_accounted():
    """A blocker on the sister copy of a WGD genome is not a displacement.

    D carries two copies of every marker.  The D1 copy lost marker 5 while D2
    keeps it in a rearranged position, so D's copy of the blocker is not in
    place; the junction 4|6 in D1 is still an anchor gap for that copy.
    """
    panel = _panel(
        {
            "O": {"chrO": [f"O_{index:03d}" for index in range(1, 11)]},
            "D": {
                "chrD1": [
                    f"D1_{index:03d}" for index in range(1, 11) if index != 5
                ],
                "chrD2": [
                    *(f"D2_{index:03d}" for index in range(1, 11) if index != 5),
                    "D2_005",
                ],
            },
        }
    )
    blocks = [
        _block(
            panel, "O", "D", "chrO", "chrD1",
            [
                (f"O_{index:03d}", f"D1_{index:03d}")
                for index in range(1, 11)
                if index != 5
            ],
        ),
        _block(
            panel, "O", "D", "chrO", "chrD2",
            [(f"O_{index:03d}", f"D2_{index:03d}") for index in range(1, 11)],
        ),
        _block(
            panel, "D", "D", "chrD1", "chrD2",
            [
                (f"D1_{index:03d}", f"D2_{index:03d}")
                for index in range(1, 11)
                if index != 5
            ],
        ),
    ]
    result = run_multigenome(
        panel,
        blocks,
        [("D", "D"), ("D", "O"), ("O", "O")],
        max_rounds=0,
        cut_rule="order",
        require_self=True,
        allow_copies=True,
        copy_genomes={"D"},
        min_block_anchors=2,
    )

    row = next(
        row
        for row in result.atoms.junctions
        if row["genome"] == "D"
        and row["chromosome"] == "chrD1"
        and row["left_gene"] == ("D", "D1_004")
    )
    assert row["status"] == "copy_ambiguous"
    assert row["copy_accounted"]
    junction = _pair(result, ("D", "D1_004"), ("D", "D1_006"))
    assert junction not in result.atoms.cuts


def test_min_refuters_gates_single_genome_refutation():
    """One genome's own inversion refutes only the junctions it created."""
    panel = _panel(
        {
            "A": {"chr": [f"A_{index:03d}" for index in range(1, 21)]},
            "B": {"chr": [f"B_{index:03d}" for index in range(1, 21)]},
            "C": {"chr": [
                *(f"C_{index:03d}" for index in range(1, 11)),
                *(f"C_{index:03d}" for index in range(20, 10, -1)),
            ]},
            "D": {"chr": [f"D_{index:03d}" for index in range(1, 21)]},
        }
    )
    genomes = ("A", "B", "C", "D")
    blocks = [
        _block(
            panel, first, second, "chr", "chr",
            [(f"{first}_{i:03d}", f"{second}_{i:03d}") for i in range(1, 21)],
        )
        for first, second in itertools.combinations(genomes, 2)
    ]
    pairs = list(itertools.combinations(genomes, 2))

    one = run_multigenome(
        panel, blocks, pairs, max_rounds=0, min_refuters=1
    )
    two = run_multigenome(
        panel, blocks, pairs, max_rounds=0, min_refuters=2
    )

    # The C-side inversion boundary is refuted by A, B and D; the ancestral
    # 10|11 junction is refuted by C alone and needs min_refuters=1.
    joined = _pair(two, ("C", "C_010"), ("C", "C_020"))
    ancestral = _pair(two, ("A", "A_010"), ("A", "A_011"))
    assert joined in two.atoms.cuts
    assert ancestral not in two.atoms.cuts
    assert ancestral in one.atoms.cuts
    assert any(
        row["status"] == "weak_refutation" for row in two.atoms.junctions
    )


def _naive_between(layout, locus, first, second, visible):
    found = defaultdict(set)
    sequence = layout.sequence[locus]
    for left in layout.index[(locus, first)]:
        for right in layout.index[(locus, second)]:
            for position in range(min(left, right) + 1, max(left, right)):
                column = sequence[position].column
                if column in visible:
                    found[column].add(layout.context(locus, position))
    return found


def _naive_preserved(layout, locus, first, second, visible):
    sequence = layout.sequence[locus]
    for position in layout.index[(locus, first)]:
        for step in (1, -1):
            neighbour = position + step
            while 0 <= neighbour < len(sequence):
                column = sequence[neighbour].column
                if column in visible:
                    if column == second:
                        return True
                    break
                neighbour += step
    return False


def test_visible_queries_match_naive_reference():
    locus = ("G", "chr")
    sequences = {
        locus: [
            (1, ("G", "g01"), 1),
            (2, ("G", "g02"), 2),
            (3, ("G", "g03"), 3),
            (2, ("G", "g04"), 4),
            (4, ("G", "g05"), 5),
            (1, ("G", "g06"), 6),
            (3, ("G", "g07"), 7),
            (2, ("G", "g08"), 8),
            (4, ("G", "g09"), 9),
        ]
    }
    layout = Layout(sequences)
    visible_sets = (
        frozenset((1, 2, 3, 4)),
        frozenset((2, 4)),
        frozenset((1, 3)),
        frozenset((99,)),
    )
    pairs = ((1, 2), (2, 1), (1, 3), (3, 1), (2, 3), (3, 2), (1, 1))
    for visible in visible_sets:
        for first, second in pairs:
            assert layout.between_at(locus, first, second, visible) == _naive_between(
                layout, locus, first, second, visible
            )
            assert layout.preserved_at(
                locus, first, second, visible
            ) == _naive_preserved(layout, locus, first, second, visible)
    for function in (layout.between_at, layout.preserved_at):
        try:
            function(locus, 9, 1, visible_sets[0])
        except KeyError:
            pass
        else:
            raise AssertionError("missing columns must raise KeyError")


def test_order_continuations_remain_locus_scoped():
    panel, blocks = _anchor_gap_panel()
    result = run_multigenome(
        panel, blocks, itertools.combinations(GENOMES, 2),
        max_rounds=0, min_block_anchors=2,
    )
    pair = _pair(result, ("A", "A_001"), ("A", "A_002"))
    first_block, second_block = blocks[:2]
    fourth_block = blocks[3]
    expected = {
        "A": {first_block.block_id, second_block.block_id},
        "B": {first_block.block_id, fourth_block.block_id},
        "C": {second_block.block_id, fourth_block.block_id},
    }
    for genome, block_ids in expected.items():
        assert result.atoms.local_continuations[(genome, "chr")][pair] == block_ids
        assert pair not in result.atoms.cuts


def test_order_cuts_surveys_each_junction_once():
    panel, blocks = _anchor_gap_panel()
    result = run_multigenome(
        panel, blocks, itertools.combinations(GENOMES, 2),
        max_rounds=0, min_block_anchors=2,
    )
    sequences = _placed_sequences(panel, result.profile.model)
    expected = sum(max(0, len(placed) - 1) for placed in sequences.values())
    with patch.object(
        junctions, "survey", wraps=junctions.survey
    ) as mocked:
        junctions.order_cuts(
            panel,
            result.profile.model,
            result.active_blocks,
            sequences,
            min_block_anchors=2,
            atom_gap=6,
            min_refuters=1,
        )
    assert mocked.call_count == expected
