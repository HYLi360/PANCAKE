#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools

from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome


GENOMES = ("O", "A", "B")


def _panel() -> Panel:
    return Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in GENOMES
        for index in range(1, 7)
    )


def _good_blocks(panel: Panel):
    return [
        make_block(
            panel,
            first,
            second,
            "chr",
            "chr",
            [
                (f"{first}_{index}", f"{second}_{index}")
                for index in range(1, 7)
            ],
        )
        for first, second in itertools.combinations(GENOMES, 2)
    ]


def test_single_anchor_copy_bridge_cannot_create_nonlinear_columns():
    panel = _panel()
    good = _good_blocks(panel)
    bridge = make_block(panel, "O", "A", "chr", "chr", [("O_2", "A_4")])

    blocks = [*good, bridge]

    def run(inputs):
        return run_multigenome(
            panel,
            inputs,
            list(itertools.combinations(GENOMES, 2)),
            min_block_anchors=1,
            min_block_density=0.0,
            max_rounds=0,
            allow_copies=True,
            copy_epochs={genome: "WGD1" for genome in GENOMES},
            cut_rule="backbone",
            min_segment_columns=3,
        )

    result = run(blocks)
    reordered = run(blocks[::-1])
    assert reordered.profile.conflicts == result.profile.conflicts

    model = result.profile.model
    assert len(model.columns) == 6
    assert model.gene_column[("O", "O_2")] != model.gene_column[("O", "O_4")]
    bridges = [
        row
        for row in result.profile.conflicts
        if row["type"] == "nonunique_column_bridge"
    ]
    assert len(bridges) == 1
    assert bridges[0]["block_id"] == bridge.block_id
    assert bridges[0]["existing_blocks"]
    assert not [
        row
        for row in result.atoms.overlays
        if row["reason"] == "nonlinear_occurrence"
    ]
    assert len(result.atoms.families) == 1
    assert dual_channels(
        result, require_unique_partition=True
    ).partition_violations == {}


def test_cross_block_copy_bridge_requires_average_support():
    panel = _panel()
    good = []
    for first, second in itertools.combinations(GENOMES, 2):
        for indices in ((1, 2, 3), (4, 5, 6)):
            good.append(
                make_block(
                    panel,
                    first,
                    second,
                    "chr",
                    "chr",
                    [
                        (f"{first}_{index}", f"{second}_{index}")
                        for index in indices
                    ],
                )
            )
    bridge = make_block(panel, "O", "A", "chr", "chr", [("O_2", "A_4")])

    def run(rule):
        return run_multigenome(
            panel,
            [*good, bridge],
            list(itertools.combinations(GENOMES, 2)),
            min_block_anchors=1,
            min_block_density=0.0,
            max_rounds=0,
            allow_copies=True,
            copy_epochs={genome: "WGD1" for genome in GENOMES},
            cut_rule="backbone",
            min_segment_columns=3,
            column_merge_rule=rule,
        )

    weighted = run("weighted")
    legacy = run("single_link")

    assert len(weighted.profile.model.columns) == 6
    weak = [
        row
        for row in weighted.profile.conflicts
        if row["type"] == "weak_average_linkage"
    ]
    assert len(weak) == 1
    assert weak[0]["block_id"] == bridge.block_id
    assert weak[0]["relative_average_weight"] < 0.15
    assert not [
        row
        for row in weighted.atoms.overlays
        if row["reason"] == "nonlinear_occurrence"
    ]
    assert len(legacy.profile.model.columns) == 5
    assert sum(
        len(row["genes"])
        for row in legacy.atoms.overlays
        if row["reason"] == "nonlinear_occurrence"
    ) == 3


def test_small_component_weak_bridge_cannot_self_cancel():
    """Two 2-gene components built from strong blocks must not merge on a single
    weak cross-block bridge whose weight cancels out in mean/cross_max.
    """
    from pancake.multigenome.profile import ColumnModel

    panel = Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in ("A", "B")
        for index in range(1, 51)
    )
    strong_left = make_block(
        panel,
        "A",
        "B",
        "chr",
        "chr",
        [(f"A_{i}", f"B_{i}") for i in range(1, 26)],
    )
    strong_right = make_block(
        panel,
        "A",
        "B",
        "chr",
        "chr",
        [(f"A_{i}", f"B_{i}") for i in range(26, 51)],
    )
    # 1-anchor bridge: 1/25 = 0.04 < peak_fraction (0.05) AND single edge between 2x2 components
    weak_bridge = make_block(panel, "A", "B", "chr", "chr", [("A_5", "B_30")])

    model = ColumnModel(
        [strong_left, strong_right, weak_bridge],
        panel,
        allow_copies=True,
        copy_genomes={"A", "B"},
    )
    assert model.gene_column[("A", "A_5")] != model.gene_column[("B", "B_30")]
    weak = [row for row in model.conflicts if row["type"] == "weak_average_linkage"]
    assert len(weak) == 1
    assert weak[0]["reason"] == "weak_peak_bridge"


def test_single_copy_hub_requires_partner_coverage_and_peak_strength():
    """A stray weak edge from a single-copy genome into a multi-gene component
    must not bypass _average_linkage as a single_copy_hub, while a genuine star
    WGD hub connecting comparable blocks is preserved.
    """
    from pancake.multigenome.profile import ColumnModel

    panel = Panel(
        Gene(genome, f"{genome}_{index}", "chr", index)
        for genome in ("O", "A", "B", "C")
        for index in range(1, 41)
    )
    # Strong left component {O, A, B} (block size 20) and right component {A, B, C} (block size 20)
    strong = [
        make_block(panel, "O", "A", "chr", "chr", [(f"O_{i}", f"A_{i}") for i in range(1, 21)]),
        make_block(panel, "A", "B", "chr", "chr", [(f"A_{i}", f"B_{i}") for i in range(1, 21)]),
        make_block(panel, "A", "B", "chr", "chr", [(f"A_{i}", f"B_{i}") for i in range(21, 41)]),
        make_block(panel, "B", "C", "chr", "chr", [(f"B_{i}", f"C_{i}") for i in range(21, 41)]),
    ]
    # Single weak edge from single-copy O into C (1 of 3 members of right, and 1/20 = 0.05)
    stray = make_block(panel, "O", "C", "chr", "chr", [("O_5", "C_25")])
    model = ColumnModel(
        [*strong, stray],
        panel,
        allow_copies=True,
        copy_genomes={"O", "A", "B", "C"},
    )
    assert model.gene_column[("O", "O_5")] != model.gene_column[("C", "C_25")]

    # Genuine star WGD hub: single-copy O links D_chr1 and D_chr2 with comparable strong blocks
    wgd_panel = Panel(
        [
            *(Gene("O", f"O_{i}", "chr", i) for i in range(1, 11)),
            *(Gene("D", f"D1_{i}", "chr1", i) for i in range(1, 11)),
            *(Gene("D", f"D2_{i}", "chr2", i) for i in range(1, 11)),
        ]
    )
    hub_blocks = [
        make_block(wgd_panel, "O", "D", "chr", "chr1", [(f"O_{i}", f"D1_{i}") for i in range(1, 11)]),
        make_block(wgd_panel, "O", "D", "chr", "chr2", [(f"O_{i}", f"D2_{i}") for i in range(1, 11)]),
    ]
    hub_model = ColumnModel(
        hub_blocks,
        wgd_panel,
        allow_copies=True,
        copy_genomes={"D"},
    )
    assert hub_model.gene_column[("D", "D1_5")] == hub_model.gene_column[("D", "D2_5")]
    assert hub_model.audit["single_copy_hub_accepted"] == 10


def test_column_model_order_invariance_and_cross_column_block_handling():
    """
    1. ColumnModel partitions are invariant to arbitrary permutations of input blocks and anchors.
    2. build_profiles & _block_sequence explicitly handle anchors whose two ends sit in distinct columns
       instead of reading gene1 alone and fabricating mismatched Level hits.
    """
    import random
    from pancake.multigenome.profile import ColumnModel, _block_sequence, build_profiles

    panel = Panel(
        Gene(g, f"{g}_{i}", "chr1", i)
        for g in ("G1", "G2", "G3")
        for i in range(1, 21)
    )
    blocks = [
        make_block(panel, "G1", "G2", "chr1", "chr1", [(f"G1_{i}", f"G2_{i}") for i in range(1, 11)]),
        make_block(panel, "G2", "G3", "chr1", "chr1", [(f"G2_{i}", f"G3_{i}") for i in range(1, 11)]),
        make_block(panel, "G1", "G3", "chr1", "chr1", [(f"G1_{i}", f"G3_{i}") for i in range(1, 11)]),
        make_block(panel, "G1", "G2", "chr1", "chr1", [(f"G1_{i}", f"G2_{i}") for i in range(11, 21)]),
        make_block(panel, "G2", "G3", "chr1", "chr1", [(f"G2_{i}", f"G3_{i}") for i in range(11, 21)]),
        # Weak cross-region bridge between the two 10-gene blocks
        make_block(panel, "G1", "G3", "chr1", "chr1", [("G1_3", "G3_15"), ("G1_4", "G3_16")]),
    ]

    def _partition_signature(m: ColumnModel) -> set[frozenset]:
        return {
            frozenset(g for ms in col.members.values() for g in ms)
            for col in m.columns.values()
        }

    ref_model = ColumnModel(blocks, panel, allow_copies=True, copy_genomes={"G1", "G2", "G3"})
    ref_part = _partition_signature(ref_model)
    rng = random.Random(42)
    for _ in range(10):
        shuffled = list(blocks)
        rng.shuffle(shuffled)
        m = ColumnModel(shuffled, panel, allow_copies=True, copy_genomes={"G1", "G2", "G3"})
        assert _partition_signature(m) == ref_part

    # Cross-column block: rejected by copy_conflicting_anchor (allow_copies=False) so gene1/gene2
    # stay in distinct columns. build_profiles must flag cross_column_block instead of reading gene1 alone!
    b_cross = make_block(
        panel, "G1", "G2", "chr1", "chr1",
        [(f"G1_{i}", f"G2_{i + 10}") for i in range(1, 9)],
    )
    strict_model = ColumnModel([*blocks[:5], b_cross], panel, allow_copies=False)
    assert _block_sequence(b_cross, panel, strict_model) is None
    profs, prof_conflicts = build_profiles([*blocks[:5], b_cross], panel, strict_model, min_block_anchors=8)
    assert any(c["type"] == "cross_column_block" and c["block_id"] == b_cross.block_id for c in prof_conflicts)
    # Every level emitted across all profiles has hits strictly inside its profile's columns
    for prof in profs:
        col_set = set(prof.columns)
        for lvl in prof.levels:
            assert all(col in col_set for col, _ in lvl.hits)
