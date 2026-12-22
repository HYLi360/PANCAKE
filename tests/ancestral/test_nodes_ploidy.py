#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for ploidy-annotated per-node reconstruction (§2.6 rule 1)."""

import pandas as pd

from pancake.ancestral.nodes import reconstruct_nodes, write_node_reports


def test_wgd_annotation_recovers_pre_wgd_root_counts():
    tree = "((Sp1:1)Sp1_preWGD:1,(Sp2:1)Sp2_preWGD:1)Root;"
    rows = [
        {
            "genome": genome,
            "chromosome": f"{fam}_{idx}",
            "family_id": fam,
            "start_order": 1,
            "status": "present",
        }
        for genome in ("Sp1", "Sp2")
        for fam in ("F1", "F2", "F3", "F4")
        for idx in (1, 2)
    ]
    plain = reconstruct_nodes(tree, segments_rows=rows)
    assert plain.nodes["Root"].copy_counts == {f"F{i}": 2 for i in range(1, 5)}
    assert not [e for e in plain.events if e.kind == "wgd"]

    ann = reconstruct_nodes(tree, segments_rows=rows, wgd_annotations=["Sp1", "Sp2"])
    assert ann.nodes["Root"].copy_counts == {f"F{i}": 1 for i in range(1, 5)}
    assert [(e.parent, e.child) for e in ann.events if e.kind == "wgd"] == [
        ("Sp1_preWGD", "Sp1"),
        ("Sp2_preWGD", "Sp2"),
    ]
    assert {name: st.multiplicity for name, st in ann.nodes.items()} == {
        "Root": 1,
        "Sp1_preWGD": 1,
        "Sp1": 2,
        "Sp2_preWGD": 1,
        "Sp2": 2,
    }


def test_annotation_never_invents_copies_beyond_the_subtree():
    tree = "((L1:1,L2:1)A:1)R;"
    for observed in (1, 2, 3, 4, 5):
        rows = [
            {
                "genome": genome,
                "chromosome": f"c{index}",
                "family_id": "F",
                "start_order": 1,
                "status": "present",
            }
            for genome in ("L1", "L2")
            for index in range(observed)
        ]
        result = reconstruct_nodes(tree, segments_rows=rows, wgd_annotations=["A"])
        assert result.nodes["A"].copy_counts.get("F", 0) == observed
        assert [event.kind for event in result.events] == ["wgd"]

    stacked_rows = [
        {
            "genome": genome,
            "chromosome": f"c{index}",
            "family_id": "F",
            "start_order": 1,
            "status": "present",
        }
        for genome in ("L1", "L2")
        for index in range(4)
    ]
    stacked = reconstruct_nodes(
        "(((L1:1,L2:1)B:1)A:1)R;", segments_rows=stacked_rows, wgd_annotations=["A", "B"]
    )
    assert stacked.nodes["R"].copy_counts["F"] == 1
    assert stacked.nodes["A"].copy_counts["F"] == 2
    assert stacked.nodes["B"].copy_counts["F"] == 4


def test_unknown_annotation_names_are_reported_not_swallowed():
    rows = [
        {"genome": "L1", "chromosome": "c1", "family_id": "F", "start_order": 1, "status": "present"},
        {"genome": "L2", "chromosome": "c1", "family_id": "F", "start_order": 1, "status": "present"},
    ]
    result = reconstruct_nodes(
        "((L1:1,L2:1)A:1)R;", segments_rows=rows, wgd_annotations=["A", "NotANode"]
    )
    assert result.unused_annotations == ["NotANode"]
    assert result.nodes["A"].multiplicity == 2
    assert [event.kind for event in result.events] == ["wgd"]

    clean = reconstruct_nodes("((L1:1,L2:1)A:1)R;", segments_rows=rows, wgd_annotations=["A"])
    assert clean.unused_annotations == []


def test_ploidy_multiple_reaches_the_ancestors_table(tmp_path):
    rows = [
        {"genome": genome, "chromosome": f"c{index}", "family_id": "F", "start_order": 1, "status": "present"}
        for genome in ("L1", "L2")
        for index in range(2)
    ]
    result = reconstruct_nodes("((L1:1,L2:1)A:1)R;", segments_rows=rows, wgd_annotations=["A"])
    written = write_node_reports(result, tmp_path / "nodes")
    ancestors = pd.read_csv(written[0], sep="\t")
    multiples = dict(ancestors.groupby("ancestor_node")["ploidy_multiple"].first())
    assert multiples == {"A": 2, "L1": 1, "L2": 1, "R": 1}
