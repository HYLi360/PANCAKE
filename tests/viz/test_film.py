#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Karyotype film strip: node-karyotype parsing + smoke rendering."""

import math
from itertools import combinations
from pathlib import Path

import pytest

from pancake.cli import main
from pancake.sim.engine import Event
from pancake.sim.model import CEN
from pancake.sim.tree import TreeNode
from pancake.sim.writer import write_events_tsv, write_karyotype_tsv
from pancake.viz.tree_film import (
    EDGE_LENGTH,
    LABEL_PAD,
    PANEL_BOX_HEIGHT,
    PANEL_GAP,
    _boxes_overlap,
    _event_label_boxes,
    _layout_radial,
    _panel_box,
    plot_tree_film,
    read_event_labels,
    read_node_karyotypes,
)

NEWICK = "(Sp1:1,Sp2:1)Root:0;"


def _write_nodes(path: Path) -> Path:
    path.write_text("", encoding="utf-8")
    write_karyotype_tsv(
        path, "Root",
        {
            "A": [("A1", "+"), CEN, ("A2", "+"), ("A3", "+")],
            "B": [("B1", "+"), ("B2", "-")],
        },
        keep_markers=True,
    )
    write_karyotype_tsv(
        path, "Sp1",
        {
            "A": [("A1", "+"), ("A2", "-"), ("A3", "+"), ("B1", "+")],
            "B": [("B2", "+"), ("B1", "-")],
        },
        keep_markers=True,
    )
    write_karyotype_tsv(
        path, "Sp2",
        {"A": [("A1", "+"), ("A2", "+")], "B": [("B1", "-"), ("B2", "+")]},
        keep_markers=True,
    )
    return path


def _write_events(path: Path) -> Path:
    write_events_tsv(
        path,
        [
            Event("Root", "Inversion", ["A"], "0-2", "Inverted"),
            Event("Root", "PreWGD", ["A"], "Before WGD", "Split"),
            Event("Sp1", "EEJ", ["A", "B"], "End-End", "Fused; mode=HT"),
            Event("Sp1", "NCF", ["B", "A"], "B:2", "Inserted"),
            Event("Sp1", "NCF", [], "Skipped", "Skipped: no unique pair"),
            Event("Sp2", "WGD", ["A", "B"], "Doubled", "2->4 chromosomes"),
            Event("Sp2", "Fission", ["A"], "A:2", "Split"),
            Event("Sp2", "RCT", ["A", "B"], "A:2|B:3", "Swapped"),
        ],
    )
    return path


def test_read_node_karyotypes_keeps_markers(tmp_path):
    karyos = read_node_karyotypes(_write_nodes(tmp_path / "nodes.tsv"))
    assert karyos["Root"]["A"] == [
        ("A1", "+"), ("^", "+"), ("A2", "+"), ("A3", "+"),
    ]
    assert karyos["Sp1"]["A"][2] == ("A3", "+")


def test_read_event_labels_uses_writer_shape_and_log_order(tmp_path):
    labels = read_event_labels(_write_events(tmp_path / "events.tsv"))
    assert labels == {
        "Root": "A-INV",
        "Sp1": "A,B-EEJ;B,A-NCF",
        "Sp2": "WGD;A-FIS;A,B-RCT",
    }


def test_radial_layout_has_equal_edges_and_clears_every_panel():
    root = TreeNode.from_newick(
        "(((A:1,B:1)AB:1,C:1)ABC:1,(D:1,(E:1,F:1)EF:1)DEF:1)Root:0;"
    )
    nodes = list(root.traverse())
    widths = {id(node): 2.5 + (index % 3) for index, node in enumerate(nodes)}
    pos = _layout_radial(root, widths)

    lengths = [
        math.dist(pos[id(node.parent)], pos[id(node)])
        for node in nodes
        if not node.is_root()
    ]
    assert lengths == pytest.approx([lengths[0]] * len(lengths))
    assert lengths[0] >= EDGE_LENGTH
    for left, right in combinations(nodes, 2):
        lx, ly = pos[id(left)]
        rx, ry = pos[id(right)]
        horizontal = abs(rx - lx) >= (
            (widths[id(left)] + widths[id(right)]) / 2 + PANEL_GAP - 1e-9
        )
        vertical = abs(ry - ly) >= PANEL_BOX_HEIGHT + PANEL_GAP - 1e-9
        assert horizontal or vertical, (left.name, right.name)


def test_radial_layout_reserves_event_label_boxes():
    root = TreeNode.from_newick(NEWICK)
    nodes = list(root.traverse())
    widths = {id(node): 3.0 for node in nodes}
    branch_labels = {
        id(child): "A,B-EEJ;B,C-NCF;C,D-RCT" for child in root.children
    }
    pos = _layout_radial(root, widths, branch_labels)
    boxes = _event_label_boxes(nodes, pos, branch_labels, 7.5)
    panels = [_panel_box(node, pos, widths) for node in nodes]
    for box in boxes.values():
        assert all(not _boxes_overlap(box, panel, LABEL_PAD) for panel in panels)
    left, right = boxes.values()
    assert not _boxes_overlap(left, right, LABEL_PAD)


def test_plot_tree_film_smoke(tmp_path):
    nodes = _write_nodes(tmp_path / "nodes.tsv")
    tree = tmp_path / "tree.nwk"
    tree.write_text(NEWICK + "\n")
    out = plot_tree_film(tree.read_text(), nodes, tmp_path / "film.png")
    assert out.is_file() and out.stat().st_size > 1000
    with_events = plot_tree_film(
        tree.read_text(), nodes, tmp_path / "film_events.png",
        events_path=_write_events(tmp_path / "events.tsv"),
    )
    assert with_events.is_file() and with_events.stat().st_size > 1000


def test_plot_tree_film_requires_every_tree_node(tmp_path):
    nodes = tmp_path / "nodes.tsv"
    nodes.write_text("", encoding="utf-8")
    write_karyotype_tsv(nodes, "Root", {"A": [("A1", "+")]}, keep_markers=True)
    with pytest.raises(ValueError, match="Sp1"):
        plot_tree_film(NEWICK, nodes, tmp_path / "x.png")


def test_plot_tree_film_recentres_and_rejects_unknown_root(tmp_path):
    nodes = _write_nodes(tmp_path / "nodes.tsv")
    tree = tmp_path / "tree.nwk"
    tree.write_text(NEWICK + "\n")
    out = plot_tree_film(
        tree.read_text(), nodes, tmp_path / "film_sp1.png", root_node="Sp1",
        events_path=_write_events(tmp_path / "events.tsv"),
    )
    assert out.is_file() and out.stat().st_size > 1000
    with pytest.raises(ValueError, match="no node named 'Ghost'"):
        plot_tree_film(
            tree.read_text(), nodes, tmp_path / "x.png", root_node="Ghost"
        )


def test_plot_tree_film_with_events_and_cli_film_removed(tmp_path):
    nodes = _write_nodes(tmp_path / "nodes.tsv")
    tree = tmp_path / "tree.nwk"
    tree.write_text(NEWICK + "\n")
    out = plot_tree_film(
        tree.read_text(),
        nodes,
        tmp_path / "api_film.png",
        events_path=_write_events(tmp_path / "events.tsv"),
    )
    assert out.stat().st_size > 1000
    with pytest.raises(SystemExit):
        main(["viz", "film", "--out", str(tmp_path / "cli_film.png")])
