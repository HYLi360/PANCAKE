#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for Issue D rearrangement typing & fidelity (events.py, nodes.py, choreography.py)."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from pancake.ancestral import (
    KaryotypeConfig,
    directed_adjacencies_from_oriented,
    reconstruct_contiguous_karyotypes,
    reconstruct_directed_nodes,
)
from pancake.ancestral.events import (
    _classify_directed_coupled_events,
    build_branch_trajectories,
)
from pancake.ancestral.nodes import BranchEvent, NodesResult, NodeState
from pancake.ancestral.views import ChromosomeBlock, ChromosomeView, KaryotypeNode
from pancake.report.choreography import build_filmstrip_storyboard
from pancake.sim.tree import TreeNode


def test_one_break_terminal_inversion_classified_and_animated() -> None:
    """Single-block u~v:h -> u~v:t flip is typed as 1-break inversion (not fission+fusion) and animates."""
    tree = "((A:1,B:1)AB:1,C:1)Root;"
    oriented = {
        "A": [[("B1", "+"), ("B2", "-")]],  # B2 flipped in place: B1:t~B2:h -> B1:t~B2:t
        "B": [[("B1", "+"), ("B2", "+")]],
        "C": [[("B1", "+"), ("B2", "+")]],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"B1", "B2"} for g in oriented},
    )
    ab_to_a = [ev for ev in res.events if ev.parent == "AB" and ev.child == "A"]
    assert [ev.kind for ev in ab_to_a] == ["inversion"]
    assert ab_to_a[0].detail.startswith("1-break terminal inversion:")

    coupled, label = _classify_directed_coupled_events(res.nodes["AB"].oriented_chromosomes, ab_to_a)
    assert [ev["kind"] for ev in coupled] == ["inversion_terminal"]
    assert label == "1 INV"

    # Choreography / filmstrip must also parse the 1-break inversion event cleanly
    p_node = {
        "node_id": "AB", "label": "AB", "kind": "internal", "multiplicity": 1,
        "chromosomes": [{
            "chr_id": "AB_C01", "total_span": 200, "msu_order": ["B1", "B2"],
            "telomere_left": "unknown", "telomere_right": "unknown", "centromere_msus": [],
            "blocks": [
                {"msu_id": "B1", "color_key": "A01", "start": 1, "end": 100, "orientation": "+", "status": "present"},
                {"msu_id": "B2", "color_key": "A01", "start": 101, "end": 200, "orientation": "+", "status": "present"},
            ],
        }],
    }
    c_node = {
        "node_id": "A", "label": "A", "kind": "leaf", "multiplicity": 1,
        "chromosomes": [{
            "chr_id": "chr1", "total_span": 200, "msu_order": ["B1", "B2"],
            "telomere_left": "unknown", "telomere_right": "unknown", "centromere_msus": [],
            "blocks": [
                {"msu_id": "B1", "color_key": "A01", "start": 1, "end": 100, "orientation": "+", "status": "present"},
                {"msu_id": "B2", "color_key": "A01", "start": 101, "end": 200, "orientation": "-", "status": "present"},
            ],
        }],
    }
    payload = {
        "dataset": "t", "root": "AB", "tree_newick": "(A:1)AB;",
        "key_colors": {"A01": "#1f77b4"},
        "nodes": {"AB": p_node, "A": c_node},
        "branches": [{
            "parent": "AB", "child": "A",
            "events": [{"kind": ab_to_a[0].kind, "families": ab_to_a[0].families, "detail": ab_to_a[0].detail}],
        }],
    }
    scene = build_filmstrip_storyboard(payload)["scenes"][0]
    assert [step["kind"] for step in scene["steps"]] == ["inversion"]
    assert scene["steps"][0]["choreo"]["is_terminal"] is True


def test_ncf_vs_eej_distinguishes_nested_flanking_and_graph_insertion() -> None:
    """Both physical A_left-B-A_right flanking (grass NCF) and 1L+2G insertion type as NCF; end-to-end stays EEJ."""
    tree = TreeNode.from_newick("((GrassA:1,GrassB:1)CladeG:1,Ref:1)Root;").ensure_node_names()

    # Root has 4 single-block chromosomes [A], [B], [C], [D].
    # CladeG undergoes physical-flanking NCF (A_left - B - A_right) AND clean EEJ (C - D).
    root_state = NodeState(
        "Root", [["A"], ["B"], ["C"], ["D"]], set(),
        {"A": 1, "B": 1, "C": 1, "D": 1}, {"A", "B", "C", "D"}, 1,
        [[("A", "+")], [("B", "+")], [("C", "+")], [("D", "+")]],
        set(), set(), [],
    )
    cladeg_adjs = directed_adjacencies_from_oriented({"g": [[("A", "+"), ("B", "+")], [("C", "+"), ("D", "+")]]})["g"]
    cladeg_state = NodeState(
        "CladeG", [["A", "B"], ["C", "D"]], {frozenset(("A", "B")), frozenset(("C", "D"))},
        {"A": 1, "B": 1, "C": 1, "D": 1}, {"A", "B", "C", "D"}, 1,
        [[("A", "+"), ("B", "+")], [("C", "+"), ("D", "+")]],
        cladeg_adjs, cladeg_adjs, [],
    )
    events = [
        BranchEvent("Root", "CladeG", "fusion", ["A", "B"], "new directed join A:t~B:h"),
        BranchEvent("Root", "CladeG", "fusion", ["C", "D"], "new directed join C:t~D:h"),
    ]
    nodes_result = NodesResult(
        "Root",
        {"Root": root_state, "CladeG": cladeg_state, "GrassA": cladeg_state, "GrassB": cladeg_state, "Ref": root_state},
        events,
    )

    def _leaf_ncf_node(name: str) -> KaryotypeNode:
        return KaryotypeNode(
            name, name, "leaf",
            [
                ChromosomeView(
                    "chr1",
                    [
                        ChromosomeBlock("A", "A01", 1, 80, n_columns=80, orientation="+"),
                        ChromosomeBlock("B", "A02", 81, 180, n_columns=100, orientation="+"),
                        ChromosomeBlock("A", "A01", 181, 260, n_columns=80, orientation="+"),
                    ],
                    260, ["A", "B"],
                ),
                ChromosomeView(
                    "chr2",
                    [
                        ChromosomeBlock("C", "A03", 1, 100, n_columns=100, orientation="+"),
                        ChromosomeBlock("D", "A04", 101, 200, n_columns=100, orientation="+"),
                    ],
                    200, ["C", "D"],
                ),
            ],
        )

    karyo_nodes = {
        "Root": KaryotypeNode("Root", "Root", "root", [
            ChromosomeView("R1", [ChromosomeBlock("A", "A01", 1, 160, 160)], 160, ["A"]),
            ChromosomeView("R2", [ChromosomeBlock("B", "A02", 1, 100, 100)], 100, ["B"]),
            ChromosomeView("R3", [ChromosomeBlock("C", "A03", 1, 100, 100)], 100, ["C"]),
            ChromosomeView("R4", [ChromosomeBlock("D", "A04", 1, 100, 100)], 100, ["D"]),
        ]),
        "CladeG": KaryotypeNode("CladeG", "CladeG", "internal", [
            ChromosomeView("G1", [ChromosomeBlock("A", "A01", 1, 160, 160), ChromosomeBlock("B", "A02", 161, 260, 100)], 260, ["A", "B"]),
            ChromosomeView("G2", [ChromosomeBlock("C", "A03", 1, 100, 100), ChromosomeBlock("D", "A04", 101, 200, 100)], 200, ["C", "D"]),
        ]),
        "GrassA": _leaf_ncf_node("GrassA"),
        "GrassB": _leaf_ncf_node("GrassB"),
        "Ref": KaryotypeNode("Ref", "Ref", "leaf", []),
    }
    node_msu_lists = {nid: [cv.msu_order for cv in kn.chromosomes] for nid, kn in karyo_nodes.items()}
    branches = build_branch_trajectories(
        tree, nodes_result, karyo_nodes, node_msu_lists,
        {"A": 160, "B": 100, "C": 100, "D": 100},
        {"A": "A01", "B": "A02", "C": "A03", "D": "A04"},
        {}, {"loaded": False}, include_intermediates=False,
    )
    br = next(b for b in branches if b.parent == "Root" and b.child == "CladeG")
    kinds = sorted(ev["kind"] for ev in br.coupled_events)
    assert kinds == ["eej", "ncf"]
    ncf_ev = next(ev for ev in br.coupled_events if ev["kind"] == "ncf")
    assert ncf_ev["detection_mode"] == "physical_flanking"
    assert ncf_ev["outer_blocks"] == ["A"]
    assert ncf_ev["inner_blocks"] == ["B"]
    assert "1 NCF" in br.coupled_summary_label and "1 EEJ" in br.coupled_summary_label
    ab_raw = next(ev for ev in br.events if ev["families"] == ["A", "B"])
    assert ab_raw["evidence"]["mechanism_hint"] == "ncf_flanking_supported"

    # Also test graph-level 1L + 2G NCF: [A1, A2] split + [B1] inserted between them
    p_ori = [[("A1", "+"), ("A2", "+")], [("B1", "+")]]
    graph_evs = [
        BranchEvent("P", "C", "fission", ["A1", "A2"], "broken directed join A1:t~A2:h"),
        BranchEvent("P", "C", "fusion", ["A1", "B1"], "new directed join A1:t~B1:h"),
        BranchEvent("P", "C", "fusion", ["A2", "B1"], "new directed join B1:t~A2:h"),
    ]
    g_coupled, g_label = _classify_directed_coupled_events(p_ori, graph_evs)
    assert [ev["kind"] for ev in g_coupled] == ["ncf"]
    assert g_coupled[0]["detection_mode"] == "directed_graph"
    assert g_label == "1 NCF"


def test_intra_clsb_single_leaf_private_fission_audit(tmp_path: Path) -> None:
    """CLSB merges across a single-leaf fission, yet events.py still audits that leaf's private fission."""
    run_dir = tmp_path / "mg_clsb_fission"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1,Out:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_clsb_fission", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    rows = []

    def add(aid: str, g: str, c: str, s: int, e: int, nc: int = 50) -> None:
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "orientation": "+", "unit_status": "segment",
        })

    # G1, G2, G3, Out keep A+B intact on c1; ONLY G4 splits A (c1) and B (c2).
    for g in ("G1", "G2", "G3", "Out"):
        add("A1", g, "c1", 1, 50)
        add("A2", g, "c1", 51, 100)
        add("B1", g, "c1", 101, 150)
        add("B2", g, "c1", 151, 200)
    add("A1", "G4", "c1", 1, 50)
    add("A2", "G4", "c1", 51, 100)
    add("B1", "G4", "c2", 1, 50)
    add("B2", "G4", "c2", 51, 100)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=True),
    )
    assert len(res.msus) == 1
    br_g4 = next(b for b in res.branches if b.child == "G4")
    assert br_g4.n_fissions == 1
    assert any(ev.get("subtype") == "intra_clsb_leaf_fission" for ev in br_g4.events)
    assert any(ev["kind"] == "fission_intra_block" for ev in br_g4.coupled_events)
    assert "-1 FIS" in br_g4.summary_label

    # Non-split siblings must have zero false intra-block fissions
    for clean_leaf in ("G1", "G2", "G3"):
        br = next(b for b in res.branches if b.child == clean_leaf)
        assert br.n_fissions == 0
        assert not any(ev.get("subtype") == "intra_clsb_leaf_fission" for ev in br.events)

    # Scaffold leaves must not convert scaffold breaks into biological intra-CLSB fissions
    res_scaf = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(
            min_block_columns=80, min_locus_columns=30, clsb_merge=True,
            scaffold_genomes=("G4",),
        ),
    )
    br_g4_scaf = next(b for b in res_scaf.branches if b.child == "G4")
    assert not any(ev.get("subtype") == "intra_clsb_leaf_fission" for ev in br_g4_scaf.events)


def test_internal_node_inversion_polarity_and_unpolarized_oscillation_damping() -> None:
    """Polarized internal-node M2 inversion stays intact (Dasyuridae); unpolarized ties stay open & damp."""
    # Case 1 (Deakin 2013 Dasyuridae M2): Eometatheria has B08+ B05- B15- B11- B09-;
    # Sha has B08+ B15+ B11+ B05+ B09- (B11 matches parent relative sign with B15 & B05);
    # Scr has B08+ B15+ B11- B05+ B09- (B11 inverted in place).
    tree = "(((Sha:1,Scr:1)Dasy:1,(Dgl:1,Meu:1)Other:1)Eom:1,Out:1)Root;"
    anc_m2 = [("B08", "+"), ("B05", "-"), ("B15", "-"), ("B11", "-"), ("B09", "-")]
    oriented = {
        "Sha": [[("B08", "+"), ("B15", "+"), ("B11", "+"), ("B05", "+"), ("B09", "-")]],
        "Scr": [[("B08", "+"), ("B15", "+"), ("B11", "-"), ("B05", "+"), ("B09", "-")]],
        "Dgl": [anc_m2],
        "Meu": [anc_m2],
        "Out": [anc_m2],
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_families={g: {"B08", "B05", "B15", "B11", "B09"} for g in oriented},
    )
    # Dasyuridae must NOT shatter M2 into 3 CARs!
    assert len(res.nodes["Dasy"].chromosomes) == 1
    assert set(res.nodes["Dasy"].chromosomes[0]) == {"B08", "B05", "B15", "B11", "B09"}
    dasy_to_sha = [ev for ev in res.events if ev.parent == "Dasy" and ev.child == "Sha"]
    dasy_to_scr = [ev for ev in res.events if ev.parent == "Dasy" and ev.child == "Scr"]
    assert dasy_to_sha == []
    assert [ev.kind for ev in dasy_to_scr] == ["inversion"]

    # Case 2 (Unpolarized symmetric tie — Hard Rule #7): parent has B11 disconnected (no sign polarization);
    # nodes.py keeps the tie open AND events.py damps the resulting child re-fusion oscillation.
    tree2 = TreeNode.from_newick("((C1:1,C2:1)Mid:1,Out:1)Root;").ensure_node_names()
    p_st = NodeState(
        "Root", [["U", "M", "V"]], {frozenset(("U", "M")), frozenset(("M", "V"))},
        {"U": 1, "M": 1, "V": 1}, {"U", "M", "V"}, 1,
        [[("U", "+"), ("M", "+"), ("V", "+")]], set(), set(), [],
    )
    mid_st = NodeState(
        "Mid", [["U"], ["M"], ["V"]], set(),
        {"U": 1, "M": 1, "V": 1}, {"U", "M", "V"}, 1,
        [[("U", "+")], [("M", "+")], [("V", "+")]], set(), set(), [],
    )
    c1_st = NodeState(
        "C1", [["U", "M", "V"]], {frozenset(("U", "M")), frozenset(("M", "V"))},
        {"U": 1, "M": 1, "V": 1}, {"U", "M", "V"}, 1,
        [[("U", "+"), ("M", "+"), ("V", "+")]], set(), set(), [],
    )
    c2_st = NodeState(
        "C2", [["U", "M", "V"]], {frozenset(("U", "M")), frozenset(("M", "V"))},
        {"U": 1, "M": 1, "V": 1}, {"U", "M", "V"}, 1,
        [[("U", "+"), ("M", "-"), ("V", "+")]], set(), set(), [],
    )
    osc_evs = [
        BranchEvent("Root", "Mid", "fission", ["M", "U"], "broken directed join U:t~M:h"),
        BranchEvent("Root", "Mid", "fission", ["M", "V"], "broken directed join M:t~V:h"),
        BranchEvent("Mid", "C1", "fusion", ["M", "U"], "new directed join U:t~M:h"),
        BranchEvent("Mid", "C1", "fusion", ["M", "V"], "new directed join M:t~V:h"),
        BranchEvent("Mid", "C2", "fusion", ["M", "U"], "new directed join U:t~M:t"),
        BranchEvent("Mid", "C2", "fusion", ["M", "V"], "new directed join M:h~V:h"),
    ]
    nr2 = NodesResult("Root", {"Root": p_st, "Mid": mid_st, "C1": c1_st, "C2": c2_st, "Out": p_st}, osc_evs)
    kns = {
        nid: KaryotypeNode(nid, nid, "leaf" if nid in ("C1", "C2", "Out") else "internal", [])
        for nid in nr2.nodes
    }
    branches = build_branch_trajectories(
        tree2, nr2, kns,
        {nid: st.chromosomes for nid, st in nr2.nodes.items()},
        {"U": 100, "M": 100, "V": 100}, {"U": "A1", "M": "A1", "V": "A1"},
        {}, {"loaded": False}, include_intermediates=False,
    )
    for child_name in ("C1", "C2"):
        br = next(b for b in branches if b.parent == "Mid" and b.child == child_name)
        assert br.n_fusions == 0
        assert all(ev.get("oscillation_damped") is True for ev in br.events)
        assert not any(ce["kind"] == "eej" for ce in br.coupled_events)
        assert any(ce["kind"] == "inversion_ambiguous" for ce in br.coupled_events)


def test_satellite_micro_inversion_contract_annotates_events_and_guards_ncf() -> None:
    """Issue B satellite micro-inversions emit local inversion events and do not trigger false NCFs."""
    tree = TreeNode.from_newick("(LeafA:1,LeafB:1)Root;").ensure_node_names()
    root_st = NodeState(
        "Root", [["B05"], ["B71"]], set(), {"B05": 1, "B71": 1}, {"B05", "B71"}, 1,
        [[("B05", "+")], [("B71", "+")]], set(), set(), [],
    )
    leaf_st = NodeState(
        "LeafA", [["B05", "B71"]], {frozenset(("B05", "B71"))}, {"B05": 1, "B71": 1}, {"B05", "B71"}, 1,
        [[("B05", "+"), ("B71", "-")]], set(), set(), [],
    )
    evs = [BranchEvent("Root", "LeafA", "fusion", ["B05", "B71"], "new directed join B05:t~B71:t")]
    nr = NodesResult("Root", {"Root": root_st, "LeafA": leaf_st, "LeafB": root_st}, evs)
    kns = {
        "Root": KaryotypeNode("Root", "Root", "root", [
            ChromosomeView("R1", [ChromosomeBlock("B05", "A1", 1, 500, 500)], 500, ["B05"]),
            ChromosomeView("R2", [ChromosomeBlock("B71", "A2", 1, 50, 50)], 50, ["B71"]),
        ]),
        "LeafA": KaryotypeNode("LeafA", "LeafA", "leaf", [
            ChromosomeView("Pv03", [
                ChromosomeBlock("B05", "A1", 1, 225, 225, orientation="+"),
                ChromosomeBlock("B71", "A2", 226, 275, 50, orientation="-"),
                ChromosomeBlock("B05", "A1", 276, 500, 225, orientation="+"),
            ], 500, ["B05", "B71"]),
        ]),
        "LeafB": KaryotypeNode("LeafB", "LeafB", "leaf", []),
    }
    sat_invs = {
        "LeafA": [{
            "genome": "LeafA",
            "chromosome": "Pv03",
            "host_block_id": "B05",
            "satellite_block_id": "B71",
            "start_order": 226,
            "end_order": 275,
            "n_columns": 50,
            "orientation": "-",
            "relative_orientation": "inverted",
            "detail": "nested satellite micro-inversion B71 inside B05 on Pv03",
        }],
    }
    branches = build_branch_trajectories(
        tree, nr, kns,
        {"Root": [["B05"], ["B71"]], "LeafA": [["B05", "B71"]], "LeafB": [["B05"], ["B71"]]},
        {"B05": 500, "B71": 50}, {"B05": "A1", "B71": "A2"},
        {}, {"loaded": False}, include_intermediates=False,
        satellite_micro_inversions=sat_invs,
    )
    br = next(b for b in branches if b.child == "LeafA")
    assert any(ev.get("subtype") == "satellite_micro_inversion" for ev in br.events)
    assert any(ce["kind"] == "inversion_satellite" for ce in br.coupled_events)
    # Satellite exclusion prevents B05-B71-B05 from being misclassified as a macro NCF
    assert not any(ce["kind"] == "ncf" for ce in br.coupled_events)
    assert "1 INV" in br.summary_label
