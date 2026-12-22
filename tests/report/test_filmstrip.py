#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for the event-choreographed filmstrip module."""

from __future__ import annotations

import json
import re
import shutil
import subprocess
from pathlib import Path

import pytest

from pancake.report.choreography import build_filmstrip_storyboard
from pancake.report.filmstrip import (
    payload_from_report,
    render_filmstrip,
    write_filmstrip_html,
)


def _make_node(
    node_id: str,
    chroms: list[tuple[str, list[tuple[str, str, int, str]]]],
    *,
    kind: str = "internal",
    multiplicity: int = 1,
) -> dict:
    """Build a minimal window.KARYO node dictionary.

    Each chromosome is ``(chr_id, [(msu_id, color_key, span, orientation), ...])``.
    """
    chr_dicts = []
    for chr_id, specs in chroms:
        blocks = []
        cursor = 1
        for msu, ck, span, ori in specs:
            blocks.append({
                "msu_id": msu,
                "color_key": ck,
                "start": cursor,
                "end": cursor + span - 1,
                "n_columns": span,
                "status": "present",
                "orientation": ori,
            })
            cursor += span
        chr_dicts.append({
            "chr_id": chr_id,
            "total_span": max(1, cursor - 1),
            "msu_order": [s[0] for s in specs],
            "blocks": blocks,
            "telomere_left": "present",
            "telomere_right": "present",
        })
    return {
        "node_id": node_id,
        "label": node_id,
        "kind": kind,
        "multiplicity": multiplicity,
        "n_chromosomes": len(chr_dicts),
        "n_msus": sum(len(c["msu_order"]) for c in chr_dicts),
        "chromosomes": chr_dicts,
    }


def _wrap_payload(nodes: dict, branches: list[dict]) -> dict:
    return {
        "dataset": "synthetic_filmstrip",
        "run_id": "test001",
        "root": next(iter(nodes)),
        "key_colors": {"A01": "#d62728", "A02": "#1f77b4", "A03": "#2ca02c"},
        "color_frames": {"primary": {}},
        "color_frame_palettes": {"primary": {"A01": "#d62728", "A02": "#1f77b4", "A03": "#2ca02c"}},
        "nodes": nodes,
        "branches": branches,
    }


def test_single_block_and_multi_block_inversions_produce_rigid_rotation_steps() -> None:
    # Single-block inversion of B2 in [B1, B2, B3]
    p_node = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 120, "+"), ("B3", "A01", 100, "+")])])
    c_node = _make_node("C", [("C_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 120, "-"), ("B3", "A01", 100, "+")])])
    branch = {
        "parent": "P",
        "child": "C",
        "summary_label": "1 INV",
        "coupled_summary_label": "1 INV",
        "events": [{
            "kind": "inversion",
            "families": ["B1", "B2", "B3"],
            "detail": "2-break inversion: B1:t~B2:h + B2:t~B3:h -> B1:t~B2:t + B2:h~B3:h",
        }],
    }
    sb = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [branch]))
    sc = sb["scenes"][0]
    assert [s["kind"] for s in sc["steps"]] == ["inversion"]
    choreo = sc["steps"][0]["choreo"]
    assert choreo["is_single_block"] is True
    assert len(choreo["mid_uids"]) == 1
    # Final state has B2 oriented '-'
    end_blocks = sc["states"][-1]["chromosomes"][0]["blocks"]
    assert [(b["msu_id"], b["ori"]) for b in end_blocks] == [("B1", "+"), ("B2", "-"), ("B3", "+")]

    # Multi-block inversion of [B2, B3] in [B1, B2, B3, B4]
    p2 = _make_node("P", [("P_C01", [("B1", "A01", 80, "+"), ("B2", "A01", 90, "+"), ("B3", "A02", 110, "+"), ("B4", "A02", 80, "+")])])
    c2 = _make_node("C", [("C_C01", [("B1", "A01", 80, "+"), ("B3", "A02", 110, "-"), ("B2", "A01", 90, "-"), ("B4", "A02", 80, "+")])])
    b2 = {
        "parent": "P",
        "child": "C",
        "events": [{
            "kind": "inversion",
            "families": ["B1", "B2", "B3", "B4"],
            "detail": "2-break inversion: B1:t~B2:h + B3:t~B4:h -> B1:t~B3:t + B2:h~B4:h",
        }],
    }
    sb2 = build_filmstrip_storyboard(_wrap_payload({"P": p2, "C": c2}, [b2]))
    sc2 = sb2["scenes"][0]
    assert [s["kind"] for s in sc2["steps"]] == ["inversion"]
    assert sc2["steps"][0]["choreo"]["is_single_block"] is False
    assert len(sc2["steps"][0]["choreo"]["mid_uids"]) == 2
    end2 = sc2["states"][-1]["chromosomes"][0]["blocks"]
    assert [(b["msu_id"], b["ori"]) for b in end2] == [("B1", "+"), ("B3", "-"), ("B2", "-"), ("B4", "+")]


def test_rct_direct_and_antiparallel_arm_exchange() -> None:
    # Direct arm swap: [B1, B2] x [B3, B4] -> [B1, B4] + [B3, B2]
    p_node = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 120, "+")]),
        ("P_C02", [("B3", "A02", 100, "+"), ("B4", "A02", 110, "+")]),
    ])
    c_node = _make_node("C", [
        ("C_C01", [("B1", "A01", 100, "+"), ("B4", "A02", 110, "+")]),
        ("C_C02", [("B3", "A02", 100, "+"), ("B2", "A01", 120, "+")]),
    ])
    branch = {
        "parent": "P",
        "child": "C",
        "events": [{
            "kind": "rct",
            "families": ["B1", "B2", "B3", "B4"],
            "detail": "2-break rct: B1:t~B2:h + B3:t~B4:h -> B1:t~B4:h + B3:t~B2:h",
        }],
    }
    sb = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [branch]))
    sc = sb["scenes"][0]
    assert [s["kind"] for s in sc["steps"]] == ["rct"]
    assert sc["steps"][0]["choreo"]["flip_b_synapsis"] is False

    # Antiparallel arm swap requiring Chr B 180-degree synapsis alignment:
    # [B1, B2] x [B3, B4] -> [B1, -B3] + [-B4, B2]
    c_anti = _make_node("C", [
        ("C_C01", [("B1", "A01", 100, "+"), ("B3", "A02", 100, "-")]),
        ("C_C02", [("B4", "A02", 110, "-"), ("B2", "A01", 120, "+")]),
    ])
    b_anti = {
        "parent": "P",
        "child": "C",
        "events": [{
            "kind": "rct",
            "families": ["B1", "B2", "B3", "B4"],
            "detail": "2-break rct: B1:t~B2:h + B3:t~B4:h -> B1:t~B3:t + B4:h~B2:h",
        }],
    }
    sb_anti = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_anti}, [b_anti]))
    sc_anti = sb_anti["scenes"][0]
    assert [s["kind"] for s in sc_anti["steps"]] == ["rct"]
    assert sc_anti["steps"][0]["choreo"]["flip_b_synapsis"] is True


def test_eej_and_reverse_strand_canonicalization_keep_untouched_chroms_still() -> None:
    # Chr 1 untouched (stored reversed in child FASTA!), Chr 2 + Chr 3 fuse via EEJ
    p_node = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")]),
        ("P_C02", [("B3", "A02", 100, "+"), ("B4", "A02", 100, "+")]),
        ("P_C03", [("B5", "A03", 100, "+")]),
    ])
    c_node = _make_node("C", [
        # Reverse-complemented Chr 1 in child assembly
        ("chr_rev", [("B2", "A01", 100, "-"), ("B1", "A01", 100, "-")]),
        ("chr_fused", [("B3", "A02", 100, "+"), ("B4", "A02", 100, "+"), ("B5", "A03", 100, "+")]),
    ], kind="leaf")
    branch = {
        "parent": "P",
        "child": "C",
        "events": [{
            "kind": "fusion",
            "families": ["B4", "B5"],
            "detail": "new directed join B4:t~B5:h",
            "evidence": {"its_scar": "present", "mechanism_hint": "eej_supported"},
        }],
    }
    sb = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [branch]))
    sc = sb["scenes"][0]
    assert [s["kind"] for s in sc["steps"]] == ["eej"]
    # Chr 1 stays in slot 0 and was strand-aligned to match parent (no fake flip!)
    end_c0 = sc["states"][-1]["chromosomes"][0]
    assert end_c0["chr_id"] == "chr_rev"
    assert end_c0["display_reversed"] is True
    assert [(b["msu_id"], b["ori"]) for b in end_c0["blocks"]] == [("B1", "+"), ("B2", "+")]


def test_tiny_leaf_micro_run_does_not_steal_primary_block_uid() -> None:
    """A small interleaved leaf fragment of B22 must not steal the primary B22 UID."""
    p_node = _make_node("P", [(
        "P_C01",
        [
            ("B02", "A01", 1600, "+"),
            ("B12", "A01", 700, "+"),
            ("B35", "A02", 210, "+"),
            ("B22", "A02", 480, "+"),
            ("B36", "A03", 220, "+"),
            ("B28", "A03", 420, "+"),
        ],
    )])
    # Leaf has a tiny 19-gene B22 micro-fragment near the top AND the main 481-gene B22 between B35 and B36
    c_node = _make_node("C", [(
        "chr5",
        [
            ("B02", "A01", 212, "+"),
            ("B22", "A02", 19, "+"),
            ("B02", "A01", 1648, "+"),
            ("B12", "A01", 716, "+"),
            ("B35", "A02", 213, "+"),
            ("B22", "A02", 481, "+"),
            ("B36", "A03", 219, "+"),
            ("B28", "A03", 426, "+"),
        ],
    )], kind="leaf")
    sb = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [{"parent": "P", "child": "C", "events": []}]))
    sc = sb["scenes"][0]
    p_blocks = {b["msu_id"]: b["uid"] for b in sc["states"][0]["chromosomes"][0]["blocks"]}
    c_blocks = sc["states"][-1]["chromosomes"][0]["blocks"]
    # The main 1648-gene B02 (index 2) and 481-gene B22 (index 5) must retain the parent UIDs!
    assert c_blocks[2]["uid"] == p_blocks["B02"]
    assert c_blocks[5]["uid"] == p_blocks["B22"]
    # The tiny fragments get fresh UIDs instead of pulling the main blocks out of order
    assert c_blocks[0]["uid"] != p_blocks["B02"]
    assert c_blocks[1]["uid"] != p_blocks["B22"]
    # And they carry explicit split-segment provenance pointing back to their parent UIDs
    assert c_blocks[0]["parent_uid"] == p_blocks["B02"]
    assert c_blocks[0]["origin"] == "split_segment"
    assert c_blocks[1]["parent_uid"] == p_blocks["B22"]
    assert c_blocks[1]["origin"] == "split_segment"
    # Same-chromosome boundary sub-runs produce ALIGN (not COMPLEX)
    assert sc["steps"][-1]["short_label"] == "ALIGN"


def test_dcj_multi_block_terminal_inv_nci_urta_and_excision() -> None:
    """DCJ compiler emits atomic terminal INV, NCI, uRTA, and EXC instead of FIS+FUS chains."""
    # 1. Multi-block terminal inversion: [B1+, B2+, B3+] -> [B1+, B3-, B2-]
    p_inv = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+"), ("B3", "A01", 100, "+")])])
    c_inv = _make_node("C", [("C_C01", [("B1", "A01", 100, "+"), ("B3", "A01", 100, "-"), ("B2", "A01", 100, "-")])])
    b_inv = {
        "parent": "P", "child": "C",
        "events": [
            {"kind": "fission", "families": ["B1", "B2"], "detail": "broken directed join B1:t~B2:h"},
            {"kind": "fusion", "families": ["B1", "B3"], "detail": "new directed join B1:t~B3:t"},
        ],
    }
    sc_inv = build_filmstrip_storyboard(_wrap_payload({"P": p_inv, "C": c_inv}, [b_inv]))["scenes"][0]
    assert [s["kind"] for s in sc_inv["steps"]] == ["inversion"]
    assert sc_inv["steps"][0]["choreo"]["is_terminal"] is True
    assert len(sc_inv["steps"][0]["choreo"]["mid_uids"]) == 2

    # 2. Nested Chromosome Insertion (NCI): [B3+, B4+] inserts into [B1+, B2+]
    p_nci = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")]),
        ("P_C02", [("B3", "A02", 80, "+"), ("B4", "A02", 80, "+")]),
    ])
    c_nci = _make_node("C", [
        ("C_C01", [("B1", "A01", 100, "+"), ("B3", "A02", 80, "+"), ("B4", "A02", 80, "+"), ("B2", "A01", 100, "+")]),
    ])
    b_nci = {
        "parent": "P", "child": "C",
        "events": [
            {"kind": "fission", "families": ["B1", "B2"], "detail": "broken directed join B1:t~B2:h"},
            {"kind": "fusion", "families": ["B1", "B3"], "detail": "new directed join B1:t~B3:h"},
            {"kind": "fusion", "families": ["B2", "B4"], "detail": "new directed join B4:t~B2:h"},
        ],
    }
    sc_nci = build_filmstrip_storyboard(_wrap_payload({"P": p_nci, "C": c_nci}, [b_nci]))["scenes"][0]
    assert [s["kind"] for s in sc_nci["steps"]] == ["nci"]

    # 3. Unbalanced / Terminal Translocation (uRTA): [B1+, B2+] + [B3+] -> [B2+] + [B1+, B3+]
    p_ut = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")]),
        ("P_C02", [("B3", "A02", 100, "+")]),
    ])
    c_ut = _make_node("C", [
        ("C_C01", [("B2", "A01", 100, "+")]),
        ("C_C02", [("B1", "A01", 100, "+"), ("B3", "A02", 100, "+")]),
    ])
    b_ut = {
        "parent": "P", "child": "C",
        "events": [
            {"kind": "fission", "families": ["B1", "B2"], "detail": "broken directed join B1:t~B2:h"},
            {"kind": "fusion", "families": ["B1", "B3"], "detail": "new directed join B1:t~B3:h"},
        ],
    }
    sc_ut = build_filmstrip_storyboard(_wrap_payload({"P": p_ut, "C": c_ut}, [b_ut]))["scenes"][0]
    assert [s["kind"] for s in sc_ut["steps"]] == ["translocation"]
    assert sc_ut["steps"][0]["short_label"] == "uRTA"

    # 4. Segment Excision (EXC): [B1+, B2+, B3+] -> [B1+, B3+] + [B2+]
    p_ex = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A02", 80, "+"), ("B3", "A01", 100, "+")])])
    c_ex = _make_node("C", [
        ("C_C01", [("B1", "A01", 100, "+"), ("B3", "A01", 100, "+")]),
        ("C_C02", [("B2", "A02", 80, "+")]),
    ])
    b_ex = {
        "parent": "P", "child": "C",
        "events": [
            {"kind": "fission", "families": ["B1", "B2"], "detail": "broken directed join B1:t~B2:h"},
            {"kind": "fission", "families": ["B2", "B3"], "detail": "broken directed join B2:t~B3:h"},
            {"kind": "fusion", "families": ["B1", "B3"], "detail": "new directed join B1:t~B3:h"},
        ],
    }
    sc_ex = build_filmstrip_storyboard(_wrap_payload({"P": p_ex, "C": c_ex}, [b_ex]))["scenes"][0]
    assert [s["kind"] for s in sc_ex["steps"]] == ["excision"]


def test_chained_eej_avoids_self_cancelling_double_flip() -> None:
    """Chained EEJs pick gauge orientations aligned with target strand (zero back-and-forth flips)."""
    # Mirrors Brassicaceae N24 -> N25: C1 (5 blocks) joins C2 (2 blocks) at top, then C0 (3 blocks) at bottom of C2
    p_node = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+"), ("B3", "A01", 100, "+")]),
        ("P_C02", [("B6", "A02", 100, "+"), ("B7", "A02", 100, "+"), ("B8", "A02", 100, "+"), ("B9", "A02", 100, "+")]),
        ("P_C03", [("B5", "A03", 100, "+"), ("B4", "A03", 100, "+")]),
    ])
    c_node = _make_node("C", [
        ("C_C01", [
            ("B1", "A01", 100, "+"), ("B2", "A01", 100, "+"), ("B3", "A01", 100, "+"),
            ("B4", "A03", 100, "-"), ("B5", "A03", 100, "-"),
            ("B6", "A02", 100, "+"), ("B7", "A02", 100, "+"), ("B8", "A02", 100, "+"), ("B9", "A02", 100, "+"),
        ]),
    ])
    branch = {
        "parent": "P", "child": "C",
        "events": [
            {"kind": "fusion", "families": ["B5", "B6"], "detail": "new directed join B5:h~B6:h"},
            {"kind": "fusion", "families": ["B3", "B4"], "detail": "new directed join B3:t~B4:t"},
        ],
    }
    sc = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [branch]))["scenes"][0]
    assert [s["kind"] for s in sc["steps"]] == ["eej", "eej"]
    # Verify NO block undergoes >= 2 orientation flips across the branch!
    uid_oris: dict[str, list[str]] = {}
    for st in sc["states"]:
        for ch in st["chromosomes"]:
            for b in ch["blocks"]:
                uid_oris.setdefault(b["uid"], []).append(b["ori"])
    for uid, oris in uid_oris.items():
        n_flips = sum(1 for o1, o2 in zip(oris, oris[1:]) if o1 != o2)
        assert n_flips <= 1, f"Block {uid} self-cancelled its orientation: {oris}"


def test_clade_gain_and_unobserved_leaf_blocks_are_explicitly_labeled() -> None:
    """Blocks absent in parent get GAIN; blocks unobserved in leaf get UNOBS instead of COMPLEX."""
    p_node = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+"), ("B9", "A01", 40, "+")])])
    c_unobs = _make_node("C", [("chr1", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")])], kind="leaf")
    sc_u = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_unobs}, [{"parent": "P", "child": "C", "events": []}]))["scenes"][0]
    assert [s["short_label"] for s in sc_u["steps"]] == ["UNOBS"]

    p_g = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")])])
    c_g = _make_node("C", [("C_C01", [("B1", "A01", 100, "+"), ("B3", "A02", 60, "+"), ("B2", "A01", 100, "+")])])
    sc_g = build_filmstrip_storyboard(_wrap_payload({"P": p_g, "C": c_g}, [{"parent": "P", "child": "C", "events": []}]))["scenes"][0]
    assert [s["kind"] for s in sc_g["steps"]] == ["gain"]
    gain_blk = [b for b in sc_g["states"][-1]["chromosomes"][0]["blocks"] if b["msu_id"] == "B3"][0]
    assert gain_blk["origin"] == "clade_gain"


def test_events_summary_includes_directed_rct_and_inversion() -> None:
    """build_branch_trajectories never labels an RCT or inversion branch as 'conserved'."""
    from pancake.ancestral.events import _classify_directed_coupled_events
    from pancake.ancestral.nodes import BranchEvent

    parent_oriented = [
        [("B1", "+"), ("B2", "+")],
        [("B3", "+"), ("B4", "+")],
        [("B5", "+"), ("B6", "+"), ("B7", "+")],
    ]
    evs = [
        BranchEvent("P", "C", "rct", ["B1", "B2", "B3", "B4"], "2-break rct: B1:t~B2:h + B3:t~B4:h -> B1:t~B4:h + B3:t~B2:h"),
        BranchEvent("P", "C", "fission", ["B5", "B6"], "broken directed join B5:t~B6:h"),
        BranchEvent("P", "C", "fusion", ["B5", "B7"], "new directed join B5:t~B7:t"),
    ]
    coupled, label = _classify_directed_coupled_events(parent_oriented, evs)
    assert sorted(ev["kind"] for ev in coupled) == ["inversion_terminal", "rct"]
    assert label == "1 RCT · 1 INV"


def test_wgd_fission_and_loss_choreography() -> None:
    p_node = _make_node("P", [
        ("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")]),
        ("P_C02", [("B3", "A02", 100, "+")]),
    ])
    c_node = _make_node("C", [
        ("C_C01", [("B1", "A01", 100, "+")]),
        ("C_C02", [("B2", "A01", 100, "+")]),
        ("C_C03", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")]),
    ], multiplicity=2)
    branch = {
        "parent": "P",
        "child": "C",
        "has_wgd": True,
        "events": [
            {"kind": "wgd", "families": ["B1", "B2", "B3"], "detail": "2-fold WGD"},
            {"kind": "fission", "families": ["B1", "B2"], "detail": "broken directed join B1:t~B2:h"},
            {"kind": "family_loss", "families": ["B3"], "detail": "lost B3"},
        ],
    }
    sb = build_filmstrip_storyboard(_wrap_payload({"P": p_node, "C": c_node}, [branch]))
    sc = sb["scenes"][0]
    assert [s["kind"] for s in sc["steps"]] == ["wgd", "fission", "loss"]
    assert sc["states"][1]["n_chromosomes"] == 4  # post-WGD 2x
    assert sc["states"][2]["n_chromosomes"] == 5  # post-fission
    assert sc["states"][3]["n_chromosomes"] == 3  # post-loss of both B3 copies


def test_render_filmstrip_accepts_json_and_is_deterministic(tmp_path: Path) -> None:
    p_node = _make_node("P", [("P_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")])])
    c_node = _make_node("C", [("C_C01", [("B1", "A01", 100, "+"), ("B2", "A01", 100, "+")])])
    payload = _wrap_payload({"P": p_node, "C": c_node}, [{"parent": "P", "child": "C", "events": []}])

    json_in = tmp_path / "karyotype_evolution.json"
    json_in.write_text(json.dumps(payload), encoding="utf-8")
    assert payload_from_report(json_in) == payload

    out1 = tmp_path / "film1.html"
    out2 = tmp_path / "film2.html"
    render_filmstrip(json_in, out1)
    write_filmstrip_html(payload, out2)

    t1 = out1.read_text(encoding="utf-8")
    t2 = out2.read_text(encoding="utf-8")
    assert t1 == t2
    assert "__KARYO_DATA__" not in t1
    assert "__FILMSTRIP_DATA__" not in t1
    assert "window.KARYO =" in t1
    assert "window.FILMSTRIP =" in t1
    assert "Branch Intermediates" in t1


def test_filmstrip_template_js_passes_node_syntax_check(tmp_path: Path) -> None:
    node_bin = shutil.which("node")
    if node_bin is None:
        pytest.skip("node not available in PATH")
    tmpl = Path("pancake/report/templates/filmstrip.html").read_text(encoding="utf-8")
    scripts = re.findall(r"<script>(.*?)</script>", tmpl, re.S)
    assert len(scripts) >= 3
    js_file = tmp_path / "filmstrip_check.js"
    js_file.write_text(scripts[-1], encoding="utf-8")
    proc = subprocess.run([node_bin, "--check", str(js_file)], capture_output=True, text=True)
    assert proc.returncode == 0, proc.stderr
