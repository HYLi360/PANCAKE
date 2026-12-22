#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Skeleton (``skeleton="hierarchical"``) mode tests for the multigenome bridge.

The skeleton pass consumes the root view of ``hierarchical_blocks.json`` as a
shared top-down alphabet (the automatable counterpart of a chromosome-like
synteny block protochromosome skeleton).  The contract pinned here:

1. strictly additive — MSU outputs stay byte-identical, the skeleton
   reconstruction rides in ``meta["skeleton"]``;
2. leaf chromosomes are tiled by root-view blocks; loci outside any root
   block stay outside the composition (§0.5);
3. the positive-only outgroup policy and the coupled RCT tiebreak work over
   the block vocabulary with no MSU-keyed evidence attached.
"""

from __future__ import annotations

import copy
import csv
import json
from pathlib import Path

import pytest

from pancake.ancestral import reconstruct_multigenome_karyotypes, write_multigenome_ancestral
from pancake.ancestral.multigenome_bridge import (
    _canonical_directed_join,
    _classify_coupled_branch_events,
)

B1 = "HBaaaa0001"
B2 = "HBbbbb0002"
B3 = "HBcccc0003"
B4 = "HBdddd0004"
G1 = "HBgate0001"
G2 = "HBgate0002"
G3 = "HBgate0003"
G4 = "HBgate0004"
G5 = "HBgate0005"
G6 = "HBgate0006"

_ATOM_FIELDS = [
    "atom_id",
    "instance_id",
    "genome",
    "chromosome",
    "start_order",
    "end_order",
    "n_columns",
    "orientation",
    "copy_id",
    "copy_index",
    "copy_status",
    "copy_slot_id",
    "epoch",
    "epoch_path",
    "copy_model_status",
    "status",
    "unit_status",
    "ambiguity_reasons",
    "repeat_profile_id",
    "column_multiplicity",
    "coordinate_system",
    "column_ids",
    "genes",
]

_TREE = "(Out,(DipA,DipB)In)Root;"


def _add_atom(rows, aid, g, c, s, e, nc):
    rows.append(
        {
            "atom_id": aid,
            "instance_id": f"{aid}_{g}_{c}_{s}",
            "genome": g,
            "chromosome": c,
            "start_order": str(s),
            "end_order": str(e),
            "n_columns": str(nc),
            "orientation": "+",
            "copy_id": "c1",
            "copy_index": "1",
            "copy_status": "single",
            "copy_slot_id": "unknown",
            "epoch": "base",
            "epoch_path": "[]",
            "copy_model_status": "ok",
            "status": "present",
            "unit_status": "segment",
            "ambiguity_reasons": "[]",
            "repeat_profile_id": "",
            "column_multiplicity": "{}",
            "coordinate_system": "gene_order",
            "column_ids": "[]",
            "genes": "[]",
        }
    )


def _block(bid, atom_ids, instances):
    return {
        "block_id": bid,
        "node_id": "Root",
        "canonical_chain": [
            {"atom_id": aid, "orientation": "+"} for aid in atom_ids
        ],
        "n_atoms": len(atom_ids),
        "instances": [
            {
                "genome": g,
                "chromosome": c,
                "start_order": s,
                "end_order": e,
                "coordinate_system": "gene_order",
                "orientation": sign,
                "n_atoms": len(atom_ids),
                "closed_boundaries": max(len(atom_ids) - 1, 0),
                "atom_ids": atom_ids,
                "instance_ids": [f"{aid}_{g}_{c}_{s}" for aid in atom_ids],
            }
            for (g, c, s, e, sign) in instances
        ],
        "support_genomes": sorted({inst[0] for inst in instances}),
        "n_instances": len(instances),
    }


def _make_skeleton_run(tmp_path: Path) -> Path:
    """3-genome run with fabricated hierarchical-block views.

    DipB carries a block-level reciprocal exchange (B1/B2 arms swapped onto
    two chromosomes) while Out keeps B1 and B2 on separate chromosomes with
    low column counts, so Out is auto-excluded from the signature refs and
    votes positively only.  B3~B4 is conserved in both ingroups and missing
    in Out — with positive-only polarity the ingroup adjacency survives at
    ``In`` instead of being shattered by the outgroup's unobserved state.

    Two views are shipped: the root view (all genomes) and an ``In`` clade
    view whose blocks only instance on DipA/DipB — the real-panel shape
    where boundaries close inside clades and the root stays open.
    """
    run_dir = tmp_path / "run"
    run_dir.mkdir()
    manifest = {
        "run_id": "skelrun01",
        "genomes": ["Out", "DipA", "DipB"],
        "parameters": {"tree_newick": _TREE, "ks_status": "unknown"},
    }
    (run_dir / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    rows: list[dict] = []
    # Out: low columns (40) so the basal outgroup drops out of the refs.
    _add_atom(rows, "S1", "Out", "chr1", 1, 200, 40)
    _add_atom(rows, "S2", "Out", "chr1", 201, 400, 40)
    _add_atom(rows, "S3", "Out", "chr2", 1, 200, 40)
    _add_atom(rows, "S4", "Out", "chr2", 201, 400, 40)
    _add_atom(rows, "S5", "Out", "chr3", 1, 250, 40)
    # DipA: intact chromosomes.
    _add_atom(rows, "S1", "DipA", "chr1", 1, 200, 200)
    _add_atom(rows, "S2", "DipA", "chr1", 201, 400, 200)
    _add_atom(rows, "S3", "DipA", "chr2", 1, 200, 200)
    _add_atom(rows, "S4", "DipA", "chr2", 201, 400, 200)
    _add_atom(rows, "S5", "DipA", "chr3", 1, 250, 200)
    _add_atom(rows, "S6", "DipA", "chr3", 251, 450, 200)
    # DipB: reciprocal block exchange between chr1/chr2; chr3 intact.
    _add_atom(rows, "S1", "DipB", "chr1", 1, 200, 200)
    _add_atom(rows, "S4", "DipB", "chr1", 201, 400, 200)
    _add_atom(rows, "S3", "DipB", "chr2", 1, 200, 200)
    _add_atom(rows, "S2", "DipB", "chr2", 201, 400, 200)
    _add_atom(rows, "S5", "DipB", "chr3", 1, 250, 200)
    _add_atom(rows, "S6", "DipB", "chr3", 251, 450, 200)
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_ATOM_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    blocks = [
        _block(
            B1,
            ["S1", "S2"],
            [
                ("Out", "chr1", 1, 400, "+"),
                ("DipA", "chr1", 1, 400, "+"),
                ("DipB", "chr1", 1, 200, "-"),
                ("DipB", "chr2", 201, 400, "-"),
            ],
        ),
        _block(
            B2,
            ["S3", "S4"],
            [
                ("Out", "chr2", 1, 400, "+"),
                ("DipA", "chr2", 1, 400, "+"),
                ("DipB", "chr1", 201, 400, "+"),
                ("DipB", "chr2", 1, 200, "+"),
            ],
        ),
        _block(
            B3,
            ["S5"],
            [
                ("Out", "chr3", 1, 250, "+"),
                ("DipA", "chr3", 1, 250, "+"),
                ("DipB", "chr3", 1, 250, "+"),
            ],
        ),
        _block(
            B4,
            ["S6"],
            [
                ("DipA", "chr3", 251, 450, "+"),
                ("DipB", "chr3", 251, 450, "+"),
            ],
        ),
    ]
    root_view = {
        "node_id": "Root",
        "is_root": True,
        "leaves": ["DipA", "DipB", "Out"],
        "outgroup": [],
        "atom_instances": 17,
        "hierarchical_instances": 13,
        "hierarchical_blocks": len(blocks),
        "atom_boundaries": 13,
        "closed_boundaries": 9,
        "open_boundaries": 4,
        "boundary_closure_fraction": 0.6923,
        "blocks": blocks,
    }

    def _clade_only(block: dict) -> dict:
        return {
            **block,
            "instances": [
                inst
                for inst in block["instances"]
                if inst["genome"] in {"DipA", "DipB"}
            ],
            "support_genomes": ["DipA", "DipB"],
            "n_instances": sum(
                1
                for inst in block["instances"]
                if inst["genome"] in {"DipA", "DipB"}
            ),
        }

    in_view = {
        "node_id": "In",
        "is_root": False,
        "leaves": ["DipA", "DipB"],
        "outgroup": ["Out"],
        "atom_instances": 12,
        "hierarchical_instances": 9,
        "hierarchical_blocks": len(blocks),
        "atom_boundaries": 9,
        "closed_boundaries": 6,
        "open_boundaries": 3,
        "boundary_closure_fraction": 0.6667,
        "blocks": [_clade_only(block) for block in blocks],
    }
    hb = {
        "policy": "tree_indexed_lazy_closure_v1",
        "tree_newick": _TREE,
        "tree_sha256": "0" * 64,
        "nodes": [root_view, in_view],
        "summary": {"policy": "tree_indexed_lazy_closure_v1", "nodes": []},
    }
    (run_dir / "hierarchical_blocks.json").write_text(
        json.dumps(hb), encoding="utf-8"
    )
    return run_dir


def test_skeleton_mode_is_additive_and_reconstructs_over_blocks(tmp_path: Path):
    run_dir = _make_skeleton_run(tmp_path)

    default = reconstruct_multigenome_karyotypes(run_dir, skeleton="msu")
    assert default.meta.get("skeleton") is None

    skel = reconstruct_multigenome_karyotypes(run_dir, skeleton="hierarchical")
    payload = skel.meta["skeleton"]
    assert payload["mode"] == "hierarchical"
    assert payload["alphabet"] == "hierarchical_view_blocks"
    assert payload["view_node_id"] == "Root"
    assert payload["unassessed_leaves"] == []
    assert payload["evidence"] == "none_yet"
    assert payload["positive_only_outgroups"] == ["Out"]

    # Leaf chromosomes are tiled by root-view blocks; the reciprocal DipB
    # exchange and the Out-truncated chr3 come out exactly as observed.
    comp = payload["leaf_compositions"]
    assert comp["Out:chr1"] == [B1]
    assert comp["Out:chr2"] == [B2]
    assert comp["Out:chr3"] == [B3]
    assert comp["DipA:chr1"] == [B1]
    assert comp["DipA:chr2"] == [B2]
    assert comp["DipA:chr3"] == [B3, B4]
    assert comp["DipB:chr1"] == [B1, B2]
    assert comp["DipB:chr2"] == [B2, B1]
    assert comp["DipB:chr3"] == [B3, B4]

    audit = payload["audit"]
    assert audit["view_node_id"] == "Root"
    assert audit["view_is_root"] is True
    assert audit["alphabet_size"] == 4
    assert audit["atom_columns_covered_fraction"] == 1.0
    assert audit["blocks_per_chromosome_median"] == 1.0
    assert sum(audit["orientation_histogram"].values()) == 13
    assert audit["orientation_histogram"]["-"] == 2

    # Positive-only polarity: B3~B4 is backed by two ingroup subtrees, so the
    # unassessed outgroup must not shatter it at In (Dollo multi-subtree).
    in_adjacencies = {
        frozenset(pair) for pair in payload["nodes"]["In"]["adjacencies"]
    }
    assert frozenset((B3, B4)) in in_adjacencies
    # The DipB-only B1~B2 exchange is derived, not ancestral.
    assert frozenset((B1, B2)) not in in_adjacencies

    fusion_events = [
        ev for ev in payload["events"] if ev["kind"] == "fusion"
    ]
    assert any(
        ev["child"] == "DipB" and set(ev["families"]) == {B1, B2}
        for ev in fusion_events
    )
    assert not any(
        set(ev["families"]) == {B3, B4} for ev in fusion_events
    )

    # Strict additivity: dropping the skeleton payload makes the two runs
    # byte-identical, so the MSU path is untouched by the opt-in.
    # (to_json_dict hands out ``meta`` by reference — deep-copy before
    # touching it so the determinism check below stays honest.)
    d_default = copy.deepcopy(default.to_json_dict())
    d_skel = copy.deepcopy(skel.to_json_dict())
    assert d_skel["meta"]["skeleton"] is not None
    d_skel["meta"]["skeleton"] = None
    assert json.dumps(d_default, sort_keys=True) == json.dumps(
        d_skel, sort_keys=True
    )

    # Determinism: same inputs, byte-identical payload.
    again = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="hierarchical"
    )
    assert json.dumps(skel.to_json_dict(), sort_keys=True) == json.dumps(
        again.to_json_dict(), sort_keys=True
    )


def test_skeleton_clade_view_leaves_outside_unassessed(tmp_path: Path):
    run_dir = _make_skeleton_run(tmp_path)

    skel = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="hierarchical", skeleton_view="In"
    )
    payload = skel.meta["skeleton"]
    assert payload["view_node_id"] == "In"
    assert payload["audit"]["view_is_root"] is False
    assert payload["audit"]["view_outgroup"] == ["Out"]
    # Only in-clade leaves carry skeleton compositions; Out has no blocks
    # under this view and must stay unassessed, never hard-absent (§0.5).
    assert not any(key.startswith("Out:") for key in payload["leaf_compositions"])
    assert payload["unassessed_leaves"] == ["Out"]

    # Ingroup reconstruction is unchanged relative to the root view: the
    # conserved B3~B4 survives, the derived DipB exchange does not.
    in_adjacencies = {
        frozenset(pair) for pair in payload["nodes"]["In"]["adjacencies"]
    }
    assert frozenset((B3, B4)) in in_adjacencies
    assert frozenset((B1, B2)) not in in_adjacencies
    assert any(
        ev["child"] == "DipB"
        and ev["kind"] == "fusion"
        and set(ev["families"]) == {B1, B2}
        for ev in payload["events"]
    )

    # Determinism holds under the clade view as well.
    again = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="hierarchical", skeleton_view="In"
    )
    assert json.dumps(payload, sort_keys=True) == json.dumps(
        again.meta["skeleton"], sort_keys=True
    )


def _make_gate_run(tmp_path: Path) -> Path:
    """Synthetic closed loop for the phase-2 structural-typing gate.

    Out and DipA keep the ancestral arrangement chr1=[G1,G2,G3],
    chr2=[G4,G5,G6].  DipB seeds an RCT swapping the distal arms
    (chr1=[G1,G2,G6], chr2=[G4,G5,G3] — internal joins G2~G3 and G5~G6
    rewritten into G2~G6 and G3~G5); DipC seeds an EEJ fusing chr1+chr2 in
    ancestral order (gains the single end join G3~G4).  The two seeds touch
    disjoint block pairs, so branch attribution is unambiguous.
    """
    run_dir = tmp_path / "gate_run"
    run_dir.mkdir()
    tree = "(Out,(DipA,DipB,DipC)In)Root;"
    manifest = {
        "run_id": "gaterun01",
        "genomes": ["Out", "DipA", "DipB", "DipC"],
        "parameters": {"tree_newick": tree, "ks_status": "unknown"},
    }
    (run_dir / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    rows: list[dict] = []
    for g, layout in {
        "Out": {"chr1": [G1, G2, G3], "chr2": [G4, G5, G6]},
        "DipA": {"chr1": [G1, G2, G3], "chr2": [G4, G5, G6]},
        "DipB": {"chr1": [G1, G2, G6], "chr2": [G4, G5, G3]},
        "DipC": {"chrF": [G1, G2, G3, G4, G5, G6]},
    }.items():
        for chrom, blocks in layout.items():
            for pos, blk in enumerate(blocks):
                _add_atom(rows, f"M{blk[-1]}", g, chrom, pos * 100 + 1, (pos + 1) * 100, 200)

    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_ATOM_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    def inst(genome, chrom, pos):
        return (genome, chrom, pos * 100 + 1, (pos + 1) * 100, "+")

    # DipC's fused chromosome positions are explicit: block Gk sits at
    # chrF position k-1 regardless of its position on the ancestral chr1/chr2.
    dipc_pos = {G1: 0, G2: 1, G3: 2, G4: 3, G5: 4, G6: 5}

    def block_instances(block_id, others):
        return others + [inst("DipC", "chrF", dipc_pos[block_id])]

    blocks = [
        _block(G1, ["M1"], block_instances(G1, [
            inst("Out", "chr1", 0), inst("DipA", "chr1", 0), inst("DipB", "chr1", 0)])),
        _block(G2, ["M2"], block_instances(G2, [
            inst("Out", "chr1", 1), inst("DipA", "chr1", 1), inst("DipB", "chr1", 1)])),
        _block(G3, ["M3"], block_instances(G3, [
            inst("Out", "chr1", 2), inst("DipA", "chr1", 2), inst("DipB", "chr2", 2)])),
        _block(G4, ["M4"], block_instances(G4, [
            inst("Out", "chr2", 0), inst("DipA", "chr2", 0), inst("DipB", "chr2", 0)])),
        _block(G5, ["M5"], block_instances(G5, [
            inst("Out", "chr2", 1), inst("DipA", "chr2", 1), inst("DipB", "chr2", 1)])),
        _block(G6, ["M6"], block_instances(G6, [
            inst("Out", "chr2", 2), inst("DipA", "chr2", 2), inst("DipB", "chr1", 2)])),
    ]
    root_view = {
        "node_id": "Root",
        "is_root": True,
        "leaves": ["DipA", "DipB", "DipC", "Out"],
        "outgroup": [],
        "atom_instances": 20,
        "hierarchical_instances": 20,
        "hierarchical_blocks": len(blocks),
        "atom_boundaries": 17,
        "closed_boundaries": 0,
        "open_boundaries": 17,
        "boundary_closure_fraction": 0.0,
        "blocks": blocks,
    }
    hb = {
        "policy": "tree_indexed_lazy_closure_v1",
        "tree_newick": tree,
        "tree_sha256": "0" * 64,
        "nodes": [root_view],
        "summary": {"policy": "tree_indexed_lazy_closure_v1", "nodes": []},
    }
    (run_dir / "hierarchical_blocks.json").write_text(json.dumps(hb), encoding="utf-8")
    return run_dir


def test_canonical_directed_join_is_order_swap_invariant():
    # The same physical join observed under opposite local orientations:
    # genome1 [a(+), b(+)] and genome2 [b(-), a(-)] both describe a.t ~ b.h.
    left_plus = _canonical_directed_join(("a", "t"), ("b", "h"))
    reversed_reading = _canonical_directed_join(("b", "h"), ("a", "t"))
    assert left_plus == reversed_reading == (("a", "t"), ("b", "h"))
    # End flipping would describe a *different* join and must not appear.
    assert _canonical_directed_join(("a", "t"), ("b", "h")) != (
        ("a", "t"),
        ("b", "t"),
    )


def test_skeleton_structural_typing_gate_rct_and_eej(tmp_path: Path):
    """Phase-2 gate: structural directed-join typing classifies the seeded
    RCT and EEJ, agreeing with the chain-end heuristic (never worse) and
    naming events in the ANCESTOR/a_b/TYPE grammar."""
    run_dir = _make_gate_run(tmp_path)
    result = reconstruct_multigenome_karyotypes(run_dir, skeleton="hierarchical")
    payload = result.meta["skeleton"]

    comp = payload["leaf_compositions"]
    assert comp["DipB:chr1"] == [G1, G2, G6]
    assert comp["DipB:chr2"] == [G4, G5, G3]
    assert comp["DipC:chrF"] == [G1, G2, G3, G4, G5, G6]

    structural = payload["structural_events"]
    by_branch = {(ev["parent"], ev["child"]): ev for ev in structural}
    rct = by_branch[("In", "DipB")]
    assert rct["type"] == "RCT"
    assert rct["name"] == "In/1_2/RCT"
    assert rct["blocks"] == sorted({G2, G3, G5, G6})
    assert rct["typing"] == "structural"
    eej = by_branch[("In", "DipC")]
    assert eej["type"] == "EEJ"
    assert eej["name"] == "In/1_2/EEJ"
    assert eej["blocks"] == [G3, G4]
    assert not any(ev["type"] for ev in structural if (ev["parent"], ev["child"]) in {
        ("In", "DipA"),
        ("Root", "Out"),
        ("Root", "In"),
    } and ev["type"] not in {"RCT", "EEJ"})

    # Chain-end heuristic on the same skeleton vocabulary: the undirected
    # lost/gained pairs per branch, classified by the existing coupled
    # 2-break rule.  Structural typing must agree (never worse).
    nodes = payload["nodes"]

    def branch_pairs(parent, child):
        p_adj = {frozenset(p) for p in nodes[parent]["adjacencies"]}
        c_adj = {frozenset(p) for p in nodes[child]["adjacencies"]}
        fissions = [tuple(sorted(p)) for p in p_adj - c_adj]
        fusions = [tuple(sorted(p)) for p in c_adj - p_adj]
        return fissions, fusions

    fis_b, fus_b = branch_pairs("In", "DipB")
    h_events_b, _ = _classify_coupled_branch_events(
        [list(c) for c in map(sorted, nodes["In"]["chromosomes"])], fis_b, fus_b
    )
    assert {ev["kind"] for ev in h_events_b} == {"rct"}
    fis_c, fus_c = branch_pairs("In", "DipC")
    h_events_c, _ = _classify_coupled_branch_events(
        [list(c) for c in map(sorted, nodes["In"]["chromosomes"])], fis_c, fus_c
    )
    assert {ev["kind"] for ev in h_events_c} == {"eej"}

    # Determinism.
    again = reconstruct_multigenome_karyotypes(run_dir, skeleton="hierarchical")
    assert json.dumps(payload, sort_keys=True) == json.dumps(
        again.meta["skeleton"], sort_keys=True
    )


def test_skeleton_km_export(tmp_path: Path):
    run_dir = _make_gate_run(tmp_path)
    result = reconstruct_multigenome_karyotypes(run_dir, skeleton="hierarchical")
    out_dir = tmp_path / "anc"
    written = write_multigenome_ancestral(result, out_dir)
    assert "skeleton_km" in written
    rows = (out_dir / "skeleton_km.tsv").read_text(encoding="utf-8").splitlines()
    assert rows[0].split("\t") == [
        "genome",
        "chromosome",
        "block_id",
        "start_order",
        "end_order",
        "orientation",
        "coordinate_system",
    ]
    # One row per leaf block segment: 3 + 3 + 3 + 3 + 3 + 3 + 6 = 24?  No:
    # per leaf chromosome one row per instance run — DipB/B6 sits on chr1.
    assert len(rows) - 1 == sum(
        len(segs) for segs in result.meta["skeleton"]["leaf_segments"].values()
    )
    dipc_rows = [
        row.split("\t") for row in rows[1:] if row.startswith("DipC\t")
    ]
    assert [row[2] for row in dipc_rows] == [G1, G2, G3, G4, G5, G6]
    assert all(row[6] == "gene_order" for row in dipc_rows)


def _write_junctions(run_dir: Path, rows: list[tuple[str, str, int, str, str]]):
    """Write adjacency_plain/junctions.tsv: (genome, chrom, bp, left, right)."""
    plain = run_dir / "adjacency_plain"
    plain.mkdir(parents=True, exist_ok=True)
    with (plain / "junctions.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(
            ["genome", "chromosome", "breakpoint_order", "left_key", "right_key"]
        )
        for genome, chrom, bp, left, right in rows:
            writer.writerow([genome, chrom, bp, left, right])


def _write_dual_end_export(run_dir: Path, transitions: list[dict]):
    """Write adjacency_plain/adjacency_export.json with dual-end-ready transitions."""
    plain = run_dir / "adjacency_plain"
    plain.mkdir(parents=True, exist_ok=True)
    payload = {"summary": {}, "transitions": transitions}
    (plain / "adjacency_export.json").write_text(
        json.dumps(payload), encoding="utf-8"
    )


def _full_junction_rows() -> list[tuple[str, str, int, str, str]]:
    """Unbroken junction chains along every chromosome of the gate fixture."""
    rows = []
    for g in ("Out", "DipA"):
        rows += [
            (g, "chr1", 1, "M1", "M2"),
            (g, "chr1", 2, "M2", "M3"),
            (g, "chr2", 1, "M4", "M5"),
            (g, "chr2", 2, "M5", "M6"),
        ]
    rows += [
        ("DipB", "chr1", 1, "M1", "M2"),
        ("DipB", "chr1", 2, "M2", "M6"),
        ("DipB", "chr2", 1, "M4", "M5"),
        ("DipB", "chr2", 2, "M5", "M3"),
    ]
    rows += [
        ("DipC", "chrF", bp, f"M{bp}", f"M{bp + 1}") for bp in range(1, 6)
    ]
    return rows


def test_skeleton_evidence_rekeyed_and_never_overrides(tmp_path: Path):
    run_dir = _make_gate_run(tmp_path)
    _write_junctions(run_dir, _full_junction_rows())
    # Two family-level transitions: {M1,M2} spans two root clades (Out vs
    # DipB) so it survives block-level recomputation; {M3,M4} carries the
    # family-level multi_lineage flag but is observed only inside the In
    # clade, so block-level multi-lineage drops it.
    _write_dual_end_export(
        run_dir,
        [
            {
                "end_a": "M1:t",
                "end_b": "M2:h",
                "multi_lineage_supported": True,
                "dual_end_structural_prefilter": True,
                "occurrences": [{"genome": "Out"}, {"genome": "DipB"}],
            },
            {
                "end_a": "M3:t",
                "end_b": "M4:h",
                "multi_lineage_supported": True,
                "dual_end_structural_prefilter": True,
                "occurrences": [{"genome": "DipC"}],
            },
        ],
    )
    with_evidence = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="hierarchical"
    )
    payload = with_evidence.meta["skeleton"]
    assert payload["evidence"] == "junction+dual_end_rekeyed"
    counts = payload["evidence_counts"]
    assert counts["junction_block_pairs"] == 7
    assert counts["dual_end_block_pairs"] == 1
    assert counts["dual_end_block_pairs_dropped_single_clade"] == 1

    # Non-override discipline: stripping the evidence files back out must
    # leave the reconstruction itself byte-identical — this fixture has no
    # exact ties, so the re-keyed evidence may not change any decision.
    bare = tmp_path / "bare_run"
    bare.mkdir()
    for item in run_dir.iterdir():
        if item.name == "adjacency_plain":
            continue
        (bare / item.name).write_text(item.read_text(encoding="utf-8"))
    without = reconstruct_multigenome_karyotypes(bare, skeleton="hierarchical")
    bare_payload = without.meta["skeleton"]
    assert bare_payload["evidence"] == "none_yet"
    for key in ("nodes", "events", "structural_events", "leaf_compositions"):
        assert json.dumps(payload[key], sort_keys=True) == json.dumps(
            bare_payload[key], sort_keys=True
        )


def _make_tie_run(tmp_path: Path) -> Path:
    """4-genome polytomy with an exact 2-vs-2 Sankoff tie on one block pair.

    {G3,G4} is positional in B and C, absent in A and D: with the Dollo
    tie-break off the strict parsimony cost ties (2 vs 2) and the pair
    stays absent — unless a block-level dual-end corroborated transition closes
    the tie.
    """
    run_dir = tmp_path / "tie_run"
    run_dir.mkdir()
    tree = "(A,B,C,D)Root;"
    manifest = {
        "run_id": "tierun01",
        "genomes": ["A", "B", "C", "D"],
        "parameters": {"tree_newick": tree, "ks_status": "unknown"},
    }
    (run_dir / "run_manifest.json").write_text(json.dumps(manifest), encoding="utf-8")

    layouts = {
        "A": {"chr1": [G1, G2, G3], "chr2": [G4, G5, G6]},
        "B": {"chr1": [G1, G2, G3, G4], "chr2": [G5, G6]},
        "C": {"chr1": [G1, G2, G3, G4], "chr2": [G5, G6]},
        "D": {"chr1": [G1, G2, G3], "chr2": [G4, G5, G6]},
    }
    rows: list[dict] = []
    for g, layout in layouts.items():
        for chrom, blocks in layout.items():
            for pos, blk in enumerate(blocks):
                _add_atom(rows, f"M{blk[-1]}", g, chrom, pos * 100 + 1, (pos + 1) * 100, 200)
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=_ATOM_FIELDS, delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)

    def inst(genome, chrom, pos):
        return (genome, chrom, pos * 100 + 1, (pos + 1) * 100, "+")

    blocks = [
        _block(G1, ["M1"], [inst(g, "chr1", 0) for g in ("A", "B", "C", "D")]),
        _block(G2, ["M2"], [inst(g, "chr1", 1) for g in ("A", "B", "C", "D")]),
        _block(G3, ["M3"], [
            inst("A", "chr1", 2), inst("B", "chr1", 2),
            inst("C", "chr1", 2), inst("D", "chr1", 2),
        ]),
        _block(G4, ["M4"], [
            inst("A", "chr2", 0), inst("B", "chr1", 3),
            inst("C", "chr1", 3), inst("D", "chr2", 0),
        ]),
        _block(G5, ["M5"], [inst(g, "chr2", 1) for g in ("A", "B", "C", "D")]),
        _block(G6, ["M6"], [inst(g, "chr2", 2) for g in ("A", "B", "C", "D")]),
    ]
    root_view = {
        "node_id": "Root",
        "is_root": True,
        "leaves": ["A", "B", "C", "D"],
        "outgroup": [],
        "atom_instances": 20,
        "hierarchical_instances": 20,
        "hierarchical_blocks": len(blocks),
        "atom_boundaries": 17,
        "closed_boundaries": 0,
        "open_boundaries": 17,
        "boundary_closure_fraction": 0.0,
        "blocks": blocks,
    }
    hb = {
        "policy": "tree_indexed_lazy_closure_v1",
        "tree_newick": tree,
        "tree_sha256": "0" * 64,
        "nodes": [root_view],
        "summary": {"policy": "tree_indexed_lazy_closure_v1", "nodes": []},
    }
    (run_dir / "hierarchical_blocks.json").write_text(json.dumps(hb), encoding="utf-8")
    return run_dir


def test_skeleton_dual_end_pair_closes_exact_tie_with_dollo_off(tmp_path: Path):
    run_dir = _make_tie_run(tmp_path)
    _write_dual_end_export(
        run_dir,
        [
            {
                "end_a": "M3:t",
                "end_b": "M4:h",
                "multi_lineage_supported": True,
                "dual_end_structural_prefilter": True,
                "occurrences": [{"genome": "B"}, {"genome": "C"}],
            }
        ],
    )
    closed = reconstruct_multigenome_karyotypes(
        run_dir, skeleton="hierarchical", dollo_tiebreak=False
    )
    payload = closed.meta["skeleton"]
    assert payload["evidence"] == "dual_end_rekeyed"
    assert counts_of(payload, "dual_end_block_pairs") == 1
    root_adjacencies = {frozenset(p) for p in payload["nodes"]["Root"]["adjacencies"]}
    assert frozenset((G3, G4)) in root_adjacencies
    # The closer never overrides an observed leaf absence: A and D stay split.
    for leaf in ("A", "D"):
        leaf_adjacencies = {
            frozenset(p) for p in payload["nodes"][leaf]["adjacencies"]
        }
        assert frozenset((G3, G4)) not in leaf_adjacencies

    # Same fixture without the dual-end transition: the exact tie stays absent.
    bare = tmp_path / "tie_bare"
    bare.mkdir()
    for item in run_dir.iterdir():
        if item.name == "adjacency_plain":
            continue
        (bare / item.name).write_text(item.read_text(encoding="utf-8"))
    open_tie = reconstruct_multigenome_karyotypes(
        bare, skeleton="hierarchical", dollo_tiebreak=False
    )
    bare_root = {
        frozenset(p) for p in open_tie.meta["skeleton"]["nodes"]["Root"]["adjacencies"]
    }
    assert frozenset((G3, G4)) not in bare_root
    assert open_tie.meta["skeleton"]["evidence"] == "none_yet"


def counts_of(payload: dict, key: str) -> int:
    return payload["evidence_counts"][key]


def test_skeleton_mode_validates_mode_and_required_file(tmp_path: Path):
    run_dir = _make_skeleton_run(tmp_path)

    with pytest.raises(ValueError, match="unknown skeleton mode"):
        reconstruct_multigenome_karyotypes(run_dir, skeleton="bogus")

    (run_dir / "hierarchical_blocks.json").unlink()
    with pytest.raises(ValueError, match="cut_rule"):
        reconstruct_multigenome_karyotypes(run_dir, skeleton="hierarchical")

    (run_dir / "hierarchical_blocks.json").write_text(
        json.dumps(
            {
                "policy": "tree_indexed_lazy_closure_v1",
                "tree_newick": _TREE,
                "tree_sha256": "0" * 64,
                "nodes": [],
                "summary": {"nodes": []},
            }
        ),
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="available views"):
        reconstruct_multigenome_karyotypes(
            run_dir, skeleton="hierarchical", skeleton_view="NoSuchClade"
        )
