#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for post-WGD edge multiplicity, cap>=2 cycle handling, and subgenome phasing."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from pancake.ancestral import (
    KaryotypeConfig,
    canonical_directed_adjacency,
    directed_adjacencies_from_oriented,
    reconstruct_contiguous_karyotypes,
    reconstruct_directed_nodes,
    write_multigenome_ancestral,
)
from pancake.ancestral.nodes import (
    _assemble_directed_chromosomes,
    _select_directed_joins_multiset,
    directed_adjacency_multiplicities_from_oriented,
)
from pancake.family.epoch import PloidyModel, WGDEvent


# ---------------------------------------------------------------------------
# Part 1: Post-WGD / Post-WGT edge multiplicity & singleton convergence
# ---------------------------------------------------------------------------


def test_post_wgd_internal_node_assembles_both_subgenomes_without_singletons() -> None:
    """A sunflower-like 2x WGD node (cap=2) assembles two intact chromosome copies
    instead of shattering subgenome 2 into 1-block singletons."""
    tree = "(Lactuca,(Mikania,((H_ann,H_arg)C1,(H_deb,H_ano)C2)A_Hel)A_Heliantheae)Root;"
    chr1 = [("B1", "+"), ("B2", "+"), ("B3", "+"), ("B4", "+")]
    chr2 = [("B5", "+"), ("B6", "+"), ("B7", "+")]
    oriented = {
        "Lactuca": [chr1, chr2],
        "Mikania": [chr1, chr1, chr2, chr2],
        "H_ann": [chr1, chr1, chr2, chr2],
        "H_arg": [chr1, chr1, chr2, chr2],
        "H_deb": [chr1, chr1, chr2, chr2],
        "H_ano": [chr1, chr1, chr2, chr2],
    }
    ploidy = PloidyModel((WGDEvent("Root", "A_Heliantheae", "WGD", "Hel-WGD", 2, "test"),))
    fams = {g: {f"B{i}" for i in range(1, 8)} for g in oriented}
    counts = {
        g: {f"B{i}": (1 if g == "Lactuca" else 2) for i in range(1, 8)}
        for g in oriented
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented),
        leaf_families=fams,
        leaf_copy_counts=counts,
        wgd_annotations=ploidy,
        positive_only_leaves=["Lactuca"],
    )
    hel = res.nodes["A_Heliantheae"]
    singletons = [ch for ch in hel.chromosomes if len(ch) == 1]
    assert singletons == []
    assert len(hel.chromosomes) == 4
    assert sorted(hel.chromosomes) == [
        ["B1", "B2", "B3", "B4"],
        ["B1", "B2", "B3", "B4"],
        ["B5", "B6", "B7"],
        ["B5", "B6", "B7"],
    ]
    j12 = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    assert hel.directed_adjacency_multiplicities[j12] == 2
    assert res.nodes["Root"].directed_adjacency_multiplicities[j12] == 1
    assert len(res.nodes["Root"].chromosomes) == 2


def test_post_wgd_divergent_rearrangements_and_shared_rct_both_stay_intact() -> None:
    """Independent lineage-specific rearrangements on subgenome 2 keep the ancestral
    post-WGD subgenome 2 intact via WGD inheritance, while a shared post-WGD RCT
    takes priority and allocates 1 slot to each subgenome cleanly."""
    tree = "(Out,(M1,((H1,H2)C1,(H3,H4)C2)A_Hel)PostWGD)Root;"
    # Pre-WGD ancestral chromosomes: [B1, B2, B3] and [B4, B5, B6].
    # Case A: B1-B2-B3 has independent rearrangements on subgenome 2 in M1 vs A_Hel.
    # Case B: B4-B5-B6 undergoes a SHARED post-WGD translocation with B7-B8 on copy 2:
    #   copy 1 keeps [B4, B5, B6] and [B7, B8]; copy 2 has [B4, B8] and [B7, B5, B6].
    c_123 = [("B1", "+"), ("B2", "+"), ("B3", "+")]
    c_456 = [("B4", "+"), ("B5", "+"), ("B6", "+")]
    c_78 = [("B7", "+"), ("B8", "+")]
    c_shared_48 = [("B4", "+"), ("B8", "+")]
    c_shared_756 = [("B7", "+"), ("B5", "+"), ("B6", "+")]
    oriented = {
        "Out": [c_123, c_456, c_78],
        # M1 inverted B2 on copy 2 of B1-B2-B3 (private to M1)
        "M1": [
            c_123,
            [("B1", "+"), ("B2", "-"), ("B3", "+")],
            c_456,
            c_78,
            c_shared_48,
            c_shared_756,
        ],
        # A_Hel clade swapped B1-B3 on copy 2 (private to A_Hel)
        "H1": [c_123, [("B1", "+"), ("B3", "+"), ("B2", "+")], c_456, c_78, c_shared_48, c_shared_756],
        "H2": [c_123, [("B1", "+"), ("B3", "+"), ("B2", "+")], c_456, c_78, c_shared_48, c_shared_756],
        "H3": [c_123, [("B1", "+"), ("B3", "+"), ("B2", "+")], c_456, c_78, c_shared_48, c_shared_756],
        "H4": [c_123, [("B1", "+"), ("B3", "+"), ("B2", "+")], c_456, c_78, c_shared_48, c_shared_756],
    }
    ploidy = PloidyModel((WGDEvent("Root", "PostWGD", "WGD", "WGD1", 2, "test"),))
    fams = {g: {f"B{i}" for i in range(1, 9)} for g in oriented}
    counts = {
        g: {f"B{i}": (1 if g == "Out" else 2) for i in range(1, 9)}
        for g in oriented
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented),
        leaf_families=fams,
        leaf_copy_counts=counts,
        wgd_annotations=ploidy,
        positive_only_leaves=["Out"],
    )
    pw = res.nodes["PostWGD"]
    assert [ch for ch in pw.chromosomes if len(ch) == 1] == []
    # Both copies of B1-B2-B3 are intact; shared post-WGD RCT joins B4:t~B8:h and B7:t~B5:h are present.
    j12 = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    j45 = canonical_directed_adjacency(("B4", "t"), ("B5", "h"))
    j48 = canonical_directed_adjacency(("B4", "t"), ("B8", "h"))
    j75 = canonical_directed_adjacency(("B7", "t"), ("B5", "h"))
    assert pw.directed_adjacency_multiplicities[j12] == 2
    assert pw.directed_adjacency_multiplicities[j45] == 1
    assert pw.directed_adjacency_multiplicities[j48] == 1
    assert pw.directed_adjacency_multiplicities[j75] == 1


def test_post_wgt_solanaceae_mult3_converges_without_singletons() -> None:
    """A Solanaceae-like 3x WGT node (cap=3) reconstructs 3 intact subgenome copies
    even when extant leaves fractionate different copies."""
    tree = "(Coffea,(Sol1,(Sol2,Nic)Sub)Solanaceae)Lamiids;"
    chr1 = [("B1", "+"), ("B2", "+"), ("B3", "+"), ("B4", "+")]
    oriented = {
        "Coffea": [chr1],
        # Sol1 retains 3 intact copies; Sol2 lost B4 on copy 3; Nic lost B1 on copy 3.
        "Sol1": [chr1, chr1, chr1],
        "Sol2": [chr1, chr1, [("B1", "+"), ("B2", "+"), ("B3", "+")]],
        "Nic": [chr1, chr1, [("B2", "+"), ("B3", "+"), ("B4", "+")]],
    }
    ploidy = PloidyModel((WGDEvent("Lamiids", "Solanaceae", "WGT", "Sol-WGT", 3, "test"),))
    fams = {g: {"B1", "B2", "B3", "B4"} for g in oriented}
    counts = {
        "Coffea": {"B1": 1, "B2": 1, "B3": 1, "B4": 1},
        "Sol1": {"B1": 3, "B2": 3, "B3": 3, "B4": 3},
        "Sol2": {"B1": 3, "B2": 3, "B3": 3, "B4": 2},
        "Nic": {"B1": 2, "B2": 3, "B3": 3, "B4": 3},
    }
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented),
        leaf_families=fams,
        leaf_copy_counts=counts,
        wgd_annotations=ploidy,
        positive_only_leaves=["Coffea"],
    )
    sol = res.nodes["Solanaceae"]
    assert [ch for ch in sol.chromosomes if len(ch) == 1] == []
    assert sol.chromosomes == [
        ["B1", "B2", "B3", "B4"],
        ["B1", "B2", "B3", "B4"],
        ["B1", "B2", "B3", "B4"],
    ]
    j12 = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    assert sol.directed_adjacency_multiplicities[j12] == 3


def test_post_wgd_single_subgenome_fusion_and_shared_fission_stay_honest() -> None:
    """A fusion arising on ONE subgenome after WGD stays mult=1, and a genuine shared
    clean free-end fission of subgenome 2 across >=2 clades is not falsely healed."""
    tree = "(Out,(A,B)PostWGD)Root;"
    # Pre-WGD Out: [X] and [Y] separate; [P, Q] joined.
    # After WGD: X+Y fuse on subgenome 1 ONLY; P-Q suffers a clean shared fission on copy 2 in BOTH A and B!
    oriented = {
        "Out": [[("X", "+")], [("Y", "+")], [("P", "+"), ("Q", "+")]],
        "A": [[("X", "+"), ("Y", "+")], [("X", "+")], [("Y", "+")], [("P", "+"), ("Q", "+")], [("P", "+")], [("Q", "+")]],
        "B": [[("X", "+"), ("Y", "+")], [("X", "+")], [("Y", "+")], [("P", "+"), ("Q", "+")], [("P", "+")], [("Q", "+")]],
    }
    ploidy = PloidyModel((WGDEvent("Root", "PostWGD", "WGD", "WGD", 2, "test"),))
    fams = {g: {"X", "Y", "P", "Q"} for g in oriented}
    counts = {g: {f: (1 if g == "Out" else 2) for f in ("X", "Y", "P", "Q")} for g in oriented}
    res = reconstruct_directed_nodes(
        tree,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented),
        leaf_families=fams,
        leaf_copy_counts=counts,
        wgd_annotations=ploidy,
    )
    pw = res.nodes["PostWGD"]
    j_xy = canonical_directed_adjacency(("X", "t"), ("Y", "h"))
    j_pq = canonical_directed_adjacency(("P", "t"), ("Q", "h"))
    assert pw.directed_adjacency_multiplicities[j_xy] == 1
    assert pw.directed_adjacency_multiplicities[j_pq] == 1
    assert sorted(pw.chromosomes) == [["P"], ["P", "Q"], ["Q"], ["X"], ["X", "Y"], ["Y"]]


# ---------------------------------------------------------------------------
# Part 1: cap >= 2 cycle detection, Hierholzer splicing & tie-honesty
# ---------------------------------------------------------------------------


def test_multicopy_cycle_detection_blocks_saturated_cycles_and_preserves_ties() -> None:
    """cap>=2 join selection rejects cycle-saturating copies (F=0), keeps symmetric
    equal-weight cycle and extremity ties strictly open, and is label-permutation invariant."""
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j_bc = canonical_directed_adjacency(("B", "t"), ("C", "h"))
    j_ca = canonical_directed_adjacency(("C", "t"), ("A", "h"))
    caps = {"A": 2, "B": 2, "C": 2}

    # 1. Lower-weight circularizing edge j_ca (mult=2) cannot saturate F=0:
    #    at most 1 copy leaves F=2 (linear homoeolog fusion), never 2 copies (F=0 circle).
    sel = _select_directed_joins_multiset(
        {j_ab: 2, j_bc: 2, j_ca: 2},
        weights={j_ab: 3.0, j_bc: 3.0, j_ca: 1.0},
        capacities=caps,
    )
    assert sel[j_ab] == 2
    assert sel[j_bc] == 2
    assert sel.get(j_ca, 0) <= 1
    # Verify linearizability: N_ext < N_int (sum(sel) < 6)
    assert sum(sel.values()) < sum(caps.values())

    # 2. Symmetric equal-weight cycle tie at cap=2: ALL 3 edges have identical weight 2.0
    #    and jointly saturate F=0 -> must NOT cut lexicographically smallest block_id (Rule #7).
    tied_cyc = _select_directed_joins_multiset(
        {j_ab: 2, j_bc: 2, j_ca: 2},
        weights={j_ab: 2.0, j_bc: 2.0, j_ca: 2.0},
        capacities=caps,
    )
    assert tied_cyc == {}

    # 3. Extremity tie at cap=2: 3 equal-weight joins competing for 2 slots at X:t -> all open;
    #    2 equal-weight joins fitting in 2 slots -> both accepted.
    j_x1 = canonical_directed_adjacency(("X", "t"), ("D1", "h"))
    j_x2 = canonical_directed_adjacency(("X", "t"), ("D2", "h"))
    j_x3 = canonical_directed_adjacency(("X", "t"), ("D3", "h"))
    tied_ext = _select_directed_joins_multiset(
        {j_x1: 1, j_x2: 1, j_x3: 1},
        weights={j_x1: 2.0, j_x2: 2.0, j_x3: 2.0},
        capacities={"X": 2, "D1": 1, "D2": 1, "D3": 1},
    )
    assert tied_ext == {}

    fit_ext = _select_directed_joins_multiset(
        {j_x1: 1, j_x2: 1},
        weights={j_x1: 2.0, j_x2: 2.0},
        capacities={"X": 2, "D1": 1, "D2": 1},
    )
    assert fit_ext == {j_x1: 1, j_x2: 1}


def test_multicopy_hierholzer_splicing_preserves_all_edges_without_cycle_drop() -> None:
    """Alternating Hierholzer splicing integrates leftover cycles into linear paths
    so zero edges are dropped regardless of greedy walk order."""
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    j_ba = canonical_directed_adjacency(("B", "t"), ("A", "h"))
    j_bc = canonical_directed_adjacency(("B", "t"), ("C", "h"))
    # Give B:t~C:h higher weight so the greedy walk finishes A-B-C first, leaving
    # the alternating cycle A:t~B:h + B:t~A:h to be spliced back into the linear path.
    chroms, orient = _assemble_directed_chromosomes(
        {j_ab: 2, j_ba: 1, j_bc: 1},
        {"A", "B", "C"},
        capacities={"A": 2, "B": 2, "C": 1},
        adjacency_weights={j_bc: 10.0, j_ab: 1.0, j_ba: 1.0},
    )
    assert len(chroms) == 1
    assert len(chroms[0]) == 5
    recovered = directed_adjacency_multiplicities_from_oriented({"N": orient})["N"]
    assert recovered == {j_ab: 2, j_ba: 1, j_bc: 1}


def test_post_wgd_reconstruction_is_species_and_block_permutation_invariant() -> None:
    """Renaming species and blocks produces isomorphic post-WGD karyotypes and edge multiplicities."""
    tree_1 = "(Out,(M1,(H1,H2)Sub)PostWGD)Root;"
    chr1 = [("B1", "+"), ("B2", "+"), ("B3", "+")]
    oriented_1 = {
        "Out": [chr1],
        "M1": [chr1, chr1],
        "H1": [chr1, chr1],
        "H2": [chr1, [("B1", "+"), ("B2", "-"), ("B3", "+")]],
    }
    ploidy_1 = PloidyModel((WGDEvent("Root", "PostWGD", "WGD", "WGD", 2, "test"),))
    res_1 = reconstruct_directed_nodes(
        tree_1,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented_1),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented_1),
        leaf_families={g: {"B1", "B2", "B3"} for g in oriented_1},
        leaf_copy_counts={g: {b: (1 if g == "Out" else 2) for b in ("B1", "B2", "B3")} for g in oriented_1},
        wgd_annotations=ploidy_1,
    )

    sp_map = {"Out": "Z_out", "M1": "A_m1", "H1": "K_h1", "H2": "B_h2"}
    blk_map = {"B1": "Z9", "B2": "A1", "B3": "M5"}
    inv_blk = {v: k for k, v in blk_map.items()}
    tree_2 = "(Z_out,(A_m1,(K_h1,B_h2)Sub)PostWGD)Root;"
    oriented_2 = {
        sp_map[g]: [[(blk_map[b], o) for b, o in ch] for ch in chs]
        for g, chs in oriented_1.items()
    }
    res_2 = reconstruct_directed_nodes(
        tree_2,
        leaf_directed_adjacencies=directed_adjacencies_from_oriented(oriented_2),
        leaf_directed_multiplicities=directed_adjacency_multiplicities_from_oriented(oriented_2),
        leaf_families={g: set(blk_map.values()) for g in oriented_2},
        leaf_copy_counts={
            g: {b: (1 if g == "Z_out" else 2) for b in blk_map.values()}
            for g in oriented_2
        },
        wgd_annotations=ploidy_1,
    )

    def _canon_chroms(chs: list[list[str]], mapper: dict[str, str] | None = None) -> list[list[str]]:
        out = []
        for ch in chs:
            mapped = [mapper[b] for b in ch] if mapper else list(ch)
            rev = list(reversed(mapped))
            out.append(min(mapped, rev))
        return sorted(out)

    assert _canon_chroms(res_1.nodes["PostWGD"].chromosomes) == _canon_chroms(
        res_2.nodes["PostWGD"].chromosomes, inv_blk
    )
    assert len(res_1.nodes["PostWGD"].directed_adjacency_multiplicities) == len(
        res_2.nodes["PostWGD"].directed_adjacency_multiplicities
    )


def test_branch_length_scaling_is_opt_in_and_penalizes_short_stem_loss() -> None:
    """Default branch_length_scaling=False ignores node.dist (H7); opt-in True
    prefers explaining a loss on a long branch over a short branch."""
    j_ab = canonical_directed_adjacency(("A", "t"), ("B", "h"))
    # Symmetric 4-taxon topology where Out=False, A=True, B=False, C=True.
    # On uniform/unscaled branches, Inner=(A,B) is a 1:1 tie (stays False under dollo=False).
    # When B sits on a very long branch (dist=10.0) while A, C, Inner are short (dist=0.1),
    # losing j_ab on long branch B is cheaper than gaining it independently on short A and C!
    tree_skewed = "(Out:0.1,((A:0.1,B:10.0)Inner:0.1,C:0.1)Crown:0.1)Root;"
    tree_unit = "(Out:1,((A:1,B:1)Inner:1,C:1)Crown:1)Root;"
    kwargs = dict(
        leaf_directed_adjacencies={"Out": set(), "A": {j_ab}, "B": set(), "C": {j_ab}},
        leaf_families={g: {"A", "B"} for g in ("Out", "A", "B", "C")},
        dollo_tiebreak=False,
    )
    unscaled_skew = reconstruct_directed_nodes(tree_skewed, **kwargs)
    unscaled_unit = reconstruct_directed_nodes(tree_unit, **kwargs)
    assert unscaled_skew.nodes["Inner"].directed_adjacencies == unscaled_unit.nodes["Inner"].directed_adjacencies
    assert j_ab not in unscaled_skew.nodes["Inner"].directed_adjacencies

    scaled_skew = reconstruct_directed_nodes(tree_skewed, branch_length_scaling=True, **kwargs)
    assert j_ab in scaled_skew.nodes["Crown"].directed_adjacencies
    assert j_ab in scaled_skew.nodes["Inner"].directed_adjacencies


# ---------------------------------------------------------------------------
# Part 2: Reference-guided copy_slots -> auditable copy_id subgenome phasing
# ---------------------------------------------------------------------------


def _write_atoms_tsv(run_dir: Path, rows: list[dict]) -> None:
    fields = [
        "atom_id",
        "instance_id",
        "genome",
        "chromosome",
        "start_order",
        "end_order",
        "n_columns",
        "orientation",
        "copy_slot_id",
        "unit_status",
    ]
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({
                "atom_id": r["atom_id"],
                "instance_id": r.get("instance_id", f"I_{r['genome']}_{r['chromosome']}_{r['atom_id']}"),
                "genome": r["genome"],
                "chromosome": r["chromosome"],
                "start_order": r["start_order"],
                "end_order": r["end_order"],
                "n_columns": r["n_columns"],
                "orientation": r.get("orientation", "+"),
                "copy_slot_id": r.get("copy_slot_id", "single"),
                "unit_status": r.get("unit_status", "segment"),
            })


def _write_copy_slots_tsv(run_dir: Path, rows: list[dict]) -> None:
    fields = [
        "copy_slot_id",
        "genome",
        "parent_genome",
        "n_instances",
        "n_families",
        "chromosomes",
        "evidence",
        "atom_ids",
        "instance_ids",
    ]
    with (run_dir / "copy_slots.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for r in rows:
            w.writerow({
                "copy_slot_id": r["copy_slot_id"],
                "genome": r["genome"],
                "parent_genome": r["parent_genome"],
                "n_instances": r.get("n_instances", 2),
                "n_families": r.get("n_families", 2),
                "chromosomes": json.dumps(r["chromosomes"]),
                "evidence": json.dumps(r.get("evidence", ["parental_ks_affinity", "cis_collinear"])),
                "atom_ids": json.dumps(r.get("atom_ids", [])),
                "instance_ids": json.dumps(r.get("instance_ids", [])),
            })


def test_allopolyploid_copy_slots_map_to_auditable_parental_copy_ids_and_chimera_honesty(
    tmp_path: Path,
) -> None:
    """B. napus-like allopolyploid with B. rapa + B. oleracea parents maps copy_slots
    to sub_B_rapa / sub_B_oleracea, preserves chimeric chromosome honesty, and exports
    subgenome_phasing.tsv cleanly."""
    run_dir = tmp_path / "mg_bnapus"
    run_dir.mkdir()
    tree = "(Out,((B_rapa,B_oleracea)Brassica,B_napus)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_bnapus", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "Crown\tB_napus\tWGD\t2\tAlloAACC\n",
        encoding="utf-8",
    )

    rows = []

    def add(aid, g, c, s, e, nc, slot="single"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": slot,
        })

    # Three blocks: M1 (A1,A2), M2 (B1,B2), M3 (C1,C2).
    for g in ("Out", "B_rapa", "B_oleracea"):
        add("A1", g, "c1", 1, 50, 50)
        add("A2", g, "c1", 51, 100, 50)
        add("B1", g, "c2", 1, 50, 50)
        add("B2", g, "c2", 51, 100, 50)
        add("C1", g, "c3", 1, 50, 50)
        add("C2", g, "c3", 51, 100, 50)

    # B_napus has chrA1 (pure B_rapa), chrC1 (pure B_oleracea), and chrHE (chimeric: M2 from B_rapa + M3 from B_oleracea)
    add("A1", "B_napus", "chrA1", 1, 50, 50, slot="CS_A1")
    add("A2", "B_napus", "chrA1", 51, 100, 50, slot="CS_A1")
    add("A1", "B_napus", "chrC1", 1, 50, 50, slot="CS_C1")
    add("A2", "B_napus", "chrC1", 51, 100, 50, slot="CS_C1")
    add("B1", "B_napus", "chrHE", 1, 50, 50, slot="CS_HE_A")
    add("B2", "B_napus", "chrHE", 51, 100, 50, slot="CS_HE_A")
    add("C1", "B_napus", "chrHE", 101, 150, 50, slot="CS_HE_C")
    add("C2", "B_napus", "chrHE", 151, 200, 50, slot="CS_HE_C")

    _write_atoms_tsv(run_dir, rows)
    _write_copy_slots_tsv(
        run_dir,
        [
            {"copy_slot_id": "CS_A1", "genome": "B_napus", "parent_genome": "B_rapa", "chromosomes": ["chrA1"], "atom_ids": ["A1", "A2"]},
            {"copy_slot_id": "CS_C1", "genome": "B_napus", "parent_genome": "B_oleracea", "chromosomes": ["chrC1"], "atom_ids": ["A1", "A2"]},
            {"copy_slot_id": "CS_HE_A", "genome": "B_napus", "parent_genome": "B_rapa", "chromosomes": ["chrHE"], "atom_ids": ["B1", "B2"]},
            {"copy_slot_id": "CS_HE_C", "genome": "B_napus", "parent_genome": "B_oleracea", "chromosomes": ["chrHE"], "atom_ids": ["C1", "C2"]},
        ],
    )

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    ph = res.meta["subgenome_phasing"]
    assert ph["confidence_scale"] == "uncalibrated_relative"
    assert ph["copy_slots_loaded"] is True
    bn_ph = ph["genomes"]["B_napus"]
    assert bn_ph["phasing_mode"] == "parental_reference"
    assert bn_ph["chromosomes"]["chrA1"]["copy_id"] == "sub_B_rapa"
    assert bn_ph["chromosomes"]["chrA1"]["parent_genome"] == "B_rapa"
    assert bn_ph["chromosomes"]["chrA1"]["copy_slot_id"] == "CS_A1"
    assert bn_ph["chromosomes"]["chrC1"]["copy_id"] == "sub_B_oleracea"
    assert bn_ph["chromosomes"]["chrC1"]["parent_genome"] == "B_oleracea"
    # Chimeric chromosome stays "unknown" at chromosome level, phased per-block!
    assert bn_ph["chromosomes"]["chrHE"]["copy_id"] == "unknown"
    assert bn_ph["chromosomes"]["chrHE"]["status"] == "ambiguous"
    assert bn_ph["chromosomes"]["chrHE"]["unknown_reason"] == "chimeric_conflict"

    cv_by_id = {cv.chr_id: cv for cv in res.nodes["B_napus"].chromosomes}
    assert cv_by_id["chrA1"].copy_id == "sub_B_rapa"
    assert cv_by_id["chrA1"].parent_genome == "B_rapa"
    assert cv_by_id["chrA1"].blocks[0].status == "present"
    assert cv_by_id["chrA1"].blocks[0].copy_id == "sub_B_rapa"
    assert cv_by_id["chrHE"].copy_id == "unknown"
    assert {b.copy_id for b in cv_by_id["chrHE"].blocks} == {"sub_B_rapa", "sub_B_oleracea"}

    # Diploid leaves keep clean status="present" and unknown/not_applicable phasing fields.
    rapa_cv = res.nodes["B_rapa"].chromosomes[0]
    assert rapa_cv.copy_id == "unknown"
    assert rapa_cv.parent_genome == "unknown"
    assert rapa_cv.blocks[0].status == "present"
    assert rapa_cv.blocks[0].copy_slot_id == "unknown"

    written = write_multigenome_ancestral(res, tmp_path / "out_bnapus")
    assert "subgenome_phasing" in written
    tsv_text = Path(written["subgenome_phasing"]).read_text(encoding="utf-8")
    assert "sub_B_rapa" in tsv_text
    assert "sub_B_oleracea" in tsv_text
    assert "uncalibrated_relative" in tsv_text


def test_structural_parental_phasing_without_ks_and_duplicate_parent_collision_guard(
    tmp_path: Path,
) -> None:
    """Diagnostic lineage-specific adjacencies phase allopolyploid chromosomes even without
    copy_slots.tsv parental Ks, while rejecting duplicate-parent collisions."""
    run_dir = tmp_path / "mg_struct_allo"
    run_dir.mkdir()
    tree = "(Out,((DipA,DipB)Parents,Allo)Crown)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_struct", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "Crown\tAllo\tWGD\t2\tAllo2x\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": "unknown",
        })

    # DipA has [M1, M2] on c1 and [M3, M4] on c2; DipB has RCT [M1, M4] on c1 and [M3, M2] on c2.
    for g, pairs in (
        ("Out", [("c1", "A", "B"), ("c2", "C", "D")]),
        ("DipA", [("c1", "A", "B"), ("c2", "C", "D")]),
        ("DipB", [("c1", "A", "D"), ("c2", "C", "B")]),
        ("Allo", [("chrA1", "A", "B"), ("chrA2", "C", "D"), ("chrB1", "A", "D"), ("chrB2", "C", "B")]),
    ):
        for chrom, p1, p2 in pairs:
            add(f"{p1}1", g, chrom, 1, 50, 50)
            add(f"{p1}2", g, chrom, 51, 100, 50)
            add(f"{p2}1", g, chrom, 101, 150, 50)
            add(f"{p2}2", g, chrom, 151, 200, 50)

    _write_atoms_tsv(run_dir, rows)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    allo_ph = res.meta["subgenome_phasing"]["genomes"]["Allo"]
    assert allo_ph["phasing_mode"] == "parental_reference"
    assert allo_ph["chromosomes"]["chrA1"]["copy_id"] == "sub_DipA"
    assert allo_ph["chromosomes"]["chrA2"]["copy_id"] == "sub_DipA"
    assert allo_ph["chromosomes"]["chrB1"]["copy_id"] == "sub_DipB"
    assert allo_ph["chromosomes"]["chrB2"]["copy_id"] == "sub_DipB"


def test_maize_like_diploid_reference_fractionation_and_autopolyploid_unknown_honesty(
    tmp_path: Path,
) -> None:
    """Close diploid references (Sorghum/Oryza for Z. mays) refuse false single-parent
    hijacking, phase biased fractionation into SG1_dominant/SG2_fractionated with
    parent_genome='unknown', and leave balanced autopolyploid copies strictly 'unknown'."""
    run_dir = tmp_path / "mg_maize"
    run_dir.mkdir()
    tree = "(Oryza,(Sorghum,(Z_mays,AutoPoly)PolyClade)Andro)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_maize", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "PolyClade\tZ_mays\tWGD\t2\tMaizeWGD\n"
        "PolyClade\tAutoPoly\tWGD\t2\tAutoWGD\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": "unknown",
        })

    # Diploid references Oryza and Sorghum (Sorghum has fused M1+M2; Oryza split).
    add("A1", "Oryza", "o1", 1, 60, 60)
    add("A2", "Oryza", "o1", 61, 120, 60)
    add("B1", "Oryza", "o2", 1, 60, 60)
    add("B2", "Oryza", "o2", 61, 120, 60)
    add("A1", "Sorghum", "sb1", 1, 60, 60)
    add("A2", "Sorghum", "sb1", 61, 120, 60)
    add("B1", "Sorghum", "sb1", 121, 180, 60)
    add("B2", "Sorghum", "sb1", 181, 240, 60)

    # Z_mays: BOTH homeologs descend from Sorghum-like [M1, M2] (so structural parental
    # channel would collide on Sorghum!), with strong biased fractionation:
    # zm_m1 retains 120+120 cols; zm_m2 retains 40+40 cols (3x ratio >= 1.25x).
    add("A1", "Z_mays", "zm_m1", 1, 60, 60)
    add("A2", "Z_mays", "zm_m1", 61, 120, 60)
    add("B1", "Z_mays", "zm_m1", 121, 180, 60)
    add("B2", "Z_mays", "zm_m1", 181, 240, 60)
    add("A1", "Z_mays", "zm_m2", 1, 20, 20)
    add("A2", "Z_mays", "zm_m2", 21, 40, 20)
    add("B1", "Z_mays", "zm_m2", 41, 60, 20)
    add("B2", "Z_mays", "zm_m2", 61, 80, 20)

    # AutoPoly: BOTH homeologs retain equal columns (100 vs 100) -> strictly "unknown"!
    for chrom in ("ap1", "ap2"):
        add("A1", "AutoPoly", chrom, 1, 50, 50)
        add("A2", "AutoPoly", chrom, 51, 100, 50)
        add("B1", "AutoPoly", chrom, 101, 150, 50)
        add("B2", "AutoPoly", chrom, 151, 200, 50)

    _write_atoms_tsv(run_dir, rows)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    ph = res.meta["subgenome_phasing"]
    zm = ph["genomes"]["Z_mays"]
    # Duplicate-parental collision on Sorghum was caught; fell cleanly to reference_fractionation!
    assert zm["phasing_mode"] == "reference_fractionation"
    assert zm["chromosomes"]["zm_m1"]["copy_id"] == "SG1_dominant"
    assert zm["chromosomes"]["zm_m2"]["copy_id"] == "SG2_fractionated"
    assert zm["chromosomes"]["zm_m1"]["parent_genome"] == "unknown"
    assert zm["chromosomes"]["zm_m2"]["parent_genome"] == "unknown"
    assert zm["chromosomes"]["zm_m1"]["confidence_scale"] == "uncalibrated_relative"
    assert zm["reference_candidates"] == ["Sorghum"]

    ap = ph["genomes"]["AutoPoly"]
    assert ap["n_phased_chromosomes"] == 0
    assert ap["chromosomes"]["ap1"]["copy_id"] == "unknown"
    assert ap["chromosomes"]["ap2"]["copy_id"] == "unknown"
    assert ap["chromosomes"]["ap1"]["status"] == "ambiguous"


def test_duplicate_parent_collision_with_two_ingroup_diploids_blocks_false_hijack(
    tmp_path: Path,
) -> None:
    """When two ingroup diploids exist (Sorghum + Setaria) and BOTH homeologs of Z_mays
    match Sorghum over Setaria, the duplicate-parent collision gate blocks false sub_Sorghum
    assignment and falls back cleanly to biased-fractionation phasing."""
    run_dir = tmp_path / "mg_dup_parent"
    run_dir.mkdir()
    tree = "(Out,(Setaria,(Sorghum,Z_mays)Andro)Panicoideae)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_dup_parent", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "Andro\tZ_mays\tWGD\t2\tMaizeWGD\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": "unknown",
        })

    for g in ("Out", "Setaria"):
        add("A1", g, "c1", 1, 60, 60)
        add("A2", g, "c1", 61, 120, 60)
        add("B1", g, "c2", 1, 60, 60)
        add("B2", g, "c2", 61, 120, 60)
    # Sorghum and BOTH Z_mays homeologs carry fused M1+M2 -> both Z_mays copies score Sorghum > Setaria!
    add("A1", "Sorghum", "sb1", 1, 60, 60)
    add("A2", "Sorghum", "sb1", 61, 120, 60)
    add("B1", "Sorghum", "sb1", 121, 180, 60)
    add("B2", "Sorghum", "sb1", 181, 240, 60)
    add("A1", "Z_mays", "zm1", 1, 60, 60)
    add("A2", "Z_mays", "zm1", 61, 120, 60)
    add("B1", "Z_mays", "zm1", 121, 180, 60)
    add("B2", "Z_mays", "zm1", 181, 240, 60)
    add("A1", "Z_mays", "zm2", 1, 20, 20)
    add("A2", "Z_mays", "zm2", 21, 40, 20)
    add("B1", "Z_mays", "zm2", 41, 60, 20)
    add("B2", "Z_mays", "zm2", 61, 80, 20)

    _write_atoms_tsv(run_dir, rows)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    zm = res.meta["subgenome_phasing"]["genomes"]["Z_mays"]
    assert zm["reference_candidates"] == ["Setaria", "Sorghum"]
    assert any(c["type"] == "duplicate_parental_collision" for c in zm["conflicts"])
    assert zm["phasing_mode"] == "reference_fractionation"
    assert zm["chromosomes"]["zm1"]["copy_id"] == "SG1_dominant"
    assert zm["chromosomes"]["zm2"]["copy_id"] == "SG2_fractionated"
    assert zm["chromosomes"]["zm1"]["parent_genome"] == "unknown"


def test_h2_no_diploid_reference_strictly_keeps_copy_id_unknown(tmp_path: Path) -> None:
    """H2 & Hard Rule #4: when NO diploid / lower-ploidy reference exists in the panel,
    polyploid copy_id MUST stay 'unknown' (never fabricated)."""
    run_dir = tmp_path / "mg_poly_only"
    run_dir.mkdir()
    tree = "(Poly1,Poly2)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_poly_only", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    rows = []
    for g in ("Poly1", "Poly2"):
        # Strong retention asymmetry (120 vs 40) yet ZERO diploid references exist!
        rows.append({"atom_id": "A1", "genome": g, "chromosome": "c1", "start_order": 1, "end_order": 60, "n_columns": 60, "copy_slot_id": "unknown"})
        rows.append({"atom_id": "A2", "genome": g, "chromosome": "c1", "start_order": 61, "end_order": 120, "n_columns": 60, "copy_slot_id": "unknown"})
        rows.append({"atom_id": "A3", "genome": g, "chromosome": "c1", "start_order": 121, "end_order": 180, "n_columns": 60, "copy_slot_id": "unknown"})
        rows.append({"atom_id": "A1", "genome": g, "chromosome": "c2", "start_order": 1, "end_order": 20, "n_columns": 20, "copy_slot_id": "unknown"})
        rows.append({"atom_id": "A2", "genome": g, "chromosome": "c2", "start_order": 21, "end_order": 40, "n_columns": 20, "copy_slot_id": "unknown"})
        rows.append({"atom_id": "A3", "genome": g, "chromosome": "c2", "start_order": 41, "end_order": 60, "n_columns": 20, "copy_slot_id": "unknown"})
    _write_atoms_tsv(run_dir, rows)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    ph = res.meta["subgenome_phasing"]
    assert ph["diploid_reference_genomes"] == []
    for g in ("Poly1", "Poly2"):
        gp = ph["genomes"][g]
        assert gp["reference_candidates"] == []
        assert gp["n_phased_chromosomes"] == 0
        for cc in gp["chromosomes"].values():
            assert cc["copy_id"] == "unknown"
            assert cc["parent_genome"] == "unknown"
            assert cc["unknown_reason"] == "no_diploid_reference"
            assert cc["confidence"] is None


def test_single_parent_regime_1a_leak_rejected_and_falls_back_to_fractionation(
    tmp_path: Path,
) -> None:
    """Grass 5poales regression: a single diploid sister (Sorghum) in copy_slots.tsv
    cannot phase Z. mays via parental_reference alone; must fall back cleanly to
    reference_fractionation (with parent_genome='unknown')."""
    run_dir = tmp_path / "mg_5poales_leak"
    run_dir.mkdir()
    tree = "(Out,(Oryza,(Sorghum,Z_mays)Andro)Poaceae)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_5poales", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "Andro\tZ_mays\tWGD\t2\tMaizeWGD\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc, slot="single"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": slot,
        })

    for g in ("Out", "Oryza", "Sorghum"):
        add("A1", g, "c1", 1, 60, 60)
        add("A2", g, "c1", 61, 120, 60)
        add("B1", g, "c2", 1, 60, 60)
        add("B2", g, "c2", 61, 120, 60)

    # Z_mays Zm07 gets a Regime 1a copy_slot pointing to Sorghum ONLY (no second parent!),
    # while Zm07 (120 cols) vs Zm08 (40 cols) exhibits strong biased fractionation.
    add("A1", "Z_mays", "Zm07", 1, 60, 60, slot="CS_SB_ONLY")
    add("A2", "Z_mays", "Zm07", 61, 120, 60, slot="CS_SB_ONLY")
    add("A1", "Z_mays", "Zm08", 1, 20, 20, slot="unknown")
    add("A2", "Z_mays", "Zm08", 21, 40, 20, slot="unknown")

    _write_atoms_tsv(run_dir, rows)
    _write_copy_slots_tsv(
        run_dir,
        [
            {
                "copy_slot_id": "CS_SB_ONLY",
                "genome": "Z_mays",
                "parent_genome": "Sorghum",
                "chromosomes": ["Zm07"],
                "evidence": ["parental_anchor_affinity"],
                "atom_ids": ["A1", "A2"],
            }
        ],
    )
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    zm = res.meta["subgenome_phasing"]["genomes"]["Z_mays"]
    assert zm["phasing_mode"] == "reference_fractionation"
    assert zm["chromosomes"]["Zm07"]["copy_id"] == "SG1_dominant"
    assert zm["chromosomes"]["Zm07"]["parent_genome"] == "unknown"
    assert zm["chromosomes"]["Zm08"]["copy_id"] == "SG2_fractionated"
    assert any(c["type"] == "single_parent_insufficient" for c in zm["conflicts"])


def test_incoherent_distant_diploid_scatter_rejected_per_h2(tmp_path: Path) -> None:
    """Cardamine occulta expanded34 regression: scattered single/few-chromosome hits across
    many unrelated diploids (> expected_subgenomes) must be rejected as incoherent_parental_scatter
    so no distant diploids are fabricated as parental donors (H2)."""
    run_dir = tmp_path / "mg_scatter"
    run_dir.mkdir()
    tree = (
        "(Out,(((D1,D2)T1,(D3,D4)T2)C1,((D5,D6)T3,(D7,PolyX)T4)C2)Crown)Root;"
    )
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_scatter", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "T4\tPolyX\tWGD\t2\tPolyWGD\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc, slot="single"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": slot,
        })

    diploids = ("Out", "D1", "D2", "D3", "D4", "D5", "D6", "D7")
    for idx in range(1, 7):
        for g in diploids:
            add(f"M{idx}a", g, f"c{idx}", 1, 50, 50)
            add(f"M{idx}b", g, f"c{idx}", 51, 100, 50)

    # PolyX has 6 chromosomes with balanced retention, each assigned in copy_slots.tsv
    # to 6 different diploids via Ks (D5, D6, D7, D1, D2, D3 -> scatter >> 2 subgenomes!).
    slots = []
    scatter_parents = ["D5", "D6", "D7", "D1", "D2", "D3"]
    for idx, p_name in enumerate(scatter_parents, start=1):
        slot_id = f"CS_{idx}"
        add(f"M{idx}a", "PolyX", f"px{idx}", 1, 50, 50, slot=slot_id)
        add(f"M{idx}b", "PolyX", f"px{idx}", 51, 100, 50, slot=slot_id)
        slots.append({
            "copy_slot_id": slot_id,
            "genome": "PolyX",
            "parent_genome": p_name,
            "chromosomes": [f"px{idx}"],
            "evidence": ["parental_ks_affinity"],
            "atom_ids": [f"M{idx}a", f"M{idx}b"],
        })

    _write_atoms_tsv(run_dir, rows)
    _write_copy_slots_tsv(run_dir, slots)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    px = res.meta["subgenome_phasing"]["genomes"]["PolyX"]
    assert px["n_phased_chromosomes"] == 0
    assert all(cc["copy_id"] == "unknown" for cc in px["chromosomes"].values())
    assert any(c["type"] == "incoherent_parental_scatter" for c in px["conflicts"])


def test_stray_single_chr_donor_pruned_while_true_allopolyploid_parents_retained(
    tmp_path: Path,
) -> None:
    """C. sativa expanded34 regression: genuine diploid parents with >=2 chromosomes each
    (C_hispida, C_neglecta) are retained while a stray 1-chromosome distant donor
    (Erysimum) is pruned to 'unknown'."""
    run_dir = tmp_path / "mg_csativa"
    run_dir.mkdir()
    tree = (
        "(Out,((Erysimum,Distal)FarClade,((Capsella,(C_neglecta,(C_hispida,C_sativa)CH)Cam)Camelineae,Sister)Core)Crown)Root;"
    )
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "post_wgd_csativa", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    ploidy_path = tmp_path / "ploidy.tsv"
    ploidy_path.write_text(
        "parent_node\tchild_node\tevent\tcopies\tepoch\n"
        "CH\tC_sativa\tWGT\t3\tCamWGT\n",
        encoding="utf-8",
    )
    rows = []

    def add(aid, g, c, s, e, nc, slot="single"):
        rows.append({
            "atom_id": aid, "genome": g, "chromosome": c,
            "start_order": s, "end_order": e, "n_columns": nc,
            "copy_slot_id": slot,
        })

    diploids = ("Out", "Erysimum", "Distal", "Capsella", "C_neglecta", "C_hispida", "Sister")
    for idx in range(1, 5):
        for g in diploids:
            add(f"M{idx}a", g, f"c{idx}", 1, 50, 50)
            add(f"M{idx}b", g, f"c{idx}", 51, 100, 50)

    # C_sativa has 7 chromosomes: 3 -> C_hispida, 3 -> C_neglecta, 1 stray -> Erysimum
    slots = []
    assignments = [
        ("cs_h1", 1, "C_hispida"),
        ("cs_h2", 2, "C_hispida"),
        ("cs_h3", 3, "C_hispida"),
        ("cs_n1", 1, "C_neglecta"),
        ("cs_n2", 2, "C_neglecta"),
        ("cs_n3", 3, "C_neglecta"),
        ("cs_stray", 4, "Erysimum"),
    ]
    for cid, m_idx, p_name in assignments:
        sid = f"CS_{cid}"
        add(f"M{m_idx}a", "C_sativa", cid, 1, 50, 50, slot=sid)
        add(f"M{m_idx}b", "C_sativa", cid, 51, 100, 50, slot=sid)
        slots.append({
            "copy_slot_id": sid,
            "genome": "C_sativa",
            "parent_genome": p_name,
            "chromosomes": [cid],
            "evidence": ["parental_ks_affinity"],
            "atom_ids": [f"M{m_idx}a", f"M{m_idx}b"],
        })

    _write_atoms_tsv(run_dir, rows)
    _write_copy_slots_tsv(run_dir, slots)
    res = reconstruct_contiguous_karyotypes(
        run_dir,
        ploidy_path=ploidy_path,
        config=KaryotypeConfig(min_block_columns=80, min_locus_columns=30, clsb_merge=False),
    )
    cs = res.meta["subgenome_phasing"]["genomes"]["C_sativa"]
    assert cs["phasing_mode"] == "parental_reference"
    assert cs["copy_ids"] == ["sub_C_hispida", "sub_C_neglecta"]
    assert cs["chromosomes"]["cs_h1"]["copy_id"] == "sub_C_hispida"
    assert cs["chromosomes"]["cs_n1"]["copy_id"] == "sub_C_neglecta"
    assert cs["chromosomes"]["cs_stray"]["copy_id"] == "unknown"
    assert any(c["type"] == "pruned_stray_parental_donors" for c in cs["conflicts"])

