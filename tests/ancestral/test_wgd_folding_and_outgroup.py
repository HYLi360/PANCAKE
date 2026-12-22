#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for ancient-polyploid wgd_folding and multi-outgroup polarization."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from pancake.ancestral.outgroup import (
    MultiOutgroupPolarizationConfig,
    _spanning_outgroup_corroboration,
    node_relative_outgroup_clades,
    polarize_multi_outgroup_adjacencies,
)
from pancake.ancestral.wgd_folding import (
    PreWGDFoldConfig,
    discover_paralog_ks_epochs,
    fold_pre_wgd_protochromosomes,
)
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.sim.tree import TreeNode


# ---------------------------------------------------------------------------
# Helpers for synthetic ancient-polyploid panels
# ---------------------------------------------------------------------------

def _make_panel_and_cars(
    genomes: list[str],
    n_cars: int,
    genes_per_car: int = 100,
    car_names: list[str] | None = None,
) -> tuple[dict[str, list[str]], Panel, dict[tuple[str, str], str]]:
    names = car_names or [f"CAR{i:02d}" for i in range(1, n_cars + 1)]
    cars = {cid: [f"B_{cid}"] for cid in names}
    genes: list[Gene] = []
    g2b: dict[tuple[str, str], str] = {}
    for g in genomes:
        for cid in names:
            chrom = f"{g}_{cid}"
            for k in range(1, genes_per_car + 1):
                gid = f"{g}_{cid}_g{k:03d}"
                genes.append(Gene(g, gid, chrom, k))
                g2b[(g, gid)] = f"B_{cid}"
    return cars, Panel(genes), g2b


def _paralog_blk(
    panel: Panel,
    genome: str,
    c1: str,
    c2: str,
    orders1: list[int],
    orders2: list[int],
    *,
    score: float = 500.0,
):
    anchors = [
        (f"{genome}_{c1}_g{o1:03d}", f"{genome}_{c2}_g{o2:03d}")
        for o1, o2 in zip(orders1, orders2, strict=True)
    ]
    return make_block(
        panel,
        genome,
        genome,
        f"{genome}_{c1}",
        f"{genome}_{c2}",
        anchors,
        score=score,
    )


# ---------------------------------------------------------------------------
# 1. Deepened wgd_folding tests (Ks epoch discovery, balanced scoring,
#    disjoint spans, bipartite staggered breaks, permutation invariance)
# ---------------------------------------------------------------------------

def test_discover_paralog_ks_epochs_separates_stacked_wgds_and_saturated_tail():
    """KDE epoch discovery separates recent WGD, ancient WGD, and older gamma
    shadows while excluding saturated Ks>=3.0 and preserving unknown blocks."""
    cars, panel, _g2b = _make_panel_and_cars(["DipA", "DipB", "PolyG"], n_cars=6, genes_per_car=40)
    blocks = []
    ks_index: dict[tuple[tuple[str, str], tuple[str, str]], float] = {}

    def _add(genome: str, c1: str, c2: str, ks_val: float | None, n: int = 20):
        blk = _paralog_blk(panel, genome, c1, c2, list(range(1, n + 1)), list(range(1, n + 1)))
        blocks.append(blk)
        if ks_val is not None:
            for idx, a in enumerate(blk.anchors):
                # Slight deterministic spread within the epoch
                ks_index[(a.gene1, a.gene2)] = round(ks_val + (idx % 3 - 1) * 0.015, 4)

    # Recent lineage-specific WGD in PolyG (~0.14)
    _add("PolyG", "CAR01", "CAR02", 0.13, 25)
    _add("PolyG", "CAR03", "CAR04", 0.15, 25)
    _add("PolyG", "CAR05", "CAR06", 0.14, 25)
    # Shared ancient WGD across all 3 genomes (~0.65)
    for g in ("DipA", "DipB", "PolyG"):
        _add(g, "CAR01", "CAR03", 0.62, 22)
        _add(g, "CAR02", "CAR04", 0.66, 22)
        _add(g, "CAR05", "CAR06", 0.69, 20)
    # Older ancient gamma shadow (~1.85)
    for g in ("DipA", "DipB"):
        _add(g, "CAR01", "CAR05", 1.82, 18)
        _add(g, "CAR02", "CAR06", 1.90, 18)
    # Saturated tail block (Ks=3.40 -> must be excluded from peak fitting)
    _add("DipA", "CAR03", "CAR05", 3.40, 16)
    # Block with no Ks -> must be counted as unknown (Hard Rule #4)
    _add("DipB", "CAR03", "CAR06", None, 15)

    res = discover_paralog_ks_epochs(
        blocks,
        ks_index,
        min_ancient_ks=0.25,
        max_ancient_ks=1.40,
        min_supporting_genomes=2,
    )
    assert res["status"] == "discovered"
    assert res["n_blocks_ks_saturated"] == 1
    assert res["n_blocks_ks_unknown"] == 1
    assert len(res["layers"]) >= 3
    rec_win = res["recommended_window"]
    assert rec_win is not None
    lo, hi = rec_win
    # Window cleanly captures ancient WGD (~0.65) while excluding recent (~0.14) and gamma (~1.85)
    assert 0.25 < lo < 0.60
    assert 0.72 < hi < 1.60
    assert "PolyG" in res["per_genome_layers"]
    assert len(res["per_genome_layers"]["PolyG"]) >= 2


def test_auto_ks_window_gates_recent_and_older_wgd_layers_in_folding():
    """auto_ks_window automatically filters recent-WGD and older-shadow layers
    without manual ks_min/ks_max, and stays unknown when ks_index is absent."""
    cars, panel, g2b = _make_panel_and_cars(["DipA", "DipB", "PolyG"], n_cars=4, genes_per_car=40)
    blocks = []
    ks_index: dict[tuple[tuple[str, str], tuple[str, str]], float] = {}

    def _add(genome: str, c1: str, c2: str, ks_val: float, n: int = 22):
        blk = _paralog_blk(panel, genome, c1, c2, list(range(1, n + 1)), list(range(1, n + 1)))
        blocks.append(blk)
        for a in blk.anchors:
            ks_index[(a.gene1, a.gene2)] = ks_val

    # True ancient WGD pairs: CAR01-CAR02 and CAR03-CAR04 (Ks ~ 0.68)
    for g in ("DipA", "DipB", "PolyG"):
        _add(g, "CAR01", "CAR02", 0.66, 24)
        _add(g, "CAR03", "CAR04", 0.70, 24)
    # Conflicting recent WGD translocation in PolyG: CAR01-CAR03 (Ks = 0.14, strong anchors!)
    _add("PolyG", "CAR01", "CAR03", 0.14, 35)
    # Conflicting older gamma shadow in DipA/DipB: CAR02-CAR03 (Ks = 1.90)
    for g in ("DipA", "DipB"):
        _add(g, "CAR02", "CAR03", 1.90, 22)

    cfg = PreWGDFoldConfig(
        auto_ks_window=True,
        auto_ks_min_median=0.25,
        auto_ks_max_median=1.35,
        min_paralog_anchors=15,
        min_supporting_genomes=2,
        downweight_genomes=("PolyG",),
    )
    res = fold_pre_wgd_protochromosomes(
        cars, g2b, blocks, ks_index=ks_index, config=cfg, node_id="A8", panel=panel
    )
    assert res.unresolved_ties == []
    group_sets = {frozenset(g.member_cars): g.status for g in res.groups}
    assert group_sets == {
        frozenset({"CAR01", "CAR02"}): "paired_1to1",
        frozenset({"CAR03", "CAR04"}): "paired_1to1",
    }
    assert res.summary["n_blocks_ks_outside_window"] == 3
    assert res.summary["effective_ks_window"] is not None

    # Without ks_index, auto_ks_window must stay unknown (Hard Rule #4) rather than crash/fabricate
    res_no_ks = fold_pre_wgd_protochromosomes(
        cars, g2b, blocks, ks_index=None, config=cfg, node_id="A8", panel=panel
    )
    assert res_no_ks.summary["effective_ks_window"] is None
    assert res_no_ks.summary["ks_epoch_discovery"]["status"] == "unknown"


def test_genome_balanced_scoring_and_downweighting_neutralizes_polyploid_dominance():
    """genome_balanced scoring + downweighting prevents a single high-copy recent
    polyploid from overwhelming multi-diploid consensus."""
    cars, panel, g2b = _make_panel_and_cars(["Dip1", "Dip2", "Dip3", "Poly4x"], n_cars=3, genes_per_car=120)
    blocks = []
    # 3 diploids each support CAR01-CAR02 with 20 anchors (60 raw total)
    for g in ("Dip1", "Dip2", "Dip3"):
        blocks.append(_paralog_blk(panel, g, "CAR01", "CAR02", list(range(1, 21)), list(range(1, 21))))
    # Poly4x has huge raw anchor mass on CAR01-CAR03 (110 anchors) + 25 on CAR01-CAR02
    blocks.append(_paralog_blk(panel, "Poly4x", "CAR01", "CAR03", list(range(1, 111)), list(range(1, 111))))
    blocks.append(_paralog_blk(panel, "Poly4x", "CAR01", "CAR02", list(range(1, 26)), list(range(1, 26))))

    # Under naive raw_anchors (min_supporting_genomes=1), Poly4x's 110 anchors beats diploids' 85!
    raw_res = fold_pre_wgd_protochromosomes(
        cars, g2b, blocks, config=PreWGDFoldConfig(scoring_mode="raw_anchors", min_paralog_anchors=10)
    )
    raw_groups = {frozenset(g.member_cars): g.status for g in raw_res.groups}
    assert frozenset({"CAR01", "CAR02"}) not in raw_groups

    # Under genome_balanced + downweight_genomes=("Poly4x",), 3 diploids cleanly win!
    bal_cfg = PreWGDFoldConfig(
        scoring_mode="genome_balanced",
        downweight_genomes=("Poly4x",),
        downweight_factor=0.25,
        min_paralog_anchors=10,
    )
    bal_res = fold_pre_wgd_protochromosomes(cars, g2b, blocks, config=bal_cfg, panel=panel)
    bal_groups = {frozenset(g.member_cars): g.status for g in bal_res.groups}
    assert bal_groups[frozenset({"CAR01", "CAR02"})] == "paired_1to1"
    assert bal_groups[frozenset({"CAR03"})] == "ambiguous_tie"


def test_disjoint_star_spans_accepts_fission_and_rejects_overlapping_fractionation():
    """enforce_disjoint_star_spans accepts true fission stars hitting disjoint
    regions of hub, but rejects overlapping complementary-fractionation paralogs
    on the same region of hub (Hard Rule #7)."""
    cars, panel, g2b = _make_panel_and_cars(["G1", "G2"], n_cars=3, genes_per_car=100)

    # Case A: True fission star — CAR02 hits CAR01[1..45], CAR03 hits CAR01[56..100]
    fission_blocks = []
    for g in ("G1", "G2"):
        fission_blocks.append(
            _paralog_blk(panel, g, "CAR01", "CAR02", list(range(1, 46)), list(range(1, 46)))
        )
        fission_blocks.append(
            _paralog_blk(panel, g, "CAR01", "CAR03", list(range(56, 101)), list(range(1, 46)))
        )
    cfg = PreWGDFoldConfig(
        enforce_disjoint_star_spans=True,
        max_span_overlap=0.30,
        min_paralog_anchors=10,
    )
    res_ok = fold_pre_wgd_protochromosomes(cars, g2b, fission_blocks, config=cfg, panel=panel)
    assert res_ok.unresolved_ties == []
    assert len(res_ok.groups) == 1
    assert res_ok.groups[0].status == "multi_way_paleolog"
    assert res_ok.groups[0].hub_car == "CAR01"
    assert res_ok.groups[0].max_span_overlap == 0.0
    assert res_ok.groups[0].sister_partitions == (("CAR01",), ("CAR02", "CAR03"))

    # Case B: Complementary fractionation on SAME region of CAR01 —
    # CAR02 hits odd genes 1,3,5..89; CAR03 hits even genes 2,4,6..90!
    # Gene sets are disjoint, yet coordinate intervals overlap ~99% -> MUST stay ambiguous_tie!
    frac_blocks = []
    for g in ("G1", "G2"):
        frac_blocks.append(
            _paralog_blk(panel, g, "CAR01", "CAR02", list(range(1, 90, 2)), list(range(1, 46)))
        )
        frac_blocks.append(
            _paralog_blk(panel, g, "CAR01", "CAR03", list(range(2, 91, 2)), list(range(1, 46)))
        )
    res_ov = fold_pre_wgd_protochromosomes(cars, g2b, frac_blocks, config=cfg, panel=panel)
    assert all(g.status == "ambiguous_tie" for g in res_ov.groups)
    assert len(res_ov.unresolved_ties) == 3
    assert any("overlapping_paleolog_spans" in g.ambiguity_reasons for g in res_ov.groups)


def test_bipartite_staggered_break_folding_and_hard_rule7_guards():
    """allow_bipartite_staggered_groups folds clean 2-colorable disjoint-span
    staggered-break homeologs {C1a, C1b} <-> {C2a, C2b}, while strictly
    rejecting non-bipartite triangles, external competition, and Ks epoch mismatches."""
    car_names = ["C1a", "C1b", "C2a", "C2b", "T1", "T2", "T3"]
    cars, panel, g2b = _make_panel_and_cars(["G1", "G2"], n_cars=7, genes_per_car=100, car_names=car_names)
    blocks = []
    ks_index: dict[tuple[tuple[str, str], tuple[str, str]], float] = {}

    def _add(c1: str, c2: str, o1: list[int], o2: list[int], ks_val: float):
        for g in ("G1", "G2"):
            blk = _paralog_blk(panel, g, c1, c2, o1, o2)
            blocks.append(blk)
            for a in blk.anchors:
                ks_index[(a.gene1, a.gene2)] = ks_val

    # Clean 2x2 staggered-break component:
    # C1a [1..40] <-> C2a [1..40]
    # C1b [1..40] <-> C2a [60..99]   (disjoint on C2a!)
    # C1b [60..99] <-> C2b [1..40]   (disjoint on C1b!)
    _add("C1a", "C2a", list(range(1, 41)), list(range(1, 41)), 0.64)
    _add("C1b", "C2a", list(range(1, 41)), list(range(60, 100)), 0.66)
    _add("C1b", "C2b", list(range(60, 100)), list(range(1, 41)), 0.68)

    # Non-bipartite triangle tie among T1, T2, T3 (even with disjoint spans!) -> MUST stay ambiguous!
    _add("T1", "T2", list(range(1, 36)), list(range(1, 36)), 0.65)
    _add("T2", "T3", list(range(60, 95)), list(range(1, 36)), 0.65)
    _add("T1", "T3", list(range(60, 95)), list(range(60, 95)), 0.65)

    cfg = PreWGDFoldConfig.ancient_polyploid(
        ks_min=0.40,
        ks_max=1.10,
        min_paralog_anchors=15,
        min_supporting_genomes=2,
        max_group_size=6,
    )
    res = fold_pre_wgd_protochromosomes(
        cars, g2b, blocks, ks_index=ks_index, config=cfg, node_id="A8", panel=panel
    )
    by_members = {frozenset(g.member_cars): g for g in res.groups}
    stg = by_members[frozenset({"C1a", "C1b", "C2a", "C2b"})]
    assert stg.status == "bipartite_paleolog"
    assert stg.sister_partitions == (("C1a", "C1b"), ("C2a", "C2b"))
    assert stg.max_span_overlap == 0.0
    # Triangle MUST remain open (Hard Rule #7)
    for t in ("T1", "T2", "T3"):
        assert by_members[frozenset({t})].status == "ambiguous_tie"

    # Guard: Ks epoch mismatch inside staggered component rejects grouping
    ks_mismatch = dict(ks_index)
    for blk in blocks:
        if blk.chromosome1.endswith("C1b") and blk.chromosome2.endswith("C2b"):
            for a in blk.anchors:
                ks_mismatch[(a.gene1, a.gene2)] = 1.95
    cfg_no_win = PreWGDFoldConfig(
        scoring_mode="genome_balanced",
        enforce_disjoint_star_spans=True,
        allow_bipartite_staggered_groups=True,
        max_group_ks_ratio=2.0,
        min_paralog_anchors=15,
        min_supporting_genomes=2,
        max_group_size=6,
    )
    res_mm = fold_pre_wgd_protochromosomes(
        cars, g2b, blocks, ks_index=ks_mismatch, config=cfg_no_win, node_id="A8", panel=panel
    )
    assert all(g.status == "ambiguous_tie" for g in res_mm.groups)
    assert any("ks_epoch_mismatch" in g.ambiguity_reasons for g in res_mm.groups)


def test_wgd_folding_label_permutation_invariance_and_literal_text_rule8():
    """Fixes the Pass 3 alphabetical-order bug: renaming CARs arbitrarily (including
    numeric/NA literal strings per Rule #8) yields identical groupings & ambiguity reasons."""
    def _run_with_labels(labels: list[str]):
        c_hub, c_l1, c_l2, c_tie, c_tail = labels
        cars, panel, g2b = _make_panel_and_cars(["G1", "G2"], n_cars=5, genes_per_car=60, car_names=labels)
        blocks = []
        for g in ("G1", "G2"):
            # Clean 1:1 pair: c_hub <-> c_l1 (50 anchors)
            blocks.append(_paralog_blk(panel, g, c_hub, c_l1, list(range(1, 51)), list(range(1, 51))))
            # c_l2 is tied between already-grouped c_l1 (25 anchors) and unassigned c_tie (23 anchors)
            blocks.append(_paralog_blk(panel, g, c_l2, c_l1, list(range(1, 26)), list(range(1, 26))))
            blocks.append(_paralog_blk(panel, g, c_l2, c_tie, list(range(30, 53)), list(range(1, 24))))
            # c_tail points to c_tie (15 anchors)
            blocks.append(_paralog_blk(panel, g, c_tail, c_tie, list(range(1, 16)), list(range(30, 45))))
        res = fold_pre_wgd_protochromosomes(
            cars, g2b, blocks, config=PreWGDFoldConfig(min_paralog_anchors=10), node_id="Anc"
        )
        # Verify byte-identical determinism
        res2 = fold_pre_wgd_protochromosomes(
            cars, g2b, blocks, config=PreWGDFoldConfig(min_paralog_anchors=10), node_id="Anc"
        )
        assert json.dumps(res.to_dict(), sort_keys=True) == json.dumps(res2.to_dict(), sort_keys=True)
        inv = {lbl: f"ROLE_{idx}" for idx, lbl in enumerate(labels)}
        canonical = sorted(
            (
                tuple(sorted(inv[c] for c in g.member_cars)),
                g.status,
                g.ambiguity_reasons,
            )
            for g in res.groups
        )
        return res, canonical

    _, canon_a = _run_with_labels(["A_hub", "B_l1", "C_l2", "D_tie", "E_tail"])
    _, canon_b = _run_with_labels(["Z_hub", "Y_l1", "X_l2", "A_tie", "B_tail"])
    res_num, canon_c = _run_with_labels(["1", "01", "2", "02", "NA"])

    assert canon_a == canon_b == canon_c
    # Verify "1" and "01" and "NA" stayed literal distinct strings (Hard Rule #8)
    assert set(res_num.input_cars) == {"1", "01", "2", "02", "NA"}
    # Crucially, c_tie's top partner is c_l2 (an ambiguous_tie, NOT a stronger group!),
    # so c_tie MUST NOT falsely receive "top_partner_claimed_by_stronger_group"!
    role_map = {m: (st, rsn) for m, st, rsn in canon_a}
    assert role_map[("ROLE_3",)][0] == "ambiguous_tie"
    assert "top_partner_claimed_by_stronger_group" not in role_map[("ROLE_3",)][1]
    assert "top_partner_unresolved_tie" in role_map[("ROLE_3",)][1]


# ---------------------------------------------------------------------------
# 2. Multi-outgroup clade-aware polarization tests
# ---------------------------------------------------------------------------

def test_node_relative_outgroup_clades_legume_and_sunflower_trees():
    """node_relative_outgroup_clades discovers exact independent outgroup clades
    ordered proximal-to-distal on real Legume and Sunflower topologies."""
    legume_tree = TreeNode.from_newick(
        "(Prunus_persica,((Arachis_duranensis,Arachis_ipaensis)A1,"
        "((Cajanus_cajan,(Glycine_max,(Phaseolus_vulgaris,Vigna_radiata)A4)A5)A6,"
        "(Lotus_japonicus,(Medicago_truncatula,Cicer_arietinum)A2)A3)A7)A8)Root;"
    )
    legume_genomes = {n.name for n in legume_tree.traverse("preorder") if n.is_leaf()}

    clades_a8 = node_relative_outgroup_clades(legume_tree, "A8", legume_genomes)
    assert clades_a8 == [{"clade_id": "Prunus_persica", "step_depth": 1, "leaves": ("Prunus_persica",)}]

    clades_a7 = node_relative_outgroup_clades(legume_tree, "A7", legume_genomes)
    assert clades_a7 == [
        {"clade_id": "A1", "step_depth": 1, "leaves": ("Arachis_duranensis", "Arachis_ipaensis")},
        {"clade_id": "Prunus_persica", "step_depth": 2, "leaves": ("Prunus_persica",)},
    ]

    clades_a6 = node_relative_outgroup_clades(legume_tree, "A6", legume_genomes)
    assert [c["clade_id"] for c in clades_a6] == ["A3", "A1", "Prunus_persica"]
    assert [c["step_depth"] for c in clades_a6] == [1, 2, 3]

    assert node_relative_outgroup_clades(legume_tree, "Root", legume_genomes) == []
    with pytest.raises(ValueError, match="not found"):
        node_relative_outgroup_clades(legume_tree, "NoSuchNode", legume_genomes)

    sun_tree = TreeNode.from_newick(
        "(Lactuca_sativa,(Mikania_micrantha,((H_annuus,H_argophyllus)A_ann_arg,"
        "(H_debilis,H_anomalus)A_pet_clade)A_Hel)A_Heliantheae)Root;"
    )
    sun_genomes = {n.name for n in sun_tree.traverse("preorder") if n.is_leaf()}
    clades_hel = node_relative_outgroup_clades(sun_tree, "A_Hel", sun_genomes)
    assert clades_hel == [
        {"clade_id": "Mikania_micrantha", "step_depth": 1, "leaves": ("Mikania_micrantha",)},
        {"clade_id": "Lactuca_sativa", "step_depth": 2, "leaves": ("Lactuca_sativa",)},
    ]


def test_multi_outgroup_clade_voting_prevents_sister_clade_outvoting_and_keeps_ties_open():
    """Clade-aware voting prevents a 2-species sister outgroup clade from 2-vs-1
    outvoting an independent deeper outgroup, handles within-clade splits,
    enforces Hard Rule #4 (absent != unknown) and Hard Rule #7 (extremity conflicts)."""
    tree = TreeNode.from_newick(
        "(OutDeep,((Sister1,Sister2)SisClade,(In1,In2)Target)Parent)Root;"
    )
    j_anc = (("B1", "t"), ("B2", "h"))
    j_der = (("B1", "t"), ("B2", "t"))
    j_split_a = (("B3", "t"), ("B4", "h"))
    j_split_b = (("B3", "t"), ("B4", "t"))
    j_single = (("B5", "t"), ("B6", "h"))
    j_ext_a = (("B7", "t"), ("B8", "h"))
    j_ext_b = (("B7", "t"), ("B9", "h"))
    # Pair-tied on B10~B11 plus a 3rd partner B10:t~B12:h on same extremity B10:t
    j_pt1 = (("B10", "t"), ("B11", "h"))
    j_pt2 = (("B10", "t"), ("B11", "t"))
    j_pt_ext = (("B10", "t"), ("B12", "h"))

    by_og = {
        "Sister1": {j_der, j_split_a, j_single, j_ext_a, j_pt1},
        "Sister2": {j_der, j_split_b, j_ext_a, j_pt1},
        "OutDeep": {j_anc, j_split_a, j_ext_b, j_pt2},
        "OutExtra": {j_pt_ext},  # unattached extra clade for extremity test below
    }

    # Test on the 3-outgroup tree first
    by_og_3 = {k: by_og[k] for k in ("Sister1", "Sister2", "OutDeep")}
    res_clade = polarize_multi_outgroup_adjacencies(
        by_og_3,
        tree=tree,
        target_node="Target",
        unassessed_outgroups=(),
        config=MultiOutgroupPolarizationConfig(voting_mode="clade", conflict_margin_ratio=0.70),
    )
    by_join = {d.directed_join: d for d in res_clade.decisions}

    # 1. Sister1+Sister2 (1 clade) vs OutDeep (1 clade) -> 1.0 vs 1.0 honest tie!
    assert by_join[j_anc].status == "ambiguous_pair_conflict"
    assert by_join[j_der].status == "ambiguous_pair_conflict"
    assert j_anc not in res_clade.accepted_joins
    assert j_der not in res_clade.accepted_joins

    # 2. Within-clade split (Sister1=a, Sister2=b -> 0.5 each) + OutDeep=a (1.0) -> 1.5 vs 0.5 -> j_split_a wins!
    assert by_join[j_split_a].status == "multi_outgroup_consensus"
    assert j_split_a in res_clade.accepted_joins
    assert by_join[j_split_b].status == "ambiguous_pair_conflict"

    # 3. Missing OutDeep/Sister2 on j_single is UNKNOWN (Rule #4), not a negative vote!
    assert by_join[j_single].status == "single_outgroup_supported"
    assert j_single in res_clade.accepted_joins

    # 4. Extremity conflict: SisClade (1.0) says B7:t~B8:h, OutDeep (1.0) says B7:t~B9:h -> tie!
    assert by_join[j_ext_a].status == "ambiguous_extremity_conflict"
    assert by_join[j_ext_b].status == "ambiguous_extremity_conflict"

    # Compare with naive genome voting: Sister1+Sister2 would have 2-vs-1 outvoted OutDeep on j_der!
    res_genome = polarize_multi_outgroup_adjacencies(
        by_og_3,
        tree=tree,
        target_node="Target",
        config=MultiOutgroupPolarizationConfig(voting_mode="genome", conflict_margin_ratio=0.70),
    )
    assert j_der in res_genome.accepted_joins

    # Test 3-clade consensus + pair-tied extremity protection
    tree_4 = TreeNode.from_newick(
        "(OutDeep2,(OutDeep,((Sister1,Sister2)SisClade,(In1,In2)Target)Parent)Mid)Root;"
    )
    by_og_4 = {
        "Sister1": {j_der, j_pt1},
        "Sister2": {j_der, j_pt1},
        "OutDeep": {j_anc, j_pt2},
        "OutDeep2": {j_anc, j_pt_ext},
    }
    res_4 = polarize_multi_outgroup_adjacencies(
        by_og_4,
        tree=tree_4,
        target_node="Target",
        config=MultiOutgroupPolarizationConfig(
            voting_mode="clade",
            min_supporting_clades=2,
            conflict_margin_ratio=0.70,
        ),
    )
    by_join_4 = {d.directed_join: d for d in res_4.decisions}
    # 2 clades (OutDeep + OutDeep2) vs 1 clade (SisClade) -> j_anc wins cleanly!
    assert by_join_4[j_anc].status == "multi_outgroup_consensus"
    assert j_anc in res_4.accepted_joins
    # Pair-tied B10~B11 (SisClade=1.0, OutDeep=1.0) blocks OutDeep2's B10:t~B12:h (1.0) on extremity B10:t!
    assert by_join_4[j_pt_ext].status == "ambiguous_extremity_conflict"
    assert j_pt_ext not in res_4.accepted_joins


def test_multi_outgroup_spanning_integration_permutation_invariance_and_rule8(tmp_path: Path):
    """End-to-end _spanning_outgroup_corroboration with multi-outgroup polarization:
    - preserves legacy behavior when polarization_config=None;
    - resolves 2-vs-1 consensus and blocks 1-vs-1 orientation conflict when enabled;
    - handles literal numeric/NA block IDs (Rule #8) and genome-name permutations (Rule #3)."""
    def _build_and_run(g_names: dict[str, str], use_pol: bool):
        sub = tmp_path / ("_".join(g_names.values()) + ("_pol" if use_pol else "_leg"))
        coll_dir = sub / "coll"
        coll_dir.mkdir(parents=True)

        s1 = g_names["S1"]
        s2 = g_names["S2"]
        o1 = g_names["O1"]
        o2 = g_names["O2"]
        o3 = g_names["O3"]

        def _genes(pref: str, n: int) -> str:
            return json.dumps([[i + 1, f"{pref}_{i + 1}"] for i in range(n)])

        # Two candidate pairs with literal numeric/NA block IDs: "01"~"1" and "NA"~"2"
        # S1 has +01 -> +1 (01:t ~ 1:h) and +NA -> +2 (NA:t ~ 2:h)
        # S2 has +01 -> -1 (01:t ~ 1:t) and +NA -> -2 (NA:t ~ 2:t)
        atoms = [
            {"atom_id": "a01", "genome": s1, "chromosome": "01", "start_order": "1", "end_order": "10", "genes": _genes("s1_01", 10)},
            {"atom_id": "a1", "genome": s1, "chromosome": "01", "start_order": "11", "end_order": "20", "genes": _genes("s1_1", 10)},
            {"atom_id": "aNA", "genome": s1, "chromosome": "NA", "start_order": "1", "end_order": "10", "genes": _genes("s1_NA", 10)},
            {"atom_id": "a2", "genome": s1, "chromosome": "NA", "start_order": "11", "end_order": "20", "genes": _genes("s1_2", 10)},
            {"atom_id": "a01", "genome": s2, "chromosome": "01", "start_order": "1", "end_order": "10", "genes": _genes("s2_01", 10)},
            {"atom_id": "a1", "genome": s2, "chromosome": "01", "start_order": "11", "end_order": "20", "genes": _genes("s2_1", 10)},
            {"atom_id": "aNA", "genome": s2, "chromosome": "NA", "start_order": "1", "end_order": "10", "genes": _genes("s2_NA", 10)},
            {"atom_id": "a2", "genome": s2, "chromosome": "NA", "start_order": "11", "end_order": "20", "genes": _genes("s2_2", 10)},
        ]
        fam_to_blk = {"a01": "01", "a1": "1", "aNA": "NA", "a2": "2"}
        valid_by_loc = {
            (s1, "01"): {"01", "1"},
            (s1, "NA"): {"NA", "2"},
            (s2, "01"): {"01", "1"},
            (s2, "NA"): {"NA", "2"},
        }
        ori_by_loc = {
            (s1, "01"): {"01": "+", "1": "+"},
            (s1, "NA"): {"NA": "+", "2": "+"},
            (s2, "01"): {"01": "+", "1": "-"},
            (s2, "NA"): {"NA": "+", "2": "-"},
        }
        cands = {frozenset(("01", "1")), frozenset(("NA", "2"))}

        def _write_coll(seed: str, og: str, pairs_to_span: list[tuple[str, str, str]]):
            lines: list[str] = []
            for aln_idx, (chrom, pref_l, pref_r) in enumerate(pairs_to_span, start=1):
                lines.append(f"# Alignment {aln_idx}: score=500 pvalue=0.0 N=20 {chrom}&o{aln_idx} plus\n")
                for k in range(1, 11):
                    lines.append(f"{pref_l}_{k}\t{k}\t{og}_{aln_idx}_{k}\t{k}\t1\n")
                for k in range(1, 11):
                    lines.append(f"{pref_r}_{k}\t{10 + k}\t{og}_{aln_idx}_{10 + k}\t{10 + k}\t1\n")
            (coll_dir / f"{seed}__{og}.coll").write_text("".join(lines), encoding="utf-8")

        # For pair {"01", "1"}: O1 & O2 span S1 (+01->+1), O3 spans S2 (+01->-1) -> 2-vs-1 consensus!
        # For pair {"NA", "2"}: O1 spans S1 (+NA->+2), O2 spans S2 (+NA->-2), O3 has NO hit -> 1-vs-1 tie!
        _write_coll(s1, o1, [("01", "s1_01", "s1_1"), ("NA", "s1_NA", "s1_2")])
        _write_coll(s1, o2, [("01", "s1_01", "s1_1")])
        _write_coll(s2, o2, [("NA", "s2_NA", "s2_2")])
        _write_coll(s2, o3, [("01", "s2_01", "s2_1")])

        tree = TreeNode.from_newick(f"({o3},({o2},({o1},({s1},{s2})Ingroup)N1)N2)Root;")
        pol_cfg = (
            MultiOutgroupPolarizationConfig(voting_mode="clade", conflict_margin_ratio=0.70)
            if use_pol
            else None
        )
        return _spanning_outgroup_corroboration(
            coll_dir,
            atoms,
            fam_to_blk,
            valid_by_loc,
            cands,
            {o1, o2, o3},
            block_ori_by_loc=ori_by_loc,
            seed_genomes_by_outgroup={o1: {s1, s2}, o2: {s1, s2}, o3: {s1, s2}},
            tree=tree,
            target_node="Ingroup",
            polarization_config=pol_cfg,
        )

    names_a = {"S1": "Alpha", "S2": "Beta", "O1": "OutA", "O2": "OutB", "O3": "OutC"}
    names_b = {"S1": "Zeta", "S2": "Eta", "O1": "ZOut1", "O2": "AOut2", "O3": "MOut3"}

    # Legacy mode (polarization_config=None): unchanged — keeps both conflicting orientations
    corrob_leg, audit_leg = _build_and_run(names_a, use_pol=False)
    assert "multi_outgroup_polarization" not in audit_leg
    assert len(audit_leg["corroborated_directed"]) == 4
    assert frozenset(("NA", "2")) in corrob_leg

    # Clade-polarized mode: resolves 2-vs-1 ("01:t ~ 1:h") and keeps 1-vs-1 ("NA"~"2") open!
    corrob_a, audit_a = _build_and_run(names_a, use_pol=True)
    corrob_b, audit_b = _build_and_run(names_b, use_pol=True)
    assert corrob_a == {frozenset(("01", "1"))}
    assert corrob_b == corrob_a
    assert audit_a["corroborated_directed"] == [[["01", "t"], ["1", "h"]]]
    assert audit_b["corroborated_directed"] == audit_a["corroborated_directed"]
    pol_a = audit_a["multi_outgroup_polarization"]
    assert pol_a["summary"]["n_multi_outgroup_consensus"] == 1
    assert pol_a["summary"]["n_ambiguous_joins"] == 3  # 2 tied on NA~2 + 1 outvoted on 01~1


def test_multi_outgroup_distance_decay_and_quorum_and_unknown_tracking():
    """distance_decay allows a proximal clade to break a 1-vs-1 tie with an
    ultra-distant clade when explicitly opted in, while min_anchor_support and
    unassessed_outgroups strictly enforce Hard Rule #4 (absent != unknown)."""
    tree = TreeNode.from_newick(
        "(FarOut,(NearOut,(In1,In2)Target)Mid)Root;"
    )
    j1 = (("B1", "t"), ("B2", "h"))
    j2 = (("B1", "t"), ("B2", "t"))
    j3 = (("B3", "t"), ("B4", "h"))

    # With default distance_decay=1.0: NearOut vs FarOut is 1.0 vs 1.0 -> honest tie
    res_eq = polarize_multi_outgroup_adjacencies(
        {"NearOut": {j1, j3}, "FarOut": {j2}},
        tree=tree,
        target_node="Target",
        unassessed_outgroups=("MissingOut",),
        config=MultiOutgroupPolarizationConfig(distance_decay=1.0, conflict_margin_ratio=0.70),
    )
    assert j1 not in res_eq.accepted_joins
    assert j3 in res_eq.accepted_joins
    assert res_eq.unassessed_outgroups == ("MissingOut",)

    # With explicit distance_decay=0.6: NearOut (1.0) vs FarOut (0.6 < 0.70) -> NearOut wins
    res_dec = polarize_multi_outgroup_adjacencies(
        {"NearOut": {j1, j3}, "FarOut": {j2}},
        tree=tree,
        target_node="Target",
        spanning_hits_list=[
            {"directed_join": [["B1", "t"], ["B2", "h"]], "seed_genome": "In1", "left_anchors": 12, "right_anchors": 15},
            {"directed_join": [["B3", "t"], ["B4", "h"]], "seed_genome": "In1", "left_anchors": 4, "right_anchors": 20},
        ],
        config=MultiOutgroupPolarizationConfig(
            distance_decay=0.60,
            conflict_margin_ratio=0.70,
            min_anchor_support=10,
        ),
    )
    assert j1 in res_dec.accepted_joins
    assert j3 not in res_dec.accepted_joins
    by_j = {d.directed_join: d for d in res_dec.decisions}
    assert by_j[j3].status == "below_anchor_threshold"
    assert by_j[j3].min_flank_anchors == 4


def test_wgd_folding_ablation_script_emits_portable_paths_only(tmp_path: Path, capsys):
    """Ablation report JSON normalizes all emitted paths (zero absolute machine paths)."""
    import importlib.util
    import sys

    script = Path(__file__).resolve().parents[2] / "benchmarks/scripts/wgd_folding_ablation.py"
    spec = importlib.util.spec_from_file_location("wgd_folding_ablation_mod", script)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)
        rc = mod.main(["--panels", "legume", "grass", "sunflower", "--data-root", str(tmp_path), "--dry-run"])
    finally:
        sys.modules.pop(spec.name, None)
    assert rc == 0
    out_text = capsys.readouterr().out
    payload = json.loads(out_text)
    for pid, p_rec in payload["panels"].items():
        layout = p_rec["layout"]
        for key in ("bench_dir", "cache_dir", "cached_mg_dir"):
            val = layout[key]
            assert not val.startswith("/"), f"{pid}.{key} leaked absolute path: {val!r}"
    for prefix in ("/home/", "/Users/", "/run/media/", "/mnt/", "/media/"):
        assert prefix not in out_text


def test_wgd_folding_ablation_helpers_non_dry_run_synthetic_smoke(tmp_path: Path):
    """End-to-end non-dry-run smoke test of _run_kar_summary, _audit_multi_outgroup,
    and _audit_wgd_folding against real MultigenomeKaryotypeResult & Panel objects."""
    import csv
    import importlib.util
    import sys

    script = Path(__file__).resolve().parents[2] / "benchmarks/scripts/wgd_folding_ablation.py"
    spec = importlib.util.spec_from_file_location("wgd_folding_ablation_smoke_mod", script)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)

        tree_str = "(Out1,(Out2,(In1,In2)Target)Mid)Root;"
        tree_path = tmp_path / "tree.nwk"
        tree_path.write_text(tree_str + "\n", encoding="utf-8")
        ploidy_path = tmp_path / "ploidy.tsv"
        ploidy_path.write_text("parent_node\tchild_node\tevent\tcopies\tepoch\n", encoding="utf-8")

        beds_dir = tmp_path / "beds"
        coll_dir = tmp_path / "coll"
        mg_dir = tmp_path / "mg"
        (mg_dir / "adjacency_plain").mkdir(parents=True)
        beds_dir.mkdir()
        coll_dir.mkdir()

        genomes = ["Out1", "Out2", "In1", "In2"]
        # 2 chromosomes per genome: c1 has A1 (1..30) + A2 (31..60); c2 has A3 (1..30)
        for g in genomes:
            lines = ["chr\tgene_id\tstart\tend\tstrand\torder"]
            for o in range(1, 61):
                lines.append(f"c1\t{g}_c1_g{o:02d}\t{o*100}\t{o*100+50}\t+\t{o}")
            for o in range(1, 31):
                lines.append(f"c2\t{g}_c2_g{o:02d}\t{o*100}\t{o*100+50}\t+\t{o}")
            (beds_dir / f"{g}.bed").write_text("\n".join(lines) + "\n", encoding="utf-8")

        # Write pairwise .coll files for all 10 pairs so _run_use_ks_multigenome can run end-to-end too
        for i, g1 in enumerate(genomes):
            for g2 in genomes[i:]:
                if g1 == g2:
                    slines = ["# Alignment 1: score=1250 pvalue=0.0 N=25 c1&c2 plus\n"]
                    for o in range(1, 26):
                        slines.append(f"{g1}_c1_g{o:02d}\t{o}\t{g2}_c2_g{o:02d}\t{o}\t1\n")
                    (coll_dir / f"{g1}__{g2}.coll").write_text("".join(slines), encoding="utf-8")
                else:
                    clines = [
                        "# Alignment 1: score=3000 pvalue=0.0 N=60 c1&c1 plus\n",
                        *(f"{g1}_c1_g{o:02d}\t{o}\t{g2}_c1_g{o:02d}\t{o}\t1\n" for o in range(1, 61)),
                        "# Alignment 2: score=1500 pvalue=0.0 N=30 c2&c2 plus\n",
                        *(f"{g1}_c2_g{o:02d}\t{o}\t{g2}_c2_g{o:02d}\t{o}\t1\n" for o in range(1, 31)),
                    ]
                    (coll_dir / f"{g1}__{g2}.coll").write_text("".join(clines), encoding="utf-8")

        (mg_dir / "run_manifest.json").write_text(
            json.dumps({"run_id": "wgd_folding_smoke", "parameters": {"tree_newick": tree_str}}),
            encoding="utf-8",
        )
        atom_rows = []
        for g in genomes:
            atom_rows.append({
                "atom_id": "AT1", "genome": g, "chromosome": "c1",
                "start_order": 1, "end_order": 30, "n_columns": 30,
                "orientation": "+", "unit_status": "segment",
                "genes": json.dumps([[g, f"{g}_c1_g{o:02d}"] for o in range(1, 31)]),
            })
            atom_rows.append({
                "atom_id": "AT2", "genome": g, "chromosome": "c1",
                "start_order": 31, "end_order": 60, "n_columns": 30,
                "orientation": "+", "unit_status": "segment",
                "genes": json.dumps([[g, f"{g}_c1_g{o:02d}"] for o in range(31, 61)]),
            })
            atom_rows.append({
                "atom_id": "AT3", "genome": g, "chromosome": "c2",
                "start_order": 1, "end_order": 30, "n_columns": 30,
                "orientation": "+", "unit_status": "segment",
                "genes": json.dumps([[g, f"{g}_c2_g{o:02d}"] for o in range(1, 31)]),
            })
        with (mg_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(atom_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(atom_rows)

        kar_res, base_sum = mod._run_kar_summary(
            mg_dir,
            tree_path=tree_path,
            ploidy_path=ploidy_path,
            coll_dir=coll_dir,
            beds_dir=beds_dir,
            target_node="Target",
            min_block_columns=20,
        )
        assert base_sum["target_stats"]["n_car"] >= 2

        panel = mod._load_panel_from_beds(beds_dir, genomes)
        tree = TreeNode.from_newick(tree_str)
        smoke_spec = mod.PanelSpec(
            panel_id="smoke",
            bench_dir_name="smoke",
            env_cache_var="SMOKE_CACHE",
            tree_rel="tree.nwk",
            ploidy_rel="ploidy.tsv",
            target_node="Target",
            polarization_nodes=("Target",),
            default_mg_dir_candidates=("mg",),
            recent_polyploid_or_draft_genomes=(),
            basal_outgroup_genomes=("Out1",),
            default_fold_ks_window=None,
            min_fold_anchors=10,
            min_fold_genomes=2,
        )
        mo_rep = mod._audit_multi_outgroup(kar_res, mg_dir, coll_dir, beds_dir, tree, smoke_spec)
        assert mo_rep["status"] == "evaluated"
        assert mo_rep["nodes"]["Target"]["status"] == "evaluated"

        wf_rep = mod._audit_wgd_folding(
            kar_res, mg_dir, panel, coll_dir, tmp_path / "no_blast", None, smoke_spec
        )
        assert wf_rep["status"] == "evaluated"
        assert wf_rep["determinism_sha256_equal"] is True
        assert wf_rep["deep_summary"]["n_accepted_links"] >= 1

        # Exercise _run_use_ks_multigenome live with a synthetic ks_index
        synth_ks = {
            (("In1", f"In1_c1_g{o:02d}"), ("In2", f"In2_c1_g{o:02d}")): 0.15
            for o in range(1, 61)
        }
        synth_ks.update(
            {
                (("In1", f"In1_c1_g{o:02d}"), ("In1", f"In1_c2_g{o:02d}")): 0.70
                for o in range(1, 26)
            }
        )
        ks_rep = mod._run_use_ks_multigenome(
            panel,
            coll_dir,
            tree_path,
            ploidy_path,
            ks_index=synth_ks,
            cds_paths=None,
            out_dir=tmp_path / "mg_use_ks",
            cache_dir=tmp_path,
            bench_dir_name="smoke",
        )
        assert ks_rep["status"] == "evaluated"
        assert ks_rep["n_families"] >= 1
        assert ks_rep["ks_audit"]["enabled"] is True
        assert not ks_rep["out_dir"].startswith("/")
    finally:
        sys.modules.pop(spec.name, None)



