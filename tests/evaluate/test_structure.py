#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import json
from types import SimpleNamespace

import pytest

from pancake.ancestral.nodes import NodeState, canonical_directed_adjacency
from pancake.ancestral.views import ChromosomeBlock, ChromosomeView, KaryotypeNode
from pancake.evaluate import (
    adjusted_rand_index,
    build_certified_components,
    certified_ancestral_marker_adjacencies,
    check_node_graph_invariants,
    classify_model_only_edges,
    compute_block_species_purity,
    compute_dual_reference_purity,
    compute_partition_clustering,
    directed_adjacencies_from_marker_orders,
    evaluate_block_adjacencies,
    extract_leaf_block_orientations,
    extract_leaf_block_sequences,
    homogeneity_completeness,
    infer_marker_block_relative_orientations,
    load_model_gene_occurrences,
    project_certified_adjacencies,
)


def test_extract_leaf_block_orientations_uses_physical_blocks_not_flipped_state():
    """Physical orientations come strictly from ChromosomeView.blocks — never
    from NodeState.oriented_chromosomes whose lexical path flip inverts whole chromosomes."""
    ch_phys = ChromosomeView(
        chr_id="01",
        blocks=[
            ChromosomeBlock("B02", "#111", 1, 100, n_columns=80, status="present", orientation="+"),
            ChromosomeBlock("B02", "#111", 101, 110, n_columns=10, status="present", orientation="-"),
            ChromosomeBlock("B01", "#222", 111, 200, n_columns=60, status="present", orientation="-"),
            # Exact tie (50 vs 50) -> must return "unknown" (Rule #4)
            ChromosomeBlock("B03", "#333", 201, 250, n_columns=50, status="present", orientation="+"),
            ChromosomeBlock("B03", "#333", 251, 300, n_columns=50, status="present", orientation="-"),
        ],
        total_span=300,
        msu_order=["B02", "B01", "B03"],
    )
    ch_na = ChromosomeView(
        chr_id="NA",
        blocks=[
            ChromosomeBlock("B04", "#444", 1, 50, n_columns=40, status="present", orientation="+"),
            ChromosomeBlock("B05", "#555", 51, 80, n_columns=20, status="absent", orientation="-"),
        ],
        total_span=80,
        msu_order=["B04"],
    )
    leaf_node = KaryotypeNode(
        node_id="SpA",
        label="SpA",
        kind="leaf",
        chromosomes=[ch_phys, ch_na],
    )
    # Lexically flipped NodeState.oriented_chromosomes (simulating the legume path-flip bug!)
    flipped_state = NodeState(
        node="SpA",
        chromosomes=[["B01", "B02"]],
        adjacencies={frozenset(("B01", "B02"))},
        oriented_chromosomes=[[("B01", "+"), ("B02", "-")]],  # FLIPPED!
    )
    fake_result = SimpleNamespace(
        nodes={"SpA": leaf_node},
        nodes_result=SimpleNamespace(nodes={"SpA": flipped_state}),
    )

    oris = extract_leaf_block_orientations(fake_result, genomes=["SpA"])
    # Matches physical ChromosomeView.blocks, unaffected by flipped_state!
    assert oris[("SpA", "01", "B02")] == "+"
    assert oris[("SpA", "01", "B01")] == "-"
    assert oris[("SpA", "01", "B03")] == "unknown"
    assert oris[("SpA", "NA", "B04")] == "+"
    assert ("SpA", "NA", "B05") not in oris  # absent block ignored

    seqs = extract_leaf_block_sequences(fake_result, genomes=["SpA"])
    assert seqs["SpA"]["01"][:2] == [("B02", "+", 80), ("B02", "-", 10)]
    assert seqs["SpA"]["NA"] == [("B04", "+", 40)]

    # Explicitly reject raw NodeState (guard against passing oriented_chromosomes container!)
    with pytest.raises(TypeError, match="ChromosomeView"):
        extract_leaf_block_orientations({"SpA": flipped_state})

    # Relative orientation inference: strict majority + tie -> unknown
    rel = infer_marker_block_relative_orientations(
        marker_dom_block={"M1": "B02", "M2": "B01", "M3": "B03", "M4": "B04"},
        marker_species_orientations={
            "M1": [("SpA", "01", "+")],   # + vs + => +
            "M2": [("SpA", "01", "+")],   # + vs - => -
            "M3": [("SpA", "01", "+")],   # block ori unknown => unknown
            "M4": [],                     # missing => unknown
        },
        leaf_chr_block_ori=oris,
    )
    assert rel == {"M1": "+", "M2": "-", "M3": "unknown", "M4": "unknown"}


def test_block_species_purity_and_dual_reference_purity_with_literal_labels():
    """Supports per-species purity, dual raw-RACF vs curated-chr reference evaluation,
    ARI/cohesion, and literal text labels ('1', '01', 'NA') per Rule #8."""
    votes = {
        "B01": {
            "Pv": {"01": 50},
            "Cc": {"1": 30, "NA": 20},  # 60% chimeric draft -> <80%
            "Mt": {},
        },
        "B02": {
            "Pv": {"1": 40},            # literal "1" distinct from "01"
            "Cc": {"NA": 40},           # literal "NA" is a valid chromosome label!
        },
    }
    sp_res = compute_block_species_purity(
        votes, species=["Pv", "Cc", "Mt"], block_to_car={"B01": "CAR1", "B02": "CAR2"}
    )
    assert sp_res["status"] == "evaluated"
    assert sp_res["per_species"]["Pv"]["purity"] == 1.0
    assert sp_res["per_species"]["Cc"]["purity"] == round(70 / 90, 6)
    assert sp_res["per_species"]["Mt"]["status"] == "unknown"
    assert sp_res["per_species"]["Mt"]["purity"] == "unknown"
    assert sp_res["n_blocks_all_species_100pct_pure"] == 1
    assert sp_res["n_blocks_any_species_lt80pct_chimeric"] == 1
    b02_row = next(r for r in sp_res["block_rows"] if r["block_id"] == "B02")
    assert b02_row["species_chr_breakdown"]["Cc"] == "NA(40/40)"

    # Dual reference evaluation: CAR1 merges RACF_1a + RACF_1b which belong to curated EUT1;
    # CAR2 matches RACF_2 / curated NA (literal chromosome name "NA"!).
    items = [
        ("g1", "B01", "CAR1"),
        ("g2", "B01", "CAR1"),
        ("g3", "B02", "CAR1"),
        ("g4", "B02", "CAR1"),
        ("g5", "B03", "CAR2"),
        ("g6", "B03", "CAR2"),
    ]
    ref_raw_racf = {
        "g1": "RACF_1a", "g2": "RACF_1a",
        "g3": "RACF_1b", "g4": "RACF_1b",
        "g5": "RACF_2", "g6": "RACF_2",
    }
    ref_curated = {
        "g1": "EUT1", "g2": "EUT1",
        "g3": "EUT1", "g4": "EUT1",
        "g5": "NA", "g6": "NA",
    }
    dual = compute_dual_reference_purity(
        items,
        {"raw_racf": ref_raw_racf, "curated_chr": ref_curated, "empty_ref": {}},
    )
    assert dual["curated_chr"]["weighted_car_purity"] == 1.0
    assert dual["curated_chr"]["car_clustering"]["ari"] == 1.0
    assert dual["curated_chr"]["car_clustering"]["reference_cohesion"] == 1.0
    assert dual["curated_chr"]["car_dominant_label"]["CAR2"] == "NA"
    assert dual["raw_racf"]["weighted_block_purity"] == 1.0
    assert dual["raw_racf"]["weighted_car_purity"] == round(4 / 6, 6)
    assert dual["raw_racf"]["car_clustering"]["ari"] < 1.0
    assert dual["empty_ref"]["status"] == "unknown"
    assert dual["empty_ref"]["car_clustering"]["ari"] == "unknown"

    # Direct clustering helper sanity
    assert adjusted_rand_index(["A", "A", "B", "B"], ["X", "X", "Y", "Y"]) == 1.0
    assert homogeneity_completeness(["A", "A", "B", "B"], ["X", "X", "Y", "Y"]) == (1.0, 1.0)
    clust = compute_partition_clustering(["A", "A", "B", "B"], ["X", "X", "Y", "Y"])
    assert clust["v_measure"] == 1.0


def test_parsimony_certified_adjacencies_and_conflict_free_components():
    """Extracts multi-clade parsimony certified edges without paper leakage and
    strips missing-marker shortcut degree conflicts."""
    tree = "((A,B)AB,(C,D)CD)Root;"
    # Ancestral order: M1+ M2+ M3+ M4+
    # - A: M1+ M2+ M3+ M4+
    # - B: M1+ M3+ M4+ (missing M2 -> creates shortcut M1:t~M3:h)
    # - C: M1+ M2+ M3+ M4+
    # - D: M1+ M3+ M4+ (also missing M2 -> creates shortcut M1:t~M3:h on CD too!)
    # Result at AB & CD: M1:t~M2:h AND M1:t~M3:h both appear on >=2 branches ->
    # degree conflict on M1:t and M3:h! Conflict-free filter removes both M1~M2, M2~M3?
    # Let's check: M1:t has deg=2 (to M2:h and M3:h), M3:h has deg=2 (to M2:t and M1:t),
    # while M3:t~M4:h has deg=1 at both ends -> cleanly certified!
    orders = {
        "A": {"c1": [("M1", "+"), ("M2", "+"), ("M3", "+"), ("M4", "+")]},
        "B": {"c1": [("M1", "+"), ("M3", "+"), ("M4", "+")]},
        "C": {"c1": [("M1", "+"), ("M2", "+"), ("M3", "+"), ("M4", "+")]},
        "D": {"c1": [("M1", "+"), ("M3", "+"), ("M4", "+")]},
    }
    sp_adjs = directed_adjacencies_from_marker_orders(orders)
    cert_strict = certified_ancestral_marker_adjacencies(
        tree, sp_adjs, min_branches=2, include_root=True, enforce_degree_one=True
    )
    cert_raw = certified_ancestral_marker_adjacencies(
        tree, sp_adjs, min_branches=2, include_root=True, enforce_degree_one=False
    )

    e_m3_m4 = canonical_directed_adjacency(("M3", "t"), ("M4", "h"))
    e_m1_m2 = canonical_directed_adjacency(("M1", "t"), ("M2", "h"))
    e_m1_m3 = canonical_directed_adjacency(("M1", "t"), ("M3", "h"))

    assert e_m3_m4 in cert_strict["AB"]
    assert e_m1_m2 in cert_raw["AB"] and e_m1_m3 in cert_raw["AB"]
    assert e_m1_m2 not in cert_strict["AB"]
    assert e_m1_m3 not in cert_strict["AB"]

    # Clean conserved chain with no missing-marker shortcut
    clean_orders = {
        "A": {"c1": [("M1", "+"), ("M2", "+"), ("M3", "+")], "c2": [("M4", "-"), ("M5", "+")]},
        "B": {"c1": [("M1", "+"), ("M2", "+")], "c2": [("M3", "+"), ("M4", "-"), ("M5", "+")]},
        "C": {"c1": [("M1", "+"), ("M2", "+"), ("M3", "+")], "c2": [("M4", "-"), ("M5", "+")]},
        "D": {"c1": [("M1", "+"), ("M2", "+"), ("M3", "+")], "c2": [("M4", "-"), ("M5", "+")]},
    }
    clean_cert = certified_ancestral_marker_adjacencies(
        tree, directed_adjacencies_from_marker_orders(clean_orders), include_root=False
    )
    # At AB: M1~M2 (A, B, CD=3), M2~M3 (A, CD=2), M4~M5 (A, B, CD=3); private B fusion M3~M4 (only B=1) excluded!
    assert len(clean_cert["AB"]) == 3
    comps = build_certified_components(clean_cert["AB"])
    assert comps == {"M1": "SEG01", "M2": "SEG01", "M3": "SEG01", "M4": "SEG02", "M5": "SEG02"}


def test_adjacency_projection_recall_precision_and_model_only_typing():
    """Tests within-block orientation fidelity, signed/unsigned recall & precision,
    and mutually exclusive model-only edge typing (chimeric vs within-chr vs ambiguous)."""
    cert_adjs = {
        # Within B1: M1+ -> M2+ with atom ranks 0 -> 1 (ok!)
        canonical_directed_adjacency(("M1", "t"), ("M2", "h")),
        # Inter-block B1:t ~ B2:h (both rel_ori == '+')
        canonical_directed_adjacency(("M2", "t"), ("M3", "h")),
        # Inter-block B2:t ~ B3:h (M4 has rel_ori == '-', so M4:h flips to B3:t -> B2:t ~ B3:t)
        canonical_directed_adjacency(("M3", "t"), ("M4", "h")),
    }
    proj = project_certified_adjacencies(
        cert_adjs,
        marker_dom_block={"M1": "B1", "M2": "B1", "M3": "B2", "M4": "B3"},
        marker_rel_ori_in_block={"M1": "+", "M2": "+", "M3": "+", "M4": "-"},
        block_to_car={"B1": "CAR1", "B2": "CAR1", "B3": "CAR1"},
        marker_atom_ranks={("M1", "B1"): [0], ("M2", "B1"): [1]},
    )
    assert proj["within_block_ori_ok"] == 1
    assert proj["within_block_ori_conflict"] == 0
    assert proj["within_block_ori_fidelity"] == 1.0
    assert proj["certified_same_car_rate"] == 1.0

    e_b1_b2 = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    e_b2_b3_true = canonical_directed_adjacency(("B2", "t"), ("B3", "t"))
    e_b2_b3_wrong_ori = canonical_directed_adjacency(("B2", "t"), ("B3", "h"))
    assert set(proj["ref_signed_inter"]) == {e_b1_b2, e_b2_b3_true}

    # Model gets e_b1_b2 right, gets e_b2_b3 orientation wrong, plus 6 distinct model-only types:
    e_same_racf = canonical_directed_adjacency(("B1", "h"), ("B4", "t"))
    e_same_cur = canonical_directed_adjacency(("B4", "h"), ("B5", "t"))
    e_ext_signed = canonical_directed_adjacency(("B5", "h"), ("B6", "t"))
    e_ext_unsigned = canonical_directed_adjacency(("B6", "h"), ("B7", "t"))
    e_chimeric = canonical_directed_adjacency(("B1", "h"), ("B8", "t"))
    e_unmapped = canonical_directed_adjacency(("B8", "h"), ("B9", "t"))

    model_signed = {
        e_b1_b2,
        e_b2_b3_wrong_ori,
        e_same_racf,
        e_same_cur,
        e_ext_signed,
        e_ext_unsigned,
        e_chimeric,
        e_unmapped,
    }
    model_unsigned = {frozenset((a[0][0], a[1][0])) for a in model_signed}

    ev = evaluate_block_adjacencies(
        proj["ref_signed_inter"],
        proj["ref_unsigned_inter"],
        model_signed,
        model_unsigned,
        is_directed=True,
        block_dom_raw_racf={
            "B1": "R1", "B4": "R1",
            "B5": "R2", "B6": "R3", "B7": "R4", "B8": "R5",
        },
        block_dom_curated_chr={
            "B1": "C1", "B4": "C1", "B5": "C1",
            "B6": "C2", "B7": "C3", "B8": "C4",
        },
        extant_signed_by_blockpair={e_ext_signed: ["SpA"]},
        extant_unsigned_by_blockpair={frozenset(("B6", "B7")): ["SpB"]},
    )
    assert ev["signed_recall"] == 0.5
    assert ev["unsigned_recall"] == 1.0
    assert ev["orientation_concordance"] == 0.5
    assert ev["model_only_signed_breakdown"] == {
        "ambiguous_unmapped": 1,
        "chimeric_cross_chromosome": 1,
        "extant_signed_single_branch": 1,
        "extant_unsigned_single_branch": 1,
        "orientation_mismatch_vs_reference": 1,
        "within_same_curated_chr": 1,
        "within_same_raw_racf": 1,
    }

    # Direct classify_model_only_edges check
    counts, _rows = classify_model_only_edges(
        [e_chimeric],
        block_dom_curated_chr={"B1": "C1", "B8": "C4"},
    )
    assert counts == {"chimeric_cross_chromosome": 1}

    # Undirected mode returns explicit "unknown" for signed metrics (Rule #4)
    ev_u = evaluate_block_adjacencies(
        proj["ref_signed_inter"],
        proj["ref_unsigned_inter"],
        set(),
        model_unsigned,
        is_directed=False,
    )
    assert ev_u["mode"] == "undirected"
    assert ev_u["signed_recall"] == "unknown"
    assert ev_u["unsigned_recall"] == 1.0


def test_graph_invariants_and_load_model_gene_occurrences(tmp_path):
    """Checks directed invariants (car_edge_mismatch==0, degree==1), invalid
    detection, undirected explicit 'unknown' status, and literal text atoms loader."""
    e12 = canonical_directed_adjacency(("B1", "t"), ("B2", "h"))
    e23 = canonical_directed_adjacency(("B2", "t"), ("B3", "h"))
    good_state = NodeState(
        node="A8",
        chromosomes=[["B1", "B2", "B3"], ["B4"]],
        adjacencies={frozenset(("B1", "B2")), frozenset(("B2", "B3"))},
        oriented_chromosomes=[[("B1", "+"), ("B2", "+"), ("B3", "+")], [("B4", "+")]],
        directed_adjacencies={e12, e23},
        proposed_directed_adjacencies={e12, e23},
        adjacency_conflicts=[],
    )
    good_node = KaryotypeNode(
        node_id="A8",
        label="A8",
        kind="ancestral",
        chromosomes=[
            ChromosomeView("A8_C01", [], 300, ["B1", "B2", "B3"]),
            ChromosomeView("A8_C02", [], 50, ["B4"]),
        ],
        n_ambiguous=1,
    )
    rep_ok = check_node_graph_invariants(good_state, good_node)
    assert rep_ok.is_valid is True
    assert rep_ok.status == "valid"
    assert rep_ok.car_edge_mismatch == 0
    assert rep_ok.max_extremity_degree == 1
    assert rep_ok.n_degree_violations == 0
    assert rep_ok.n_main_car == 1 and rep_ok.n_singleton_car == 1
    assert rep_ok.n_ambiguous == 1

    # Broken directed state: extra edge creating degree-2 violation + mismatch
    e24 = canonical_directed_adjacency(("B2", "t"), ("B4", "h"))
    bad_state = NodeState(
        node="A8",
        chromosomes=[["B1", "B2", "B3"], ["B4"]],
        adjacencies=set(),
        oriented_chromosomes=[[("B1", "+"), ("B2", "+"), ("B3", "+")], [("B4", "+")]],
        directed_adjacencies={e12, e23, e24},
    )
    rep_bad = check_node_graph_invariants(bad_state, good_node)
    assert rep_bad.is_valid is False
    assert rep_bad.status == "invalid"
    assert rep_bad.car_edge_mismatch == 1
    assert rep_bad.n_degree_violations == 1
    assert "B2:t(deg=2)" in rep_bad.degree_violation_extremities

    # Undirected legacy state: explicit "unknown" (never -1!)
    legacy_state = NodeState(
        node="A8",
        chromosomes=[["B1", "B2"], ["B3"]],
        adjacencies={frozenset(("B1", "B2"))},
    )
    rep_leg = check_node_graph_invariants(legacy_state)
    assert rep_leg.mode == "undirected"
    assert rep_leg.status == "not_applicable_undirected"
    assert rep_leg.car_edge_mismatch == "unknown"
    assert rep_leg.is_valid is True

    # load_model_gene_occurrences preserves literal text IDs ("01", "NA")
    (tmp_path / "atoms.tsv").write_text(
        "atom_id\torientation\tgenes\n"
        f"AT1\t+\t{json.dumps([['Sp1', '01'], ['Sp1', 'NA']])}\n",
        encoding="utf-8",
    )
    fake_res = SimpleNamespace(msus=[{"msu_id": "B01", "atom_ids": ["AT1"]}])
    occ, rank = load_model_gene_occurrences(fake_res, tmp_path)
    assert occ[("Sp1", "01")][0]["block_id"] == "B01"
    assert occ[("Sp1", "NA")][0]["block_id"] == "B01"
    assert rank == {"B01": {"AT1": 0}}


def test_load_model_gene_occurrences_recovers_within_atom_column_ranks(tmp_path):
    (tmp_path / "atoms.tsv").write_text(
        "atom_id\tinstance_id\torientation\tcolumn_ids\tgenes\n"
        f"AT1\tI1\t+\t{json.dumps(['C1', 'C2'])}\t{json.dumps([['Sp1', '01'], ['Sp1', 'NA']])}\n"
        f"AT1\tI2\t-\t{json.dumps(['C2', 'C1'])}\t{json.dumps([['Sp2', 'g2'], ['Sp2', 'g1']])}\n",
        encoding="utf-8",
    )
    fake_res = SimpleNamespace(msus=[{"msu_id": "B01", "atom_ids": ["AT1"]}])
    occ, _ = load_model_gene_occurrences(fake_res, tmp_path)
    assert occ[("Sp1", "01")][0]["column_rank"] == 0
    assert occ[("Sp1", "NA")][0]["column_rank"] == 1
    assert occ[("Sp2", "g2")][0]["column_rank"] == 1
    assert occ[("Sp2", "g1")][0]["column_rank"] == 0
    assert occ[("Sp1", "01")][0]["atom_n_columns"] == 2


def test_split_d3_channels_separates_parsimony_consistency_from_independent_refs():
    from pancake.evaluate.structure import split_d3_channels

    sp = split_d3_channels(
        d3_1=10.0,
        d3_2=4.5,
        d3_3=7.6,
        ri_total_raw=78.0,
        ri_max=88.0,
        d2_parsimony_pts=2.7,
        d2_parsimony_max=3.0,
        d3_3_source="published_AGK12_Panicoideae",
    )
    assert sp["model_internal_parsimony_consistency"]["score"] == 14.5
    assert sp["model_internal_parsimony_consistency"]["max"] == 17.0
    assert sp["independent_reference"]["score"] == 7.6
    assert sp["independent_reference"]["max"] == 8.0
    assert sp["RI_max_independent_d3_only"] == 71.0
    assert sp["RI_100_independent_d3_only"] == round(100.0 * (78.0 - 14.5) / 71.0, 2)
    assert sp["RI_max_strict_parsimony_free"] == 68.0
    assert sp["RI_100_strict_parsimony_free"] == round(100.0 * (78.0 - 14.5 - 2.7) / 68.0, 2)
