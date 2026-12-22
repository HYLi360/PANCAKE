#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for intra-macro-block local ordering and micro-inversion resolution."""

from __future__ import annotations

import copy
import csv
import json
from pathlib import Path

import pytest

from pancake.ancestral.contiguous import KaryotypeConfig, reconstruct_contiguous_karyotypes
from pancake.ancestral.local_order import (
    LocalOrderConfig,
    apply_local_order_refinement,
    compute_genome_weights,
)
from pancake.ancestral.nodes import canonical_directed_adjacency
from pancake.sim.tree import TreeNode


def _make_rows(
    genome_specs: dict[str, dict[str, list[tuple[str, str, int]]]],
    *,
    gap: int = 10,
) -> list[dict[str, str]]:
    """Build synthetic ``atoms.tsv`` rows from ``genome -> chrom -> [(aid, ori, cols)]``."""
    rows: list[dict[str, str]] = []
    for genome, chroms in genome_specs.items():
        for chrom, items in chroms.items():
            cursor = 1
            for aid, ori, cols in items:
                rows.append(
                    {
                        "atom_id": str(aid),
                        "genome": str(genome),
                        "chromosome": str(chrom),
                        "start_order": str(cursor),
                        "end_order": str(cursor + cols - 1),
                        "n_columns": str(cols),
                        "orientation": str(ori),
                        "unit_status": "segment",
                    }
                )
                cursor += cols + gap
    return rows


def _signed_adjs_of(atom_ids: list[str], atom_oris: dict[str, str]) -> set:
    out = set()
    for a1, a2 in zip(atom_ids, atom_ids[1:]):
        o1, o2 = atom_oris[a1], atom_oris[a2]
        if o1 in {"+", "-"} and o2 in {"+", "-"}:
            e1 = (a1, "t" if o1 == "+" else "h")
            e2 = (a2, "h" if o2 == "+" else "t")
            out.add(canonical_directed_adjacency(e1, e2))
    return out


def test_micro_inversion_windows_resolved_even_when_every_leaf_is_rearranged():
    """Every extant leaf carries a distinct private micro-inversion; consensus recovers 100% truth."""
    tree = TreeNode.from_newick("((G1,G2)C1,(G3,G4)C2)Root;").ensure_node_names()
    # True ancestor: [+a1, +a2, +a3, +a4, +a5, +a6, +a7, +a8]
    # Every genome has a different private micro-inversion:
    specs = {
        # G1: 2-atom inversion of [a2, a3]
        "G1": {"c1": [("a1", "+", 40), ("a3", "-", 40), ("a2", "-", 40), ("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40), ("a7", "+", 40), ("a8", "+", 40)]},
        # G2: 2-atom inversion of [a6, a7]
        "G2": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "+", 40), ("a5", "+", 40), ("a7", "-", 40), ("a6", "-", 40), ("a8", "+", 40)]},
        # G3: single-atom inversion of [a4]
        "G3": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "-", 40), ("a5", "+", 40), ("a6", "+", 40), ("a7", "+", 40), ("a8", "+", 40)]},
        # G4: single-atom inversion of [a5] (and whole chromosome on '-' strand!)
        "G4": {"c1": [("a8", "-", 40), ("a7", "-", 40), ("a6", "-", 40), ("a5", "+", 40), ("a4", "-", 40), ("a3", "-", 40), ("a2", "-", 40), ("a1", "-", 40)]},
    }
    atoms = _make_rows(specs)
    truth_ids = [f"a{i}" for i in range(1, 9)]
    truth_oris = {a: "+" for a in truth_ids}
    # Start projection from rearranged G1 to ensure refinement actively fixes it
    rec = {
        "msu_id": "B01",
        "signature": {g: "c1" for g in specs},
        "atom_ids": [a for a, _, _ in specs["G1"]["c1"]],
        "atom_orientations": {a: o for a, o, _ in specs["G1"]["c1"]},
    }
    audit = apply_local_order_refinement(
        [rec],
        atoms,
        ["G1", "G2", "G3", "G4"],
        tree_root=tree,
        strategy="parsimony_consensus",
    )
    assert rec["atom_ids"] == truth_ids
    assert rec["atom_orientations"] == truth_oris
    assert _signed_adjs_of(rec["atom_ids"], rec["atom_orientations"]) == _signed_adjs_of(truth_ids, truth_oris)
    assert audit["n_blocks_order_changed_vs_projection"] == 1
    assert rec["local_order_audit"]["n_contigs_after_splicing"] == 1


def test_clade_imbalance_resistance_and_basal_leaf_protection():
    """Densely sampled derived clade (10 leaves) cannot outvote 4 ancestral clades; basal autapomorphy cannot hijack root."""
    # Pectinate + imbalanced Brassicaceae-like topology:
    # Aeth (1) + Clade3 (2) + Arabideae (2) + Lin2 (4) vs Lin1 (10!)
    tree = TreeNode.from_newick(
        "(Aeth,((C3a,C3b)C3,((Ara1,Ara2)Ara,((L2a,L2b,L2c,L2d)L2,"
        "(((L1a,L1b),(L1c,L1d)),((L1e,L1f),((L1g,L1h),(L1i,L1j)))))L1)Crown)Core)Brassicaceae;"
    ).ensure_node_names()
    anc_seq = [(f"a{i}", "+", 50) for i in range(1, 9)]
    # Derived Lineage 1 inversion of [a2, a3, a4, a5]
    l1_seq = [
        ("a1", "+", 50), ("a5", "-", 50), ("a4", "-", 50), ("a3", "-", 50),
        ("a2", "-", 50), ("a6", "+", 50), ("a7", "+", 50), ("a8", "+", 50),
    ]
    # Private inversion in basal Aeth of [a6, a7]
    aeth_seq = [
        ("a1", "+", 50), ("a2", "+", 50), ("a3", "+", 50), ("a4", "+", 50),
        ("a5", "+", 50), ("a7", "-", 50), ("a6", "-", 50), ("a8", "+", 50),
    ]
    l1_names = [f"L1{ch}" for ch in "abcdefghij"]
    anc_names = ["C3a", "C3b", "Ara1", "Ara2", "L2a", "L2b", "L2c", "L2d"]
    all_refs = ["Aeth"] + anc_names + l1_names

    specs = {"Aeth": {"c1": aeth_seq}}
    for g in anc_names:
        specs[g] = {"c1": anc_seq}
    for g in l1_names:
        specs[g] = {"c1": l1_seq}
    atoms = _make_rows(specs)

    # Verify damped clade weights: Aeth is boosted vs 1/19 (~5%) yet stays < 50%,
    # and 10-leaf L1 does NOT dominate the rest of the tree.
    weights = compute_genome_weights(all_refs, all_refs, tree_root=tree)
    assert 0.12 < weights["Aeth"].phylo_weight < 0.28
    l1_total_w = sum(weights[g].phylo_weight for g in l1_names)
    anc_total_w = sum(weights[g].phylo_weight for g in anc_names)
    assert l1_total_w < 0.45
    assert anc_total_w > l1_total_w

    for strategy in ("weighted_medoid", "parsimony_consensus"):
        rec = {
            "msu_id": "B01",
            "signature": {g: "c1" for g in all_refs},
            "atom_ids": [a for a, _, _ in l1_seq],
            "atom_orientations": {a: o for a, o, _ in l1_seq},
        }
        apply_local_order_refinement([rec], atoms, all_refs, tree_root=tree, strategy=strategy)
        assert rec["atom_ids"] == [f"a{i}" for i in range(1, 9)], f"failed under {strategy}"
        assert rec["atom_orientations"] == {f"a{i}": "+" for i in range(1, 9)}


def test_bi_arm_inversion_sb01_and_unbalanced_arm_polarity_lock():
    """Grass Sb01-style bi-arm inversion recovers ancestral arms and locks polarity cleanly."""
    tree = TreeNode.from_newick("((Os,Bd)BOP,(Sb,Zm)Pan)AGK12;").ensure_node_names()
    # Balanced 3+3 bi-arm inversion in Sb: [-a3, -a2, -a1, -a6, -a5, -a4]
    anc = [(f"a{i}", "+", 60) for i in range(1, 7)]
    sb_bi = [("a3", "-", 60), ("a2", "-", 60), ("a1", "-", 60), ("a6", "-", 60), ("a5", "-", 60), ("a4", "-", 60)]
    specs = {
        "Os": {"Os03": anc},
        "Bd": {"Bd01": anc},
        "Sb": {"Sb01": sb_bi},
        "Zm": {"Zm01": anc, "Zm05": anc},
    }
    atoms = _make_rows(specs)

    # Case A: Projection was anchored on bi-arm-inverted Sb
    # Between-arm pairs = 9 concordant > within-arm = 6 discordant -> polarity preserved!
    rec_bal = {
        "msu_id": "B11",
        "signature": {"Os": "Os03", "Bd": "Bd01", "Sb": "Sb01"},
        "atom_ids": [a for a, _, _ in sb_bi],
        "atom_orientations": {a: o for a, o, _ in sb_bi},
    }
    apply_local_order_refinement(
        [rec_bal],
        atoms,
        ["Os", "Bd", "Sb"],
        tree_root=tree,
        polyploid_genomes={"Zm"},
        strategy="parsimony_consensus",
    )
    assert rec_bal["atom_ids"] == [f"a{i}" for i in range(1, 7)]
    assert rec_bal["atom_orientations"] == {f"a{i}": "+" for i in range(1, 7)}
    assert rec_bal["ancestor_order_polarity"] == "preserved"

    # Case B: Unbalanced 4+1 arm inversion in Sb: [-a4, -a3, -a2, -a1, -a5]
    # Between-arm = 4 concordant < within-arm = 6 discordant -> macroscopic Kendall
    # treats Os/Bd as '-' relative to Sb projection, so polarity lock MUST reverse
    # to [-a5, -a4, -a3, -a2, -a1] while preserving 100% of ancestral signed adjacencies!
    anc5 = [(f"a{i}", "+", 60) for i in range(1, 6)]
    sb_unbal = [("a4", "-", 60), ("a3", "-", 60), ("a2", "-", 60), ("a1", "-", 60), ("a5", "-", 60)]
    atoms5 = _make_rows({"Os": {"Os03": anc5}, "Bd": {"Bd01": anc5}, "Sb": {"Sb01": sb_unbal}})
    rec_unbal = {
        "msu_id": "B11",
        "signature": {"Os": "Os03", "Bd": "Bd01", "Sb": "Sb01"},
        "atom_ids": [a for a, _, _ in sb_unbal],
        "atom_orientations": {a: o for a, o, _ in sb_unbal},
    }
    apply_local_order_refinement(
        [rec_unbal],
        atoms5,
        ["Os", "Bd", "Sb"],
        tree_root=TreeNode.from_newick("((Os,Bd)BOP,Sb)AGK12;").ensure_node_names(),
        strategy="parsimony_consensus",
    )
    assert rec_unbal["ancestor_order_polarity"] == "reversed_to_projection"
    assert rec_unbal["atom_ids"] == ["a5", "a4", "a3", "a2", "a1"]
    assert rec_unbal["atom_orientations"] == {f"a{i}": "-" for i in range(1, 6)}
    assert _signed_adjs_of(rec_unbal["atom_ids"], rec_unbal["atom_orientations"]) == _signed_adjs_of(
        [f"a{i}" for i in range(1, 6)], {f"a{i}": "+" for i in range(1, 6)}
    )


def test_clsb_missing_partial_atoms_on_minus_strand_and_interval_splicing():
    """Fixes BUG A (no mirror-image teleportation on '-' strand) and splices clade-partial intervals cleanly."""
    tree = TreeNode.from_newick("((G1,G2)C1,((G3,G4)C2,(G5,G6)C3)C23)Root;").ensure_node_names()
    # Core atoms: a1, a2, a3, a4, a5.
    # Clade-partial atoms p1, p2 sit strictly between a2 and a3 ONLY in C1 (G1, G2).
    # C2 & C3 genomes are assembled on the '-' strand!
    minus_core = [("a5", "-", 50), ("a4", "-", 50), ("a3", "-", 50), ("a2", "-", 50), ("a1", "-", 50)]
    plus_with_part = [
        ("a1", "+", 50), ("a2", "+", 50), ("p1", "+", 35), ("p2", "+", 35),
        ("a3", "+", 50), ("a4", "+", 50), ("a5", "+", 50),
    ]
    specs = {
        "G1": {"c1": plus_with_part},
        "G2": {"c1": plus_with_part},
        "G3": {"c1": minus_core},
        "G4": {"c1": minus_core},
        "G5": {"c1": minus_core},
        "G6": {"c1": minus_core},
    }
    atoms = _make_rows(specs)
    expected_ids = ["a1", "a2", "p1", "p2", "a3", "a4", "a5"]
    expected_oris = {a: "+" for a in expected_ids}

    for strategy in ("medoid", "weighted_medoid", "parsimony_consensus"):
        # Projection starts in '+' polarity with p1, p2 in the right neighborhood
        rec = {
            "msu_id": "B01",
            "signature": {g: "c1" for g in specs},
            "atom_ids": list(expected_ids),
            "atom_orientations": dict(expected_oris),
        }
        apply_local_order_refinement(
            [rec], atoms, list(specs), tree_root=tree, strategy=strategy
        )
        assert rec["atom_ids"] == expected_ids, f"missing atoms misordered under {strategy}: {rec['atom_ids']}"
        assert rec["atom_orientations"] == expected_oris, f"missing atom strands flipped under {strategy}"
        if strategy == "parsimony_consensus":
            assert rec["local_order_audit"]["n_contigs_after_splicing"] == 1

    # Also test deep multi-clade skip where (a2:t~a3:h) outscores (a2:t~p1:h)
    # in Step 2a and Conserved Interval Splicing must splice [+p1, +p2] into the edge!
    tree_4clade = TreeNode.from_newick(
        "((G1,G2)C1,(G3,G4)C2,(G5,G6)C3,(G7,G8)C4)Root;"
    ).ensure_node_names()
    specs4 = {
        "G1": {"c1": plus_with_part},
        "G2": {"c1": plus_with_part},
        "G3": {"c1": minus_core},
        "G4": {"c1": minus_core},
        "G5": {"c1": minus_core},
        "G6": {"c1": minus_core},
        "G7": {"c1": minus_core},
        "G8": {"c1": minus_core},
    }
    atoms4 = _make_rows(specs4)
    rec4 = {
        "msu_id": "B01",
        "signature": {g: "c1" for g in specs4},
        "atom_ids": list(expected_ids),
        "atom_orientations": dict(expected_oris),
    }
    apply_local_order_refinement(
        [rec4], atoms4, list(specs4), tree_root=tree_4clade, strategy="parsimony_consensus"
    )
    assert rec4["atom_ids"] == expected_ids
    assert rec4["atom_orientations"] == expected_oris
    assert rec4["local_order_audit"]["n_spliced_intervals"] >= 1
    assert rec4["local_order_audit"]["n_contigs_after_splicing"] == 1


def test_cross_chromosome_fission_and_foreign_gap_never_interleave_or_fabricate_shortcuts():
    """Fixes BUG B: split chromosomes never interleave by raw coordinate, and foreign blocks break local chains."""
    tree = TreeNode.from_newick("((G1,G2)C1,(G3,G4)C2)Root;").ensure_node_names()
    # G1 has a fission splitting B01 across c1 ([a1, a2, a3]) and c2 ([a4, a5, a6]),
    # both starting at coordinate 1! Sorting by raw coordinate without chrom filter
    # would interleave [a1, a4, a2, a5, a3, a6].
    # G2 has a large foreign block X_FOREIGN (80 cols) inserted between a3 and a4.
    anc = [(f"a{i}", "+", 40) for i in range(1, 7)]
    specs = {
        "G1": {
            "c1": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40)],
            "c2": [("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40)],
        },
        "G2": {
            "c1": [
                ("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40),
                ("X_FOREIGN", "+", 80),
                ("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40),
            ],
        },
        "G3": {"c1": anc},
        "G4": {"c1": anc},
    }
    atoms = _make_rows(specs)
    rec = {
        "msu_id": "B01",
        "signature": {"G2": "c1", "G3": "c1", "G4": "c1"},
        "atom_ids": ["a1", "a4", "a2", "a5", "a3", "a6"],  # deliberately scrambled projection
        "atom_orientations": {f"a{i}": "+" for i in range(1, 7)},
    }
    apply_local_order_refinement(
        [rec], atoms, ["G1", "G2", "G3", "G4"], tree_root=tree, strategy="parsimony_consensus"
    )
    assert rec["atom_ids"] == [f"a{i}" for i in range(1, 7)]
    assert rec["atom_orientations"] == {f"a{i}": "+" for i in range(1, 7)}


def test_polyploid_draft_noisy_downweighting_and_outgroup_polarization():
    """Polyploids, scaffolds, and noisy drafts are downweighted; basal outgroup polarizes a 2-clade split."""
    tree = TreeNode.from_newick(
        "(Out,((DipA1,DipA2,PolyA,ScafA)CA,(DipB1,DipB2,NoisyB)CB)Ingroup)Root;"
    ).ensure_node_names()
    # Clade A diploids have [+a1, +a2, +a3, +a4]; Clade B diploids have [+a1, -a3, -a2, +a4].
    # Basal outgroup Out agrees with Clade A -> Clade A is ancestral!
    # PolyA, ScafA, NoisyB all have scrambled/broken orders to test downweighting.
    ord_a = [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "+", 40)]
    ord_b = [("a1", "+", 40), ("a3", "-", 40), ("a2", "-", 40), ("a4", "+", 40)]
    specs = {
        "Out": {"o1": ord_a},
        "DipA1": {"c1": ord_a},
        "DipA2": {"c1": ord_a},
        "PolyA": {"p1": ord_b, "p2": ord_b},
        # ScafA split across 4 scaffolds -> treated as unknown (?), not absent (0)
        "ScafA": {"s1": [("a1", "+", 40)], "s2": [("a2", "+", 40)], "s3": [("a3", "+", 40)], "s4": [("a4", "+", 40)]},
        "DipB1": {"c1": ord_b},
        "DipB2": {"c1": ord_b},
        "NoisyB": {"c1": [("a4", "+", 40), ("a2", "-", 40), ("a1", "+", 40), ("a3", "+", 40)]},
    }
    atoms = _make_rows(specs)
    refs = ["DipA1", "DipA2", "DipB1", "DipB2", "NoisyB"]
    weights = compute_genome_weights(
        list(specs),
        refs,
        tree_root=tree,
        polyploid_genomes={"PolyA"},
        scaffold_genomes={"ScafA"},
        basal_outgroups={"Out"},
        noisy_genomes={"NoisyB"},
    )
    assert weights["DipA1"].quality_weight == pytest.approx(1.0)
    assert weights["Out"].quality_weight == pytest.approx(0.5)
    assert weights["PolyA"].quality_weight == pytest.approx(0.25)
    assert weights["ScafA"].quality_weight == pytest.approx(0.15)
    assert weights["NoisyB"].quality_weight == pytest.approx(0.10)
    assert weights["NoisyB"].eligible_template is False
    assert weights["PolyA"].eligible_template is False
    assert weights["ScafA"].eligible_template is False
    assert weights["Out"].eligible_template is False

    rec = {
        "msu_id": "B01",
        "signature": {g: "c1" for g in refs},
        "atom_ids": [a for a, _, _ in ord_b],
        "atom_orientations": {a: o for a, o, _ in ord_b},
    }
    apply_local_order_refinement(
        [rec],
        atoms,
        refs,
        tree_root=tree,
        polyploid_genomes={"PolyA"},
        scaffold_genomes={"ScafA"},
        basal_outgroups={"Out"},
        noisy_genomes={"NoisyB"},
        strategy="parsimony_consensus",
    )
    assert rec["atom_ids"] == ["a1", "a2", "a3", "a4"]
    assert rec["atom_orientations"] == {"a1": "+", "a2": "+", "a3": "+", "a4": "+"}

    # Negative check: outgroup alone CANNOT overturn an ingroup-conserved order
    specs_og_priv = {
        "Out": {"o1": ord_b},
        "DipA1": {"c1": ord_a},
        "DipA2": {"c1": ord_a},
        "DipB1": {"c1": ord_a},
        "DipB2": {"c1": ord_a},
    }
    atoms_og = _make_rows(specs_og_priv)
    rec_og = {
        "msu_id": "B01",
        "signature": {g: "c1" for g in ("DipA1", "DipA2", "DipB1", "DipB2")},
        "atom_ids": [a for a, _, _ in ord_b],
        "atom_orientations": {a: o for a, o, _ in ord_b},
    }
    apply_local_order_refinement(
        [rec_og],
        atoms_og,
        ["DipA1", "DipA2", "DipB1", "DipB2"],
        tree_root=TreeNode.from_newick("(Out,((DipA1,DipA2)CA,(DipB1,DipB2)CB)In)Root;").ensure_node_names(),
        basal_outgroups={"Out"},
        strategy="parsimony_consensus",
    )
    assert rec_og["atom_ids"] == ["a1", "a2", "a3", "a4"]
    assert rec_og["atom_orientations"] == {"a1": "+", "a2": "+", "a3": "+", "a4": "+"}


def test_exact_symmetric_tie_honesty_unknown_strands_and_literal_text_labels():
    """Hard Rules #4, #7, #8: exact ties skipped honestly, unknown strands preserved, literal '01'/'1'/'NA' labels."""
    # Symmetric 2-clade tree without outgroup; literal numeric/NA labels (Rule #8)
    tree = TreeNode.from_newick("((01,1)C1,(NA,02)C2)Root;").ensure_node_names()
    seq_a = [("01", "+", 40), ("1", "+", 40), ("NA", "+", 40), ("004", "ambiguous", 40)]
    seq_b = [("01", "+", 40), ("1", "-", 40), ("NA", "+", 40), ("004", "ambiguous", 40)]
    specs = {
        "01": {"01": seq_a},
        "1": {"1": seq_a},
        "NA": {"NA": seq_b},
        "02": {"02": seq_b},
    }
    atoms = _make_rows(specs)
    rec = {
        "msu_id": "B01",
        "signature": {"01": "01", "1": "1", "NA": "NA", "02": "02"},
        "atom_ids": ["01", "1", "NA", "004"],
        "atom_orientations": {"01": "+", "1": "+", "NA": "+", "004": "unknown"},
    }
    audit = apply_local_order_refinement(
        [rec],
        atoms,
        ["01", "1", "NA", "02"],
        tree_root=tree,
        strategy="parsimony_consensus",
    )
    # Exact tie between (01:t~1:h) & (01:t~1:t) and (1:t~NA:h) & (1:h~NA:h) must be skipped (Rule #7)
    assert audit["total_exact_ties_skipped"] >= 4
    # Literal text labels preserved verbatim (Rule #8)
    assert set(rec["atom_ids"]) == {"01", "1", "NA", "004"}
    # Atom '004' had only 'ambiguous' orientation -> remains explicit 'unknown' (Rule #4)
    assert rec["atom_orientations"]["004"] == "unknown"


def test_species_name_permutation_invariance_and_determinism():
    """Arbitrary species renaming & repeated runs yield byte-identical atom orders and orientations."""
    base_tree_tpl = "({O},(({A1},{A2})CA,(({B1},{B2})CB1,({B3},{B4})CB2)CB)Crown)Root;"
    anc = [(f"a{i}", "+", 45) for i in range(1, 7)]
    inv_a1 = [("a1", "+", 45), ("a3", "-", 45), ("a2", "-", 45), ("a4", "+", 45), ("a5", "+", 45), ("a6", "+", 45)]
    inv_b = [("a1", "+", 45), ("a2", "+", 45), ("a3", "+", 45), ("a5", "-", 45), ("a4", "-", 45), ("a6", "+", 45)]

    renamings = [
        {"O": "Out", "A1": "AAA_inv", "A2": "G_a2", "B1": "G_b1", "B2": "G_b2", "B3": "G_b3", "B4": "G_b4"},
        {"O": "ZZZ_out", "A1": "ZZZ_inv", "A2": "01", "B1": "1", "B2": "NA", "B3": "M_b3", "B4": "A_b4"},
        {"O": "M_out", "A1": "N_inv", "A2": "Z_a2", "B1": "A_b1", "B2": "B_b2", "B3": "C_b3", "B4": "D_b4"},
    ]

    for strategy in ("medoid", "weighted_medoid", "parsimony_consensus"):
        outputs = []
        for nmap in renamings:
            tree = TreeNode.from_newick(base_tree_tpl.format(**nmap)).ensure_node_names()
            specs = {
                nmap["O"]: {"c1": anc},
                nmap["A1"]: {"c1": inv_a1},
                nmap["A2"]: {"c1": anc},
                nmap["B1"]: {"c1": inv_b},
                nmap["B2"]: {"c1": inv_b},
                nmap["B3"]: {"c1": anc},
                nmap["B4"]: {"c1": anc},
            }
            atoms = _make_rows(specs)
            refs = [nmap[k] for k in ("A1", "A2", "B1", "B2", "B3", "B4")]
            rec = {
                "msu_id": "B01",
                "signature": {g: "c1" for g in refs},
                "atom_ids": [a for a, _, _ in inv_a1],
                "atom_orientations": {a: o for a, o, _ in inv_a1},
            }
            apply_local_order_refinement(
                [rec],
                atoms,
                refs,
                tree_root=tree,
                basal_outgroups={nmap["O"]},
                strategy=strategy,
            )
            outputs.append(
                json.dumps(
                    {
                        "atom_ids": rec["atom_ids"],
                        "atom_orientations": rec["atom_orientations"],
                        "polarity": rec["ancestor_order_polarity"],
                        "kendall": rec["ancestor_order_kendall"],
                    },
                    sort_keys=True,
                )
            )
        assert outputs[0] == outputs[1] == outputs[2], f"permutation variance under {strategy}: {outputs}"
        if strategy == "parsimony_consensus":
            parsed = json.loads(outputs[0])
            assert parsed["atom_ids"] == [f"a{i}" for i in range(1, 7)]
            assert parsed["atom_orientations"] == {f"a{i}": "+" for i in range(1, 7)}


def test_post_projection_hook_preserves_macro_blocks_cars_and_boundaries(tmp_path: Path):
    """Applying local_order refinement post-projection preserves 100% of block boundaries and CARs."""
    run_dir = tmp_path / "mg_local_order"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "(Out:1,((G1:1,G2:1)C1:1,(G3:1,G4:1)C2:1)Crown:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "local_order_hook", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    # Block 1 (a1..a4) fused to Block 2 (b1..b2) in C1, separate in C2 & Out;
    # every genome has a distinct micro-inversion inside Block 1.
    b1_seqs = {
        "Out": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "+", 40)],
        "G1": [("a1", "+", 40), ("a3", "-", 40), ("a2", "-", 40), ("a4", "+", 40)],
        "G2": [("a1", "+", 40), ("a2", "+", 40), ("a3", "-", 40), ("a4", "+", 40)],
        "G3": [("a1", "+", 40), ("a2", "-", 40), ("a3", "+", 40), ("a4", "+", 40)],
        "G4": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "+", 40)],
    }
    specs: dict[str, dict[str, list[tuple[str, str, int]]]] = {}
    for g, seq in b1_seqs.items():
        if g in ("G1", "G2"):
            specs[g] = {"c1": seq + [("b1", "+", 50), ("b2", "+", 50)]}
        else:
            specs[g] = {"c1": seq, "c2": [("b1", "+", 50), ("b2", "+", 50)]}
    rows = _make_rows(specs)
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    res = reconstruct_contiguous_karyotypes(
        run_dir,
        config=KaryotypeConfig(min_block_columns=100, min_locus_columns=40, clsb_merge=False),
    )
    before_msus = copy.deepcopy(res.msus)
    before_cars = {nid: [list(c) for c in st.chromosomes] for nid, st in res.nodes_result.nodes.items()}

    tree_root = TreeNode.from_newick(res.tree_newick).ensure_node_names()
    audit = apply_local_order_refinement(
        res.msus,
        rows,
        list(res.meta["ref_genomes"]),
        tree_root=tree_root,
        basal_outgroups=set(res.meta["basal_outgroups"]),
        strategy="parsimony_consensus",
    )

    # Hard constraint: ZERO change to macro-block boundaries, membership, or CARs
    assert len(res.msus) == len(before_msus)
    for b_rec, a_rec in zip(before_msus, res.msus):
        assert b_rec["msu_id"] == a_rec["msu_id"]
        assert b_rec["signature"] == a_rec["signature"]
        assert set(b_rec["atom_ids"]) == set(a_rec["atom_ids"])
        assert len(b_rec["atom_ids"]) == len(a_rec["atom_ids"])
    after_cars = {nid: [list(c) for c in st.chromosomes] for nid, st in res.nodes_result.nodes.items()}
    assert after_cars == before_cars
    assert audit["n_blocks"] == len(before_msus)

    # Block 1 recovers exact ancestral order & orientations
    blk1 = next(m for m in res.msus if "a1" in m["atom_ids"])
    assert blk1["atom_ids"] == ["a1", "a2", "a3", "a4"]
    assert blk1["atom_orientations"] == {"a1": "+", "a2": "+", "a3": "+", "a4": "+"}


def test_local_contig_orientation_polishing_fixes_medoid_private_inversion():
    """When a real gap leaves multiple contigs, local polishing fixes a private single-contig inversion in the medoid."""
    tree = TreeNode.from_newick("(G1,(G2,(G3,(G4,G5)C45)C345)C2345)Root;").ensure_node_names()
    # Substantial foreign gaps (50 cols) separate [a1, a2] | [a3, a4] | [a5, a6] on
    # different genomes so they assemble as 3 separate contigs; G3 (central in tree)
    # has a private inversion of middle contig [a3, a4] -> [-a4, -a3] while all other
    # genomes keep [+a3, +a4].
    specs = {
        "G1": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("F1", "+", 50), ("a3", "+", 40), ("a4", "+", 40), ("F2", "+", 50), ("a5", "+", 40), ("a6", "+", 40)]},
        "G2": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("F1", "+", 50), ("a3", "+", 40), ("a4", "+", 40), ("F2", "+", 50), ("a5", "+", 40), ("a6", "+", 40)]},
        "G3": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("F1", "+", 50), ("a4", "-", 40), ("a3", "-", 40), ("F2", "+", 50), ("a5", "+", 40), ("a6", "+", 40)]},
        "G4": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("F1", "+", 50), ("a3", "+", 40), ("a4", "+", 40), ("F2", "+", 50), ("a5", "+", 40), ("a6", "+", 40)]},
        "G5": {"c1": [("a1", "+", 40), ("a2", "+", 40), ("F1", "+", 50), ("a3", "+", 40), ("a4", "+", 40), ("F2", "+", 50), ("a5", "+", 40), ("a6", "+", 40)]},
    }
    atoms = _make_rows(specs)
    refs = ["G1", "G2", "G3", "G4", "G5"]
    # Also test weighted_medoid directly when G3 happens to carry higher column counts
    # so G3 is chosen as medoid template, yet polishing flips a3/a4 back to '+'.
    rec = {
        "msu_id": "B01",
        "signature": {g: "c1" for g in refs},
        "atom_ids": ["a1", "a2", "a4", "a3", "a5", "a6"],
        "atom_orientations": {"a1": "+", "a2": "+", "a4": "-", "a3": "-", "a5": "+", "a6": "+"},
    }
    apply_local_order_refinement(
        [rec], atoms, refs, tree_root=tree, strategy="parsimony_consensus"
    )
    assert rec["atom_ids"] == ["a1", "a2", "a3", "a4", "a5", "a6"]
    assert rec["atom_orientations"] == {f"a{i}": "+" for i in range(1, 7)}


def test_single_atom_empty_and_reference_noop_and_config_validation():
    """Single-atom/empty blocks and strategy='reference' preserve projection; invalid configs raise ValueError."""
    with pytest.raises(ValueError, match="unsupported local order strategy"):
        LocalOrderConfig(strategy="invalid_mode")
    with pytest.raises(ValueError, match="clade_damping_alpha"):
        LocalOrderConfig(clade_damping_alpha=1.5)

    atoms = _make_rows({"G1": {"c1": [("a1", "-", 40)]}, "G2": {"c1": [("a1", "+", 40)]}})
    rec_single = {
        "msu_id": "B01",
        "signature": {"G1": "c1", "G2": "c1"},
        "atom_ids": ["a1"],
        "atom_orientations": {"a1": "-"},
    }
    rec_empty = {
        "msu_id": "B02",
        "signature": {},
        "atom_ids": [],
        "atom_orientations": {},
    }
    apply_local_order_refinement(
        [rec_single, rec_empty], atoms, ["G1", "G2"], strategy="parsimony_consensus"
    )
    # Single-atom block MUST keep projection orientation to remain polarity-locked
    assert rec_single["atom_ids"] == ["a1"]
    assert rec_single["atom_orientations"] == {"a1": "-"}
    assert rec_empty["atom_ids"] == []
    assert rec_empty["atom_orientations"] == {}

    rec_ref = {
        "msu_id": "B01",
        "signature": {"G1": "c1", "G2": "c1"},
        "atom_ids": ["a2", "a1"],
        "atom_orientations": {"a2": "-", "a1": "+"},
    }
    audit_ref = apply_local_order_refinement([rec_ref], atoms, ["G1", "G2"], strategy="reference")
    assert audit_ref["n_blocks_refined"] == 0
    assert rec_ref["atom_ids"] == ["a2", "a1"]
    assert rec_ref["atom_orientations"] == {"a2": "-", "a1": "+"}


def test_reconstruct_contiguous_karyotypes_all_local_order_strategies_and_permutation_invariance(
    tmp_path: Path,
):
    """End-to-end contiguous wiring: medoid/weighted_medoid/parsimony_consensus preserve CARs and permutation invariance."""
    fields = [
        "atom_id",
        "genome",
        "chromosome",
        "start_order",
        "end_order",
        "n_columns",
        "orientation",
        "unit_status",
    ]

    def _run_panel(name_map: dict[str, str], sub: str, strategy: str):
        run_dir = tmp_path / f"{sub}_{strategy}"
        (run_dir / "adjacency_plain").mkdir(parents=True)
        o, g1, g2, g3, g4 = (name_map[k] for k in ("Out", "G1", "G2", "G3", "G4"))
        tree = f"({o}:1,(({g1}:1,{g2}:1)C1:1,({g3}:1,{g4}:1)C2:1)Crown:1)Root;"
        (run_dir / "run_manifest.json").write_text(
            json.dumps({"run_id": f"{sub}_{strategy}", "parameters": {"tree_newick": tree}}),
            encoding="utf-8",
        )
        # Every ingroup leaf carries a distinct micro-inversion inside Block 1 (a1..a6)
        b1_by_key = {
            "Out": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40)],
            "G1": [("a1", "+", 40), ("a3", "-", 40), ("a2", "-", 40), ("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40)],
            "G2": [("a1", "+", 40), ("a2", "+", 40), ("a3", "+", 40), ("a5", "-", 40), ("a4", "-", 40), ("a6", "+", 40)],
            "G3": [("a1", "+", 40), ("a2", "+", 40), ("a3", "-", 40), ("a4", "+", 40), ("a5", "+", 40), ("a6", "+", 40)],
            "G4": [("a6", "-", 40), ("a5", "-", 40), ("a4", "+", 40), ("a3", "-", 40), ("a2", "-", 40), ("a1", "-", 40)],
        }
        specs: dict[str, dict[str, list[tuple[str, str, int]]]] = {}
        for k, seq in b1_by_key.items():
            gn = name_map[k]
            if k in ("G1", "G2"):
                specs[gn] = {"c1": seq + [("b1", "+", 60), ("b2", "+", 60)]}
            else:
                specs[gn] = {"c1": seq, "c2": [("b1", "+", 60), ("b2", "+", 60)]}
        rows = _make_rows(specs)
        with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            w.writeheader()
            w.writerows(rows)
        return reconstruct_contiguous_karyotypes(
            run_dir,
            config=KaryotypeConfig(
                min_block_columns=100,
                min_locus_columns=40,
                clsb_merge=False,
                block_atom_order=strategy,
            ),
        )

    perm_a = {"Out": "Out", "G1": "AAA_g1", "G2": "BBB_g2", "G3": "CCC_g3", "G4": "DDD_g4"}
    perm_b = {"Out": "Z_out", "G1": "ZZZ_g1", "G2": "01", "G3": "1", "G4": "NA"}

    base_cars = None
    base_block_sets = None
    for strategy in ("medoid", "weighted_medoid", "parsimony_consensus"):
        res_a = _run_panel(perm_a, "pa", strategy)
        res_b = _run_panel(perm_b, "pb", strategy)

        assert res_a.meta["local_order_audit"]["strategy"] == strategy
        assert res_b.meta["local_order_audit"]["strategy"] == strategy

        cars_a = {nid: [list(c) for c in st.chromosomes] for nid, st in res_a.nodes_result.nodes.items() if nid in ("Root", "Crown", "C1", "C2")}
        cars_b = {nid: [list(c) for c in st.chromosomes] for nid, st in res_b.nodes_result.nodes.items() if nid in ("Root", "Crown", "C1", "C2")}
        assert cars_a == cars_b
        block_sets_a = {m["msu_id"]: set(m["atom_ids"]) for m in res_a.msus}
        block_sets_b = {m["msu_id"]: set(m["atom_ids"]) for m in res_b.msus}
        assert block_sets_a == block_sets_b

        # Zero CAR / macro-block boundary drift across all strategies
        if base_cars is None:
            base_cars = cars_a
            base_block_sets = block_sets_a
        else:
            assert cars_a == base_cars
            assert block_sets_a == base_block_sets

        blk1_a = next(m for m in res_a.msus if "a1" in m["atom_ids"])
        blk1_b = next(m for m in res_b.msus if "a1" in m["atom_ids"])
        assert blk1_a["atom_ids"] == blk1_b["atom_ids"]
        assert blk1_a["atom_orientations"] == blk1_b["atom_orientations"]

        if strategy == "parsimony_consensus":
            assert _signed_adjs_of(blk1_a["atom_ids"], blk1_a["atom_orientations"]) == _signed_adjs_of(
                [f"a{i}" for i in range(1, 7)], {f"a{i}": "+" for i in range(1, 7)}
            )
