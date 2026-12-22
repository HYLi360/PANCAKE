#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit and synthetic ground-truth tests for pancake.multigenome.linkage_biology."""

from __future__ import annotations

import itertools
import json
import math
from pathlib import Path

import pytest

from pancake.multigenome.linkage_biology import (
    CONFIDENCE_SCALE,
    LinkageBiologyConfig,
    analyze_linkage_biology,
    benjamini_hochberg,
    broken_stick_continuous_sf,
    broken_stick_discrete_sf,
    fisher_enrichment_table,
    sankoff_unit_parsimony,
)
from pancake.multigenome.tree import SpeciesTree


# ---------------------------------------------------------------------------
# Helpers for synthetic multigenome run directories
# ---------------------------------------------------------------------------


def _write_tsv(path: Path, header: list[str], rows: list[list[object]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = ["\t".join(header)]
    for row in rows:
        lines.append("\t".join(str(v) for v in row))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _atom_row(
    atom_id: str,
    instance_id: str,
    genome: str,
    chromosome: str,
    start_order: int,
    end_order: int,
    n_columns: int,
    orientation: str = "+",
    *,
    copy_status: str = "single",
    copy_slot_id: str = "single",
    genes: list[str] | None = None,
) -> list[object]:
    g_list = genes if genes is not None else [f"{genome}_{atom_id}_g{i}" for i in range(1, n_columns + 1)]
    encoded_genes = json.dumps([[genome, g] for g in g_list], separators=(",", ":"))
    cols = json.dumps([f"C_{atom_id}_{i}" for i in range(1, n_columns + 1)], separators=(",", ":"))
    return [
        atom_id,
        instance_id,
        genome,
        chromosome,
        start_order,
        end_order,
        n_columns,
        orientation,
        f"SC_{instance_id}",
        1,
        copy_status,
        copy_slot_id,
        "unknown",
        "[]",
        "unknown",
        "present",
        "segment",
        "[]",
        "SR_1",
        "[]",
        "gene_order",
        cols,
        encoded_genes,
    ]


ATOMS_HEADER = [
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


# ---------------------------------------------------------------------------
# 1. Pure Statistical Primitives
# ---------------------------------------------------------------------------


def test_broken_stick_discrete_sf_exact_enumeration() -> None:
    # Exact stars-and-bars check: N = 6 excess units into m = 3 pieces (min_piece = 8)
    # Total compositions: C(6 + 2, 2) = 28.
    m = 3
    min_k = 8
    total_len = 6 + m * min_k  # 30
    all_comps = [
        (a, b, 6 - a - b)
        for a in range(7)
        for b in range(7 - a)
    ]
    assert len(all_comps) == 28
    for y in range(7):
        exact_prob = sum(1 for c in all_comps if c[0] >= y) / len(all_comps)
        got = broken_stick_discrete_sf(min_k + y, total_len, m, min_k)
        assert got is not None
        assert math.isclose(got, exact_prob, rel_tol=1e-12, abs_tol=1e-12)

    # Boundary & degenerate cases
    assert broken_stick_discrete_sf(10, 10, 1, 8) is None
    assert broken_stick_discrete_sf(8, 16, 2, 8) is None  # N_excess == 0
    assert broken_stick_discrete_sf(8, 40, 2, 8) == 1.0
    assert broken_stick_discrete_sf(100, 40, 2, 8) == 0.0

    # Large-N convergence to continuous broken-stick (1 - y/N)^(m-1)
    p_disc = broken_stick_discrete_sf(208, 1080, 10, 8)
    p_cont = broken_stick_continuous_sf(208.0, 1080.0, 10, 8.0)
    assert p_disc is not None and p_cont is not None
    assert abs(p_disc - p_cont) < 0.01


def test_benjamini_hochberg_exact_and_unknown_slots() -> None:
    pvals = [0.001, "unknown", 0.02, 0.02, 0.5, None]
    qvals = benjamini_hochberg(pvals)
    assert qvals[1] == "unknown"
    assert qvals[5] == "unknown"
    # m = 4 valid p-values: sorted [0.001, 0.02, 0.02, 0.5]
    # raw m*p/rank: [0.004, 0.04, 0.026666..., 0.5]
    # step-up monotone: [0.004, 0.026666..., 0.026666..., 0.5]
    assert math.isclose(float(qvals[0]), 0.004, rel_tol=1e-9)
    assert math.isclose(float(qvals[2]), 4 * 0.02 / 3, rel_tol=1e-9)
    assert math.isclose(float(qvals[3]), 4 * 0.02 / 3, rel_tol=1e-9)
    assert math.isclose(float(qvals[4]), 0.5, rel_tol=1e-9)


def test_sankoff_unit_parsimony_dense_clade_polytomy_and_ambiguity() -> None:
    genomes = ["Out", "R1", "R2", "R3", "R4", "R5", "A1", "A2", "B1", "B2"]
    tree = SpeciesTree.from_newick(
        "(Out,((R1,(R2,(R3,(R4,R5))))Dense,(A1,A2)CladeA,(B1,B2)CladeB)Ingroup)Root;",
        genomes,
    )

    # Case 1: Single ancestral break in 5-species Dense clade -> 1 transition, NOT 5!
    dense_states = {
        g: frozenset(("p_dense",)) if g.startswith("R") else frozenset(("p_anc",))
        for g in genomes
    }
    res1 = sankoff_unit_parsimony(tree, dense_states)
    assert res1["min_transitions"] == 1
    assert res1["n_independent_clades"] == 1
    assert res1["min_derived_clade_size"] == 5
    assert res1["root_state_ambiguity"] == "unique"
    assert res1["optimal_root_states"] == ("p_anc",)

    # Case 2: Independent breaks in Dense, A1, B1, B2 -> 4 transitions
    reuse_states = {
        "Out": frozenset(("p_anc",)),
        "R1": frozenset(("p_r",)),
        "R2": frozenset(("p_r",)),
        "R3": frozenset(("p_r",)),
        "R4": frozenset(("p_r",)),
        "R5": frozenset(("p_r",)),
        "A1": frozenset(("p_a1",)),
        "A2": frozenset(("p_anc",)),
        "B1": frozenset(("p_b1",)),
        "B2": frozenset(("p_b2",)),
    }
    res2 = sankoff_unit_parsimony(tree, reuse_states)
    assert res2["min_transitions"] == 4
    assert res2["n_independent_clades"] == 4
    assert res2["root_state_ambiguity"] == "unique"

    # Case 3: Root split tie -> Hard Rule #7 explicit "ambiguous"
    tie_states = {
        g: frozenset(("p_out",)) if g == "Out" else frozenset(("p_in",))
        for g in genomes
    }
    res3 = sankoff_unit_parsimony(tree, tie_states)
    assert res3["min_transitions"] == 1
    assert res3["root_state_ambiguity"] == "ambiguous"
    assert set(res3["optimal_root_states"]) == {"p_in", "p_out"}

    # Case 4: Polymorphic polyploid leaf carrying both ancestral + rearranged paralog -> 0 spurious breaks
    poly_states = {g: frozenset(("p_anc",)) for g in genomes}
    poly_states["A1"] = frozenset(("p_anc", "p_wgd_rearr"))
    res4 = sankoff_unit_parsimony(tree, poly_states)
    assert res4["min_transitions"] == 0


def test_fisher_enrichment_table_exact_values() -> None:
    target = {f"g{i}" for i in range(1, 21)}  # 20 target genes
    bg = {f"g{i}" for i in range(21, 121)}  # 100 background genes
    gene_to_cats: dict[str, set[str]] = {}
    # Cat_Enriched: 15/20 in target, 5/100 in bg
    for i in range(1, 16):
        gene_to_cats[f"g{i}"] = {"Cat_Enriched", "Shared_GO"}
    for i in range(16, 21):
        gene_to_cats[f"g{i}"] = {"Cat_Depleted"}
    for i in range(21, 26):
        gene_to_cats[f"g{i}"] = {"Cat_Enriched"}
    for i in range(26, 121):
        gene_to_cats[f"g{i}"] = {"Cat_Depleted", "Shared_GO"}

    recs = fisher_enrichment_table(
        target, bg, gene_to_cats, contrast="overlays_vs_backbone", min_category_genes=3
    )
    by_cat = {r.category: r for r in recs}
    assert set(by_cat) == {"Cat_Enriched", "Cat_Depleted", "Shared_GO"}
    en = by_cat["Cat_Enriched"]
    assert (en.n_target_in_cat, en.n_target_not_in_cat, en.n_bg_in_cat, en.n_bg_not_in_cat) == (15, 5, 5, 95)
    assert en.direction == "enriched"
    assert en.q_enriched_bh < 1e-8
    assert isinstance(en.odds_ratio, float) and math.isclose(en.odds_ratio, (15 * 95) / (5 * 5), rel_tol=1e-6)
    dep = by_cat["Cat_Depleted"]
    assert dep.direction == "depleted"
    assert dep.q_depleted_bh < 1e-8


# ---------------------------------------------------------------------------
# 2. Pillar (a): CELB Broken-Stick Null + Physical Mb + Single-Atom Chroms
# ---------------------------------------------------------------------------


def test_celb_broken_stick_null_and_physical_mb(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    bed_dir = tmp_path / "beds"
    genomes = ["Out", "SpA", "SpB", "SpC", "SpD"]
    tree_nwk = "(Out,((SpA,SpB)AB,(SpC,SpD)CD)In)Root;"

    # chr1 has 15 atoms: 14 of size 10 cols, 1 extreme CELB ("S_CELB") of size 220 cols
    # chr_micro has 1 intact single-atom chromosome ("S_MICRO") of size 50 cols
    atom_specs = [(f"S_{i:02d}", 10, 50_000) for i in range(1, 15)] + [("S_CELB", 220, 8_000_000)]
    atom_rows = []
    bed_rows = []
    for g in genomes:
        cur_ord = 1
        cur_bp = 100_000
        for aid, n_cols, span_bp in atom_specs:
            s_ord = cur_ord
            e_ord = cur_ord + n_cols - 1
            genes = [f"{g}_{aid}_g{k}" for k in range(1, n_cols + 1)]
            atom_rows.append(
                _atom_row(aid, f"SI_{g}_{aid}", g, "chr1", s_ord, e_ord, n_cols, "+", genes=genes)
            )
            if g == "SpA":
                step = max(100, span_bp // max(1, n_cols))
                for idx_k, gid in enumerate(genes):
                    bed_rows.append(["chr1", gid, cur_bp + idx_k * step, cur_bp + idx_k * step + 50, "+", s_ord + idx_k])
            cur_ord = e_ord + 2
            cur_bp += span_bp + 10_000
        # Single-atom microchromosome
        m_genes = [f"{g}_S_MICRO_g{k}" for k in range(1, 51)]
        atom_rows.append(
            _atom_row("S_MICRO", f"SI_{g}_MICRO", g, "chr_micro", 1, 50, 50, "+", genes=m_genes)
        )
        if g == "SpA":
            for idx_k, gid in enumerate(m_genes):
                bed_rows.append(["chr_micro", gid, 1000 + idx_k * 1000, 1500 + idx_k * 1000, "+", idx_k + 1])

    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)
    _write_tsv(bed_dir / "SpA.bed", ["chr", "gene_id", "start", "end", "strand", "order"], bed_rows)

    res = analyze_linkage_biology(
        run_dir,
        tree_newick=tree_nwk,
        bed_dir=bed_dir,
        focal_genome="SpA",
        seed=7,
        config=LinkageBiologyConfig(n_mc_replicates=1000),
    )
    assert res.bed_status == "loaded"
    by_aid = {r.atom_id: r for r in res.atom_conservation}

    celb = by_aid["S_CELB"]
    assert celb.celb_status == "celb_candidate"
    assert isinstance(celb.p_chr_broken_stick, float) and celb.p_chr_broken_stick < 1e-6
    assert isinstance(celb.q_chr_bh, float) and celb.q_chr_bh < 1e-5
    assert isinstance(celb.p_mc_broken_stick, float) and celb.p_mc_broken_stick < 0.01
    assert isinstance(celb.q_chr_mb_bh, float) and celb.q_chr_mb_bh < 1e-5
    assert celb.physical_coordinate_system == "bp"
    assert celb.confidence_scale == CONFIDENCE_SCALE
    assert celb.spans_basal_outgroup == "yes"
    assert celb.mrca_node == "Root"

    bg_atom = by_aid["S_01"]
    assert bg_atom.celb_status == "background"
    assert isinstance(bg_atom.q_chr_bh, float) and bg_atom.q_chr_bh > 0.5

    micro = by_aid["S_MICRO"]
    assert micro.celb_status == "single_atom_chromosome"
    assert micro.null_model_status == "single_atom_chromosome"
    assert micro.p_chr_broken_stick == "unknown"


# ---------------------------------------------------------------------------
# 3. Pillar (b): Phylogenetically-Independent Breakpoint Reuse & Stratigraphy
# ---------------------------------------------------------------------------


def test_phylogenetic_breakpoint_reuse_and_stratigraphy(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    genomes = ["Out", "R1", "R2", "R3", "R4", "R5", "A1", "A2", "B1", "B2"]
    tree_nwk = "(Out,((R1,(R2,(R3,(R4,R5))))Dense,(A1,A2)CladeA,(B1,B2)CladeB)Ingroup)Root;"

    # 20 background extremities with single-branch rearrangements + 3 focal test extremities:
    # 1. S_HOT:t broken independently in Dense (partner X1), A1 (X2), B1 (X3), B2 (X4), Out (X5) -> 5 transitions!
    # 2. S_DENSE:t broken ONCE on Dense stem (5 species all share partner Y1; rest share Y0) -> 1 transition!
    # 3. S_PRIV:t broken ONCE in A2 only (partner Z1; rest share Z0) -> 1 private transition!
    atom_rows = []
    rb_rows = []
    hb_rows = []

    def add_chain(g: str, ch: str, atoms_orient: list[tuple[str, str]]) -> list[str]:
        iids = []
        pos = 1
        for aid, ori in atoms_orient:
            iid = f"SI_{g}_{ch}_{aid}"
            atom_rows.append(_atom_row(aid, iid, g, ch, pos, pos + 9, 10, ori))
            iids.append(iid)
            pos += 12
        return iids

    for g in genomes:
        # Chromosome 1: S_HOT followed by clade-specific partners -> multi-clade reuse hotspot
        if g.startswith("R"):
            hot_partner = "S_HP_R"
        elif g == "A1":
            hot_partner = "S_HP_A1"
        elif g == "B1":
            hot_partner = "S_HP_B1"
        elif g == "B2":
            hot_partner = "S_HP_B2"
        elif g == "Out":
            hot_partner = "S_HP_OUT"
        else:
            hot_partner = "S_HP_ANC"
        hot_iids = add_chain(g, "chr1", [("S_HOT", "+"), (hot_partner, "+")])

        # Chromosome 2: S_DENSE -> single ancestral break in 5-species Dense clade
        dense_partner = "S_DP_R" if g.startswith("R") else "S_DP_ANC"
        dense_iids = add_chain(g, "chr2", [("S_DENSE", "+"), (dense_partner, "+")])
        # Mark refined_boundaries: observed in all 5 Dense species, projected in others!
        rb_rows.append([
            g, "chr2", "S_DENSE", dense_partner, dense_iids[0], dense_iids[1],
            "observed" if g.startswith("R") else "projected",
            "gene_order", 10, 13, 2, 10, 13, 2, 2, 0, 0, 2, "unchanged", "[]",
        ])

        # Chromosome 3: S_PRIV -> private break in A2 only
        priv_partner = "S_PP_A2" if g == "A2" else "S_PP_ANC"
        add_chain(g, "chr3", [("S_PRIV", "+"), (priv_partner, "+")])

        # 18 additional background chromosomes with 1 single-branch break each (so conditional null has E >= 20)
        for k in range(1, 19):
            p_k = f"S_BG{k}_ALT" if g == "B2" else f"S_BG{k}_ANC"
            add_chain(g, f"chrBG{k}", [(f"S_BG{k}", "+"), (p_k, "+")])

        # Chromosome 4 (Stratigraphy test for A1): [S_ST1, S_ST2, S_ST3, S_ST4]
        # (ST1, ST2) closed at CladeA AND Ingroup (opens at Root)
        # (ST2, ST3) closed at CladeA only (opens at Ingroup)
        # (ST3, ST4) never closed (leaf_only, opens at CladeA)
        st_iids = add_chain(g, "chr4", [("S_ST1", "+"), ("S_ST2", "+"), ("S_ST3", "+"), ("S_ST4", "+")])
        if g in {"A1", "A2"}:
            # CladeA hierarchical blocks: [ST1, ST2, ST3] merged (2 closed), [ST4] separate
            hb_rows.append([
                "CladeA", "false", "HB_CladeA_1", 3, '["A1","A2"]', g, "chr4", 1, 34,
                "gene_order", "+", 2, '["S_ST1","S_ST2","S_ST3"]', json.dumps(st_iids[:3]),
            ])
            hb_rows.append([
                "CladeA", "false", "HB_CladeA_2", 1, '["A1","A2"]', g, "chr4", 37, 46,
                "gene_order", "+", 0, '["S_ST4"]', json.dumps([st_iids[3]]),
            ])
        if g != "Out":
            # Ingroup hierarchical blocks: [ST1, ST2] merged (1 closed), [ST3], [ST4] separate
            hb_rows.append([
                "Ingroup", "false", "HB_Ingroup_1", 2, json.dumps([x for x in genomes if x != "Out"]),
                g, "chr4", 1, 22, "gene_order", "+", 1, '["S_ST1","S_ST2"]', json.dumps(st_iids[:2]),
            ])
            hb_rows.append([
                "Ingroup", "false", "HB_Ingroup_2", 1, json.dumps([x for x in genomes if x != "Out"]),
                g, "chr4", 25, 34, "gene_order", "+", 0, '["S_ST3"]', json.dumps([st_iids[2]]),
            ])
            hb_rows.append([
                "Ingroup", "false", "HB_Ingroup_3", 1, json.dumps([x for x in genomes if x != "Out"]),
                g, "chr4", 37, 46, "gene_order", "+", 0, '["S_ST4"]', json.dumps([st_iids[3]]),
            ])
        # Root: all open
        for idx_s, (aid_s, iid_s) in enumerate(zip(["S_ST1", "S_ST2", "S_ST3", "S_ST4"], st_iids)):
            hb_rows.append([
                "Root", "true", f"HB_Root_{idx_s}", 1, json.dumps(genomes),
                g, "chr4", 1 + idx_s * 12, 10 + idx_s * 12, "gene_order", "+", 0,
                json.dumps([aid_s]), json.dumps([iid_s]),
            ])

    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)
    _write_tsv(
        run_dir / "refined_boundaries.tsv",
        [
            "genome", "chromosome", "left_atom_id", "right_atom_id",
            "left_instance_id", "right_instance_id", "boundary_status",
            "coordinate_system", "raw_left_order", "raw_right_order", "raw_width",
            "refined_left_order", "refined_right_order", "refined_width",
            "n_region_genes", "n_assigned_left", "n_assigned_right",
            "n_ambiguous", "refinement_status", "supporting_blocks",
        ],
        rb_rows,
    )
    _write_tsv(
        run_dir / "hierarchical_blocks.tsv",
        [
            "node_id", "is_root", "block_id", "n_atoms", "support_genomes",
            "genome", "chromosome", "start_order", "end_order",
            "coordinate_system", "orientation", "closed_boundaries",
            "atom_ids", "instance_ids",
        ],
        hb_rows,
    )

    res = analyze_linkage_biology(
        run_dir,
        tree_newick=tree_nwk,
        focal_genome="A1",
        seed=13,
        config=LinkageBiologyConfig(n_mc_replicates=1000),
    )

    by_ext = {r.extremity_id: r for r in res.breakpoint_reuse}

    # S_HOT:t must be a statistically significant breakpoint reuse hotspot
    hot = by_ext["S_HOT:t"]
    assert hot.n_parsimony_transitions == 5
    assert hot.n_independent_clades == 5
    assert hot.reuse_class == "breakpoint_reuse_hotspot"
    assert isinstance(hot.q_reuse_bh, float) and hot.q_reuse_bh < 0.05
    assert isinstance(hot.p_reuse_mc, float) and hot.p_reuse_mc < 0.05

    # S_DENSE:t has 5 observed species in dense clade, yet 1 phylogenetic transition -> single_clade_rearrangement!
    dense = by_ext["S_DENSE:t"]
    assert dense.n_observed_refined_genomes == 5
    assert dense.n_projected_refined_genomes == 5
    assert dense.n_observed_independent_clades == 1
    assert dense.n_parsimony_transitions == 1
    assert dense.reuse_class == "single_clade_rearrangement"

    # S_PRIV:t is a single-leaf private break
    priv = by_ext["S_PRIV:t"]
    assert priv.n_parsimony_transitions == 1
    assert priv.reuse_class == "private_lineage_break"

    # Stratigraphy on A1 chr4
    chr4_strat = [r for r in res.boundary_stratigraphy if r.chromosome == "chr4"]
    assert len(chr4_strat) == 3
    b0, b1, b2 = chr4_strat
    assert (b0.closure_node, b0.deepest_intact_node, b0.break_emergence_node) == ("CladeA", "Ingroup", "Root")
    assert (b1.closure_node, b1.deepest_intact_node, b1.break_emergence_node) == ("CladeA", "CladeA", "Ingroup")
    assert (b2.closure_node, b2.deepest_intact_node, b2.break_emergence_node) == ("none", "leaf_only", "CladeA")
    assert b0.linkage_age_fraction > b1.linkage_age_fraction > b2.linkage_age_fraction == 0.0

    # Per-node condensation curve
    cond_by_node = {r.node_id: r for r in res.node_condensation}
    assert cond_by_node["CladeA"].boundary_closure_fraction > cond_by_node["Ingroup"].boundary_closure_fraction
    assert cond_by_node["Root"].closed_boundaries == 0


# ---------------------------------------------------------------------------
# 4. Pillar (c): Overlays, Instability Hotspots, & Taxon-Agnostic Enrichment
# ---------------------------------------------------------------------------


def test_overlays_hotspots_and_taxon_agnostic_enrichment(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    genomes = ["SpA", "SpB", "SpC"]
    # Build 10 backbone atoms across orders 1..500 on chr1 (40 genes each -> 400 backbone genes)
    # Plus concentrated overlay cluster in window 1..100 (40 paralog_shadow genes)
    # and sparse overlays elsewhere (5 genes across orders 101..500)
    atom_rows = []
    ov_rows = []
    annot_rows = []
    rule_annot_rows = []

    for g in genomes:
        for k in range(10):
            s_ord = k * 50 + 1
            e_ord = s_ord + 39
            aid = f"S_BB_{k}"
            genes = [f"{g}_BB_{k}_{i}" for i in range(40)]
            atom_rows.append(_atom_row(aid, f"SI_{g}_{k}", g, "chr1", s_ord, e_ord, 40, "+", genes=genes))
            if g == "SpA":
                for gid in genes:
                    cat = "Conserved_TF;Core_Dev" if k == 0 else "Housekeeping"
                    annot_rows.append(["SpA", gid, cat])
                    rule_annot_rows.append([gid, "CONSERVED_A1" if k == 0 else "HKG_1"])

    # Overlay cluster in SpA window 1..100 (40 genes in 2 paralog_shadow stretches + 1 micro_inversion)
    hot_ov_genes = [f"SpA_OV_HOT_{i}" for i in range(40)]
    ov_rows.append([
        "SpA", "chr1", 41, 49, "gene_order", 20, "nonlinear_occurrence", 3,
        "between", "paralog_shadow", "none", "none", '["S_BB_0"]', "[]",
        json.dumps([["SpA", gid] for gid in hot_ov_genes[:20]]),
    ])
    ov_rows.append([
        "SpA", "chr1", 91, 99, "gene_order", 20, "minority_short_run", 4,
        "between", "micro_inversion", "none", "none", '["S_BB_1"]', "[]",
        json.dumps([["SpA", gid] for gid in hot_ov_genes[20:]]),
    ])
    # Sparse overlays in windows 201..500
    sparse_ov_genes = [f"SpA_OV_SP_{i}" for i in range(4)]
    for idx_s, gid in enumerate(sparse_ov_genes):
        o_pos = 245 + idx_s * 50
        ov_rows.append([
            "SpA", "chr1", o_pos, o_pos, "gene_order", 1, "subscale_run", 2,
            "between", "transposed_insertion", "none", "none", '["S_BB_4"]', "[]",
            json.dumps([["SpA", gid]]),
        ])

    for gid in hot_ov_genes:
        annot_rows.append(["SpA", gid, "Rapid_Tandem_Array"])
        rule_annot_rows.append([gid, "RTA99A"])
    for gid in sparse_ov_genes:
        annot_rows.append(["SpA", gid, "Housekeeping"])
        rule_annot_rows.append([gid, "HKG_2"])

    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)
    _write_tsv(
        run_dir / "overlays.tsv",
        [
            "genome", "chromosome", "start_order", "end_order", "coordinate_system",
            "n_columns", "reason", "round", "relation", "micro_event",
            "host_atom_id", "host_instance_id", "home_atom_ids", "column_ids", "genes",
        ],
        ov_rows,
    )
    annot_path = tmp_path / "annotations.tsv"
    _write_tsv(annot_path, ["genome", "gene_id", "category"], annot_rows)

    res = analyze_linkage_biology(
        run_dir,
        focal_genome="SpA",
        annotation_tsv=annot_path,
        seed=5,
        config=LinkageBiologyConfig(overlay_window_genes=100, n_mc_replicates=200),
    )
    assert res.overlay_status == "loaded"
    assert res.annotation_status == "loaded"
    assert res.overlay_summary["focal_by_micro_event"]["paralog_shadow"] == 1
    assert res.overlay_summary["focal_by_micro_event"]["micro_inversion"] == 1
    assert res.overlay_summary["focal_by_micro_event"]["transposed_insertion"] == 4

    # Window 1..100 must be a statistically significant overlay hotspot
    hot_wins = [w for w in res.overlay_hotspots if w.is_hotspot]
    assert len(hot_wins) == 1
    assert (hot_wins[0].window_start_order, hot_wins[0].window_end_order) == (1, 100)
    assert hot_wins[0].q_hotspot_bh < 1e-6

    # Fisher exact enrichment: Rapid_Tandem_Array strongly enriched in overlays_vs_backbone
    ov_enr = {
        r.category: r
        for r in res.functional_enrichment
        if r.contrast == "overlays_vs_backbone"
    }
    assert ov_enr["Rapid_Tandem_Array"].direction == "enriched"
    assert ov_enr["Rapid_Tandem_Array"].q_enriched_bh < 1e-10
    assert ov_enr["Housekeeping"].direction == "depleted"
    assert ov_enr["Housekeeping"].q_depleted_bh < 1e-10
    # Multi-category GO-style semicolon splitting worked
    assert "Core_Dev" in ov_enr and "Conserved_TF" in ov_enr

    # Also test caller-supplied regex category_rules mode (zero hardcoded names in core!)
    rule_path = tmp_path / "symbols.tsv"
    _write_tsv(rule_path, ["gene_id", "gene_symbol"], rule_annot_rows)
    res_rules = analyze_linkage_biology(
        run_dir,
        focal_genome="SpA",
        annotation_tsv=rule_path,
        category_rules=[("RapidArray", r"^RTA\d+"), ("ConservedDev", r"^CONSERVED_")],
        seed=5,
        config=LinkageBiologyConfig(n_mc_replicates=200),
    )
    ov_r = {
        r.category: r
        for r in res_rules.functional_enrichment
        if r.contrast == "overlays_vs_backbone"
    }
    assert ov_r["RapidArray"].direction == "enriched"
    assert ov_r["RapidArray"].q_enriched_bh < 1e-10


# ---------------------------------------------------------------------------
# 5. Pillar (d): Ohno's Law vs Translocations + Microchrom + Polyploid + Rule #8
# ---------------------------------------------------------------------------


def test_ohno_law_regimes_polyploid_retention_and_rule8_literal_labels(tmp_path: Path) -> None:
    run_dir = tmp_path / "run"
    genomes = ["Focal", "Comp1", "Comp2", "Comp3", "Poly"]
    tree_nwk = "((Focal,Comp1)C1,((Comp2,Comp3)C2,Poly)C3)Root;"

    # Literal chromosome labels testing Hard Rule #8:
    # - "01": Ohno's Law chromosome (6 atoms, intra-chromosomal inversions in Comp1/Comp2/Comp3, ZERO inter-chr translocations!)
    # - "1":  Distinct from "01"! Heavily translocated autosome split across 3 chromosomes in comparators
    # - "NA": Intact single-atom microchromosome conserved 1-to-1 across all comparators
    # - "A2" / "A3": Partner chromosomes for translocations from "1"
    atom_rows = []
    ohno_atoms = [f"S_OHNO_{i}" for i in range(1, 7)]
    auto_atoms = [f"S_AUTO_{i}" for i in range(1, 7)]
    partner_a2 = [f"S_PA2_{i}" for i in range(1, 4)]
    partner_a3 = [f"S_PA3_{i}" for i in range(1, 4)]

    def emit(g: str, ch: str, seq: list[tuple[str, str, int]], slot: str = "single", cstat: str = "single") -> None:
        pos = 1
        for idx, (aid, ori, nc) in enumerate(seq):
            # Include literal "01", "1", "NA" gene IDs on Focal to test Hard Rule #8!
            if g == "Focal" and ch == "01" and idx == 0:
                genes = ["01", "1", "NA"] + [f"g_{aid}_{k}" for k in range(4, nc + 1)]
            else:
                genes = [f"{g}_{ch}_{aid}_{k}" for k in range(1, nc + 1)]
            atom_rows.append(
                _atom_row(
                    aid, f"SI_{g}_{ch}_{aid}_{idx}", g, ch, pos, pos + nc - 1, nc, ori,
                    copy_status=cstat, copy_slot_id=slot, genes=genes,
                )
            )
            pos += nc + 2

    # Focal genome
    emit("Focal", "01", [(a, "+", 20) for a in ohno_atoms])
    emit("Focal", "1", [(a, "+", 20) for a in auto_atoms])
    emit("Focal", "NA", [("S_MICRO_NA", "+", 30)])
    emit("Focal", "A2", [(a, "+", 20) for a in partner_a2])
    emit("Focal", "A3", [(a, "+", 20) for a in partner_a3])

    # Comp1, Comp2, Comp3:
    # - "01" stays 100% on chromosome "01" (Ohno's Law!) but has intra-chromosomal inversions!
    # - "1" is split across 3 chromosomes ("1", "A2", "A3") -> high partner entropy & inter-chr switches!
    # - "NA" stays 100% intact on "NA"
    for g in ("Comp1", "Comp2", "Comp3"):
        # Inverted middle block [OHNO_4-, OHNO_3-, OHNO_2-] on same chromosome "01"
        emit(
            g,
            "01",
            [
                ("S_OHNO_1", "+", 20),
                ("S_OHNO_4", "-", 20),
                ("S_OHNO_3", "-", 20),
                ("S_OHNO_2", "-", 20),
                ("S_OHNO_5", "+", 20),
                ("S_OHNO_6", "+", 20),
            ],
        )
        # Split "1" evenly across "1", "A2", "A3"
        emit(g, "1", [("S_AUTO_1", "+", 20), ("S_AUTO_2", "+", 20)])
        emit(g, "A2", [("S_AUTO_3", "+", 20), ("S_AUTO_4", "+", 20)] + [(a, "+", 20) for a in partner_a2])
        emit(g, "A3", [("S_AUTO_5", "+", 20), ("S_AUTO_6", "+", 20)] + [(a, "+", 20) for a in partner_a3])
        emit(g, "NA", [("S_MICRO_NA", "+", 30)])

    # Poly genome: 2x copies for 12 atoms (SLOT_DOM retains 28 cols vs SLOT_FRAC 12 cols),
    # and 1x copy for 6 single-copy atoms (shorter, 10 cols) to test copy-slot dominance + MWU
    all_18_poly_atoms = ohno_atoms + auto_atoms + partner_a2 + partner_a3
    emit(
        "Poly",
        "P1_dom",
        [(a, "+", 28) for a in all_18_poly_atoms[:12]],
        slot="SLOT_DOM",
        cstat="ambiguous",
    )
    emit(
        "Poly",
        "P1_frac",
        [(a, "+", 12) for a in all_18_poly_atoms[:12]],
        slot="SLOT_FRAC",
        cstat="ambiguous",
    )
    emit(
        "Poly",
        "P2_single",
        [(a, "+", 10) for a in all_18_poly_atoms[12:]] + [("S_MICRO_NA", "+", 10)],
        slot="single",
        cstat="single",
    )

    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)

    res = analyze_linkage_biology(
        run_dir,
        tree_newick=tree_nwk,
        focal_genome="Focal",
        seed=42,
        config=LinkageBiologyConfig(n_mc_replicates=300),
    )

    # Hard Rule #8: literal "01", "1", "NA" kept completely distinct!
    reg_by_chr = {r.chromosome: r for r in res.chromosome_regimes}
    assert {"01", "1", "NA"} <= set(reg_by_chr)

    # Ohno's Law chromosome "01": near-zero inter-chr entropy/switch, positive intra-chr rearrangement!
    ohno = reg_by_chr["01"]
    assert ohno.inter_chr_partner_entropy == 0.0
    assert ohno.reciprocal_dominance == 1.0
    assert ohno.inter_chr_switch_rate == 0.0
    assert isinstance(ohno.intra_chr_rearrangement_rate, float) and ohno.intra_chr_rearrangement_rate > 0.2
    assert ohno.regime_class == "ohno_conserved_chromosome"

    # Rearrangement-active autosome "1"
    auto = reg_by_chr["1"]
    assert isinstance(auto.inter_chr_partner_entropy, float) and auto.inter_chr_partner_entropy > 1.0
    assert isinstance(auto.inter_chr_switch_rate, float) and auto.inter_chr_switch_rate > 0.2
    assert auto.regime_class == "rearrangement_active_chromosome"

    # Intact microchromosome "NA"
    micro = reg_by_chr["NA"]
    assert micro.n_atoms == 1
    assert micro.inter_chr_partner_entropy == 0.0
    assert micro.regime_class == "intact_stable_chromosome"

    # Polyploid retention asymmetry & copy-slot dominance on "Poly"
    poly_by_g = {r.genome: r for r in res.polyploid_retention}
    poly = poly_by_g["Poly"]
    assert poly.n_multi_copy_families == 12
    assert poly.multi_copy_family_fraction > 0.5
    assert poly.copy_slot_dominance_status == "tested"
    assert poly.dominant_copy_slot == "SLOT_DOM"
    assert isinstance(poly.copy_slot_dominance_p, float) and poly.copy_slot_dominance_p < 0.001
    assert isinstance(poly.mean_homeolog_asymmetry, float) and poly.mean_homeolog_asymmetry > 0.3


# ---------------------------------------------------------------------------
# 6. Hard Rules #3 (Determinism) & #4 (unknown on missing optional inputs)
# ---------------------------------------------------------------------------


def test_determinism_and_missing_optional_inputs_unknown(tmp_path: Path) -> None:
    run_dir = tmp_path / "minimal_run"
    atom_rows = []
    for g in ("G1", "G2", "G3"):
        atom_rows.append(_atom_row("S_A", f"SI_{g}_A", g, "01", 1, 12, 12, "+"))
        atom_rows.append(_atom_row("S_B", f"SI_{g}_B", g, "01", 14, 30, 17, "+"))
        atom_rows.append(_atom_row("S_C", f"SI_{g}_C", g, "NA", 1, 10, 10, "-"))
    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)

    out1 = tmp_path / "out1"
    out2 = tmp_path / "out2"
    r1 = analyze_linkage_biology(run_dir, seed=99, outdir=out1, config=LinkageBiologyConfig(n_mc_replicates=400))
    r2 = analyze_linkage_biology(run_dir, seed=99, outdir=out2, config=LinkageBiologyConfig(n_mc_replicates=400))

    # Hard Rule #4: all missing optional inputs stay explicitly "unknown"
    assert r1.tree_source == "unknown"
    assert r1.bed_status == "unknown"
    assert r1.annotation_status == "unknown"
    assert r1.overlay_status == "unknown"
    assert r1.hierarchical_status == "unknown"
    assert all(rec.phylo_diversity == "unknown" for rec in r1.atom_conservation)
    assert all(rec.focal_span_mb == "unknown" for rec in r1.atom_conservation)
    assert all(rec.n_parsimony_transitions == "unknown" for rec in r1.breakpoint_reuse)
    assert all(rec.reuse_class == "unknown" for rec in r1.breakpoint_reuse)
    assert all(rec.n_observed_refined_genomes == "unknown" for rec in r1.breakpoint_reuse)
    assert all(rec.n_projected_refined_genomes == "unknown" for rec in r1.breakpoint_reuse)
    assert all(rec.n_observed_independent_clades == "unknown" for rec in r1.breakpoint_reuse)
    # Non-terminal focal extremities must emit "unknown" (not "not_in_refined_boundaries") when refined_boundaries.tsv is missing
    non_term_focal = [
        rec for rec in r1.breakpoint_reuse
        if rec.focal_chromosome != "unknown" and rec.focal_refined_status != "terminal"
    ]
    assert non_term_focal
    assert all(rec.focal_refined_status == "unknown" for rec in non_term_focal)
    assert all(rec.deepest_intact_node == "unknown" for rec in r1.boundary_stratigraphy)
    assert all(rec.span_mb == "unknown" for rec in r1.chromosome_regimes)

    # Hard Rule #3: 100% byte-identical outputs across independent seeded runs
    files1 = sorted(p.name for p in out1.iterdir())
    files2 = sorted(p.name for p in out2.iterdir())
    assert files1 == files2
    assert "linkage_biology_summary.json" in files1
    for fname in files1:
        assert (out1 / fname).read_bytes() == (out2 / fname).read_bytes(), f"byte mismatch in {fname}"

    # Verify literal "01" and "NA" survived TSV export verbatim
    chr_text = (out1 / "chromosome_regimes.tsv").read_text(encoding="utf-8")
    assert "\t01\t" in chr_text
    assert "\tNA\t" in chr_text
    assert r1.to_summary_dict() == r2.to_summary_dict()


# ---------------------------------------------------------------------------
# 7. Real run_multigenome Integration (incl. gzip) + Benchmark Script Guard
# ---------------------------------------------------------------------------


def test_real_run_multigenome_hook_and_gzip_roundtrip(tmp_path: Path) -> None:
    from pancake.multigenome.model import Anchor, Gene, Panel, RawBlock
    from pancake.multigenome.pipeline import run_multigenome

    # Build a clean 4-genome panel with 2 chromosomes of 24 genes each;
    # SpB has an RCT swapping the second halves of chr1 and chr2.
    arms = {
        "A": [f"a{i:02d}" for i in range(1, 13)],
        "B": [f"b{i:02d}" for i in range(1, 13)],
        "C": [f"c{i:02d}" for i in range(1, 13)],
        "D": [f"d{i:02d}" for i in range(1, 13)],
    }
    layouts = {
        "Out": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
        "SpA": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
        "SpB": {"chr1": arms["A"] + arms["D"], "chr2": arms["C"] + arms["B"]},
        "SpC": {"chr1": arms["A"] + arms["B"], "chr2": arms["C"] + arms["D"]},
    }
    genes_list: list[Gene] = []
    chr_of: dict[tuple[str, str], str] = {}
    for g, chrs in layouts.items():
        for ch, gids in chrs.items():
            for order, base in enumerate(gids, start=1):
                genes_list.append(Gene(g, f"{g}_{base}", ch, order))
                chr_of[(g, base)] = ch
    panel = Panel(genes_list)

    genomes = sorted(layouts)
    pairs = list(itertools.combinations(genomes, 2))
    blocks: list[RawBlock] = []
    for g1, g2 in pairs:
        for arm_name, base_list in arms.items():
            anchors = [
                Anchor((g1, f"{g1}_{b}"), (g2, f"{g2}_{b}")) for b in base_list
            ]
            blocks.append(
                RawBlock(
                    block_id=f"blk_{g1}_{g2}_{arm_name}",
                    genome1=g1,
                    genome2=g2,
                    chromosome1=chr_of[(g1, base_list[0])],
                    chromosome2=chr_of[(g2, base_list[0])],
                    direction="plus",
                    anchors=anchors,
                )
            )

    tree_nwk = "(Out,(SpA,(SpB,SpC)BC)In)Root;"
    mg_dir = tmp_path / "mg_gz"
    mg_res = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=6,
        min_segment_columns=6,
        cut_rule="backbone",
        block_filter="density",
        min_block_density=0.5,
        tree_newick=tree_nwk,
        outdir=mg_dir,
        gzip_outputs=True,
    )
    out_bio = tmp_path / "bio_out"
    bio = mg_res.analyze_linkage_biology(
        mg_dir,
        focal_genome="SpA",
        seed=11,
        config=LinkageBiologyConfig(n_mc_replicates=200),
        outdir=out_bio,
    )
    assert bio.tree_source == "explicit_newick"
    assert bio.hierarchical_status == "loaded"
    assert bio.overlay_status == "loaded"
    assert len(bio.atom_conservation) == 4
    assert len(bio.boundary_stratigraphy) == 2
    assert (out_bio / "linkage_biology_summary.json").is_file()


def test_benchmark_eval_script_portability_and_missing_root_error(tmp_path: Path) -> None:
    import subprocess
    import sys

    repo_root = Path(__file__).resolve().parents[2]
    script = repo_root / "benchmarks" / "scripts" / "linkage_biology_eval.py"
    text = script.read_text(encoding="utf-8")
    for forbidden in ("/home/", "/Users/", "/run/media/", "/mnt/", "/media/"):
        assert forbidden not in text, f"Forbidden hardcoded path {forbidden!r} in {script}"

    missing = tmp_path / "no_such_bench_root"
    proc = subprocess.run(
        [sys.executable, str(script), "--data-root", str(missing)],
        cwd=repo_root,
        capture_output=True,
        text=True,
    )
    assert proc.returncode != 0
    assert "PANCAKE_DATA_ROOT" in (proc.stdout + proc.stderr)


def test_root_split_ambiguous_and_observed_clade_count_edge_cases(tmp_path: Path) -> None:
    """Regressions for Hard Rule #4 (missing refined_boundaries) & Hard Rule #7 (root split)."""
    from pancake.multigenome.linkage_biology import _count_observed_independent_clades

    genomes = ["Out", "A1", "A2", "B1", "B2"]
    tree_nwk = "(Out,((A1,A2)CladeA,(B1,B2)CladeB)Ingroup)Root;"
    stree = SpeciesTree.from_newick(tree_nwk, genomes)
    carriers = set(genomes)

    # Item 3: observed independent clades exact gain counting
    assert _count_observed_independent_clades(stree, carriers, set()) == 0
    assert _count_observed_independent_clades(stree, carriers, carriers) == 1
    assert _count_observed_independent_clades(stree, carriers, {"Out", "A1", "A2", "B1"}) == 1
    assert _count_observed_independent_clades(stree, carriers, {"A1", "A2"}) == 1
    assert _count_observed_independent_clades(stree, carriers, {"A1", "A2", "B1"}) == 2

    # Item 2: unpolarized outgroup-vs-ingroup root split stays "root_split_ambiguous"
    run_dir = tmp_path / "root_split_run"
    atom_rows = []
    rb_rows = []
    for g in genomes:
        partner = "S_OUT_P" if g == "Out" else "S_IN_P"
        iid1 = f"SI_{g}_ROOT_1"
        iid2 = f"SI_{g}_ROOT_2"
        atom_rows.append(_atom_row("S_ROOT", iid1, g, "chr1", 1, 10, 10, "+"))
        atom_rows.append(_atom_row(partner, iid2, g, "chr1", 12, 21, 10, "+"))
        # Universal observed boundary across ALL carriers -> must yield n_observed_independent_clades == 1
        rb_rows.append([
            g, "chr1", "S_ROOT", partner, iid1, iid2, "observed",
            "gene_order", 10, 12, 1, 10, 12, 1, 1, 0, 0, 1, "unchanged", "[]",
        ])

    _write_tsv(run_dir / "atoms.tsv", ATOMS_HEADER, atom_rows)

    # First run WITHOUT refined_boundaries.tsv (with tree present) -> Hard Rule #4 unknown
    res_no_rb = analyze_linkage_biology(
        run_dir,
        tree_newick=tree_nwk,
        focal_genome="A1",
        seed=3,
        config=LinkageBiologyConfig(n_mc_replicates=100),
    )
    by_ext_no_rb = {r.extremity_id: r for r in res_no_rb.breakpoint_reuse}
    root_no_rb = by_ext_no_rb["S_ROOT:t"]
    assert root_no_rb.n_parsimony_transitions == 1
    assert root_no_rb.root_state_ambiguity == "ambiguous"
    assert root_no_rb.reuse_class == "root_split_ambiguous"
    assert root_no_rb.n_observed_refined_genomes == "unknown"
    assert root_no_rb.n_projected_refined_genomes == "unknown"
    assert root_no_rb.n_observed_independent_clades == "unknown"
    assert root_no_rb.focal_refined_status == "unknown"

    # Now add refined_boundaries.tsv with all 5 carriers "observed"
    _write_tsv(
        run_dir / "refined_boundaries.tsv",
        [
            "genome", "chromosome", "left_atom_id", "right_atom_id",
            "left_instance_id", "right_instance_id", "boundary_status",
            "coordinate_system", "raw_left_order", "raw_right_order", "raw_width",
            "refined_left_order", "refined_right_order", "refined_width",
            "n_region_genes", "n_assigned_left", "n_assigned_right",
            "n_ambiguous", "refinement_status", "supporting_blocks",
        ],
        rb_rows,
    )
    res_with_rb = analyze_linkage_biology(
        run_dir,
        tree_newick=tree_nwk,
        focal_genome="A1",
        seed=3,
        config=LinkageBiologyConfig(n_mc_replicates=100),
    )
    by_ext_rb = {r.extremity_id: r for r in res_with_rb.breakpoint_reuse}
    root_rb = by_ext_rb["S_ROOT:t"]
    assert root_rb.reuse_class == "root_split_ambiguous"
    assert root_rb.n_observed_refined_genomes == 5
    assert root_rb.n_projected_refined_genomes == 0
    assert root_rb.n_observed_independent_clades == 1
    assert root_rb.focal_refined_status == "observed"


