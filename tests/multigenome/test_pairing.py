#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Unit tests for sparse and full pairwise-comparison planning."""

from __future__ import annotations

from pathlib import Path

import pytest

from pancake.multigenome.pairing import (
    GenomeSummary,
    plan_pairs,
    plan_tree_free_stage2,
    read_pair_plan,
    read_pairs_tsv,
    summarize_bed,
    validate_pair_graph,
    write_pair_plan,
)


def _make_summary(
    label: str,
    *,
    is_scaffold: bool = False,
    n_seqs: int | None = None,
    n_genes: int = 20_000,
    top40: float | None = None,
    copies: int = 1,
) -> GenomeSummary:
    seqs = (500 if is_scaffold else 22) if n_seqs is None else n_seqs
    t40 = (0.35 if is_scaffold else 0.995) if top40 is None else top40
    return GenomeSummary(
        label=label,
        n_seqs=seqs,
        n_genes=n_genes,
        top40_gene_frac=t40,
        gene_n50=100 if is_scaffold else 1_000,
        is_scaffold=is_scaffold,
        copies=copies,
    )


def _mammal_shaped_fixture() -> tuple[dict[str, GenomeSummary], str]:
    """34-genome mammal-shaped panel (3 stem outgroups incl. 1 scaffold + 7 ingroup scaffolds)."""
    tree = (
        "((Gga,Asi_scaff),(Oan,((Mdo,Sha,Koa_scaff),"
        "(((Laf,Dno,Ete_scaff),((Hsa,Ptr,Mmu,Cja,Tta_scaff),(Mmu2,Rno,Cpo,Ocu_scaff,Spe_scaff))),"
        "((Bta,Oar,Ssc,Eca,Vpa_scaff),(Clf,Fca,Mfu_scaff,Sar,Eeu,Mlu,Pva,Cba,Ttr,Bmu))))));"
    )
    labels = [
        "Gga", "Asi_scaff", "Oan", "Mdo", "Sha", "Koa_scaff",
        "Laf", "Dno", "Ete_scaff", "Hsa", "Ptr", "Mmu", "Cja", "Tta_scaff",
        "Mmu2", "Rno", "Cpo", "Ocu_scaff", "Spe_scaff",
        "Bta", "Oar", "Ssc", "Eca", "Vpa_scaff",
        "Clf", "Fca", "Mfu_scaff", "Sar", "Eeu", "Mlu", "Pva", "Cba", "Ttr", "Bmu",
    ]
    summaries = {}
    for idx, lab in enumerate(labels):
        scaff = lab.endswith("_scaff")
        summaries[lab] = _make_summary(
            lab,
            is_scaffold=scaff,
            n_seqs=(400 + idx if scaff else 18 + (idx % 12)),
            n_genes=21_000 - idx * 50,
            top40=(0.30 if scaff else 0.999 - idx * 0.0005),
        )
    return summaries, tree


def _eutherian_shaped_fixture() -> tuple[dict[str, GenomeSummary], str]:
    """21-genome eutherian-shaped panel (2 stem outgroups + 2 scaffolds)."""
    tree = (
        "(Gga,(Mdo,((Laf,Dno_scaff),(((Hsa,Ptr,Mmu,Cja,Ggo),(Mmu2,Rno,Ocu)),"
        "((Bta,Oar,Ssc,Eca,Cap_scaff),(Clf,Fca,Mfu,Pva))))));"
    )
    labels = [
        "Gga", "Mdo", "Laf", "Dno_scaff",
        "Hsa", "Ptr", "Mmu", "Cja", "Ggo",
        "Mmu2", "Rno", "Ocu",
        "Bta", "Oar", "Ssc", "Eca", "Cap_scaff",
        "Clf", "Fca", "Mfu", "Pva",
    ]
    summaries = {
        lab: _make_summary(
            lab,
            is_scaffold=lab.endswith("_scaff"),
            n_seqs=(300 if lab.endswith("_scaff") else 20 + i % 8),
            n_genes=20_000 - i * 30,
        )
        for i, lab in enumerate(labels)
    }
    return summaries, tree


def _avian_shaped_fixture() -> tuple[dict[str, GenomeSummary], str]:
    """20-genome avian-shaped panel (5 nested stem outgroups + 8 scaffolds)."""
    tree = (
        "(Mdo,(Aca,(Cpi,(Asi_scaff,(Str_scaff,"
        "(((Gga,Mga,Cja_scaff),(Apl,Ccy_scaff)),"
        "((Tgu,Fpe_scaff,Mvi_scaff,Cbr_scaff,Pma),(Cliv,Mun,Fch_scaff,Hle,Nno))))))));"
    )
    labels = [
        "Mdo", "Aca", "Cpi", "Asi_scaff", "Str_scaff",
        "Gga", "Mga", "Cja_scaff", "Apl", "Ccy_scaff",
        "Tgu", "Fpe_scaff", "Mvi_scaff", "Cbr_scaff", "Pma",
        "Cliv", "Mun", "Fch_scaff", "Hle", "Nno",
    ]
    summaries = {
        lab: _make_summary(
            lab,
            is_scaffold=lab.endswith("_scaff"),
            n_seqs=(600 if lab.endswith("_scaff") else 28 + i % 6),
            n_genes=17_000 - i * 25,
        )
        for i, lab in enumerate(labels)
    }
    return summaries, tree


def _write_synthetic_coll(
    path: Path,
    hub_genes: list[str],
    other_prefix: str,
    *,
    hub_first: bool = True,
    block_size: int = 20,
) -> None:
    lines: list[str] = ["## Alignment synthetic"]
    blk_idx = 0
    for start in range(0, len(hub_genes), block_size):
        chunk = hub_genes[start : start + block_size]
        if len(chunk) < 2:
            continue
        lines.append(
            f"# Alignment {blk_idx}: score=500.0 e_value=1e-20 N={len(chunk)} chr1&chr1 plus"
        )
        for offset, hgene in enumerate(chunk, start=1):
            loc = start + offset
            ogene = f"{other_prefix}_g{loc}"
            if hub_first:
                lines.append(f"{hgene}\t{loc}\t{ogene}\t{offset}\t1")
            else:
                lines.append(f"{ogene}\t{offset}\t{hgene}\t{loc}\t1")
        blk_idx += 1
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def test_full_and_no_scaff_noself_preserve_wgd_self_pairs() -> None:
    summaries = {
        "Oryza": _make_summary("Oryza", copies=1),
        "Sorghum": _make_summary("Sorghum", copies=1),
        "Zea": _make_summary("Zea", copies=2),  # WGD genome
        "ScaffA": _make_summary("ScaffA", is_scaffold=True, copies=1),
        "ScaffB": _make_summary("ScaffB", is_scaffold=True, copies=2),  # WGD scaffold
    }

    full_plan = plan_pairs(summaries, strategy="full")
    assert full_plan.strategy == "full"
    assert len(full_plan.pairs) == 5 * 6 // 2
    assert ("Oryza", "Oryza") in full_plan.pairs
    assert ("ScaffA", "ScaffB") in full_plan.pairs

    pruned_full = plan_pairs(
        summaries,
        strategy="full",
        drop_diploid_self=True,
        drop_scaffold_x_scaffold=True,
    )
    no_scaff = plan_pairs(summaries, strategy="no_scaff_noself")
    assert pruned_full.pairs == no_scaff.pairs
    # Diploid self-pairs dropped
    assert ("Oryza", "Oryza") not in no_scaff.pairs
    assert ("Sorghum", "Sorghum") not in no_scaff.pairs
    assert ("ScaffA", "ScaffA") not in no_scaff.pairs
    # Polyploid/WGD self-pairs preserved!
    assert ("Zea", "Zea") in no_scaff.pairs
    assert ("ScaffB", "ScaffB") in no_scaff.pairs
    # Scaffold x scaffold dropped, chr x scaffold kept
    assert ("ScaffA", "ScaffB") not in no_scaff.pairs
    assert ("Oryza", "ScaffA") in no_scaff.pairs
    assert no_scaff.audit.is_connected is True
    assert no_scaff.audit.n_scaff_scaff_pairs == 0


@pytest.mark.parametrize(
    "fixture_fn",
    [_mammal_shaped_fixture, _eutherian_shaped_fixture, _avian_shaped_fixture],
)
def test_clade_hub_diameter_spanning_and_scaffold_isolation(fixture_fn) -> None:
    summaries, tree = fixture_fn()

    # With universal anchor H0: diameter <= 2
    plan_h0 = plan_pairs(summaries, strategy="clade_hub", tree_newick=tree)
    assert plan_h0.strategy == "clade_hub"
    assert plan_h0.audit.is_connected is True
    assert plan_h0.audit.diameter <= 2
    assert plan_h0.audit.n_scaff_scaff_pairs == 0
    assert plan_h0.audit.spanning_coverage_status == "ok"
    assert not plan_h0.audit.warnings
    assert plan_h0.audit.pct_pairs_saved >= 60.0
    for og, cov in plan_h0.audit.stem_outgroup_coverage.items():
        assert cov["recovery_viable"] is True, f"stem outgroup {og} failed spanning: {cov}"

    # Without universal anchor H0: diameter <= 3 and still spanning-viable
    plan_no_h0 = plan_pairs(
        summaries,
        strategy="clade_hub",
        tree_newick=tree,
        include_universal_anchor=False,
    )
    assert plan_no_h0.audit.is_connected is True
    assert plan_no_h0.audit.diameter <= 3
    assert plan_no_h0.audit.n_scaff_scaff_pairs == 0
    assert plan_no_h0.audit.spanning_coverage_status == "ok"


def test_clade_hub_requires_tree_and_is_deterministic() -> None:
    summaries, tree = _eutherian_shaped_fixture()
    with pytest.raises(ValueError, match="requires tree_newick"):
        plan_pairs(summaries, strategy="clade_hub")

    reversed_summaries = dict(reversed(list(summaries.items())))
    plan_a = plan_pairs(summaries, strategy="clade_hub", tree_newick=tree)
    plan_b = plan_pairs(reversed_summaries, strategy="clade_hub", tree_newick=tree)
    assert plan_a.pairs == plan_b.pairs
    assert plan_a.metadata == plan_b.metadata
    assert plan_a.audit == plan_b.audit


def test_tree_free_hub_knn_two_stage_jaccard_and_landmarks(tmp_path: Path) -> None:
    # 14 genomes across 3 synthetic clades + 1 divergent outgroup + 2 scaffolds
    summaries = {
        "H0_ref": _make_summary("H0_ref", n_seqs=18, n_genes=22_000, top40=0.999),
        "CladeA_1": _make_summary("CladeA_1", n_seqs=20, n_genes=20_000),
        "CladeA_2": _make_summary("CladeA_2", n_seqs=21, n_genes=20_000),
        "CladeA_3": _make_summary("CladeA_3", n_seqs=22, n_genes=20_000),
        "CladeB_1": _make_summary("CladeB_1", n_seqs=20, n_genes=20_000),
        "CladeB_2": _make_summary("CladeB_2", n_seqs=21, n_genes=20_000),
        "CladeB_3": _make_summary("CladeB_3", n_seqs=22, n_genes=20_000),
        "CladeC_1": _make_summary("CladeC_1", n_seqs=20, n_genes=20_000, copies=2),
        "CladeC_2": _make_summary("CladeC_2", n_seqs=21, n_genes=20_000),
        "CladeC_3": _make_summary("CladeC_3", n_seqs=22, n_genes=20_000),
        "Outgroup_1": _make_summary("Outgroup_1", n_seqs=24, n_genes=19_000),
        "Outgroup_2": _make_summary("Outgroup_2", n_seqs=25, n_genes=19_000),
        "Scaff_A": _make_summary("Scaff_A", is_scaffold=True),
        "Scaff_B": _make_summary("Scaff_B", is_scaffold=True),
    }

    # Stage 1: 1-hub screen (N-1 star pairs + polyploid self-pair for CladeC_1)
    s1 = plan_pairs(summaries, strategy="tree_free_hub_knn")
    assert s1.stage == "stage1_hub_screen"
    assert s1.metadata["h0"] == "H0_ref"
    assert s1.audit.n_offdiag_pairs == len(summaries) - 1
    assert ("CladeC_1", "CladeC_1") in s1.pairs
    assert s1.audit.is_connected is True
    assert s1.audit.diameter == 2

    # Synthesize Stage-1 .coll files with distinct clade-specific hub gene blocks
    all_h0 = [f"h0_g{i}" for i in range(1, 241)]
    clade_genes = {
        "CladeA_1": all_h0[0:100],
        "CladeA_2": all_h0[0:100],
        "CladeA_3": all_h0[5:100],
        "CladeB_1": all_h0[60:160],
        "CladeB_2": all_h0[60:160],
        "CladeB_3": all_h0[65:160],
        "CladeC_1": all_h0[120:220],
        "CladeC_2": all_h0[120:220],
        "CladeC_3": all_h0[125:220],
        "Outgroup_1": all_h0[200:240],  # distinct + short blocks
        "Outgroup_2": all_h0[210:240],
        "Scaff_A": all_h0[0:80],
        "Scaff_B": all_h0[120:200],
    }
    for g, genes in clade_genes.items():
        a, b = sorted(("H0_ref", g))
        _write_synthetic_coll(
            tmp_path / f"{a}__{b}.coll",
            genes,
            g,
            hub_first=(a == "H0_ref"),
            block_size=10 if g.startswith("Outgroup") else 25,
        )

    s2 = plan_tree_free_stage2(
        summaries,
        tmp_path,
        stage1_plan=s1,
        k=3,
        n_landmarks=6,
    )
    assert s2.stage == "complete"
    assert s2.strategy == "tree_free_hub_knn"
    assert s2.audit.is_connected is True
    assert s2.audit.diameter <= 2
    assert s2.audit.n_scaff_scaff_pairs == 0
    assert ("CladeC_1", "CladeC_1") in s2.pairs
    # Farthest-point landmarks must auto-discover divergent outgroup(s) and distinct clades
    landmarks = set(s2.metadata["landmarks"])
    assert "H0_ref" in landmarks
    assert ("Outgroup_1" in landmarks) or ("Outgroup_2" in landmarks)
    # Stage-1 pairs are a strict subset of Stage-2 pairs
    assert set(s1.pairs) < set(s2.pairs)
    assert len(s2.metadata["stage2_new_pairs"]) == len(s2.pairs) - len(s1.pairs)

    # Determinism check
    s2_repeat = plan_tree_free_stage2(
        dict(reversed(list(summaries.items()))),
        tmp_path,
        h0="H0_ref",
        k=3,
        n_landmarks=6,
    )
    assert s2.pairs == s2_repeat.pairs
    assert s2.metadata["landmarks"] == s2_repeat.metadata["landmarks"]


def test_auto_strategy_selection() -> None:
    # N <= 12 -> no_scaff_noself
    small = {f"G{i:02d}": _make_summary(f"G{i:02d}") for i in range(10)}
    p_small = plan_pairs(small, strategy="auto")
    assert p_small.strategy == "no_scaff_noself"
    assert p_small.requested_strategy == "auto"

    # N > 12 with tree -> clade_hub
    summaries, tree = _eutherian_shaped_fixture()
    p_tree = plan_pairs(summaries, strategy="auto", tree_newick=tree)
    assert p_tree.strategy == "clade_hub"

    # N > 12 without tree -> tree_free_hub_knn stage 1
    p_notree = plan_pairs(summaries, strategy="auto")
    assert p_notree.strategy == "tree_free_hub_knn"
    assert p_notree.stage == "stage1_hub_screen"
    assert p_notree.audit.spanning_coverage_status == "unknown"


def test_validate_pair_graph_detects_disconnected_and_underspanned_outgroups() -> None:
    summaries, tree = _eutherian_shaped_fixture()
    labels = sorted(summaries)

    # Disconnected graph
    disc_pairs = [("Hsa", "Ptr"), ("Bta", "Oar")]
    disc_audit = validate_pair_graph(labels, disc_pairs, summaries=summaries, tree_newick=tree)
    assert disc_audit.is_connected is False
    assert disc_audit.is_valid is False
    assert disc_audit.diameter == -1
    assert any("disconnected_pair_graph" in w for w in disc_audit.warnings)

    # Connected graph where stem outgroup Gga only links to 1 clade (Hsa) -> spanning warning!
    star_hsa = [("Hsa", g) for g in labels if g != "Hsa"]
    under_audit = validate_pair_graph(labels, star_hsa, summaries=summaries, tree_newick=tree)
    assert under_audit.is_connected is True
    assert under_audit.spanning_coverage_status == "warning"
    assert under_audit.stem_outgroup_coverage["Gga"]["clades_covered"] == 1
    assert under_audit.stem_outgroup_coverage["Gga"]["recovery_viable"] is False
    assert any(
        "spanning_coverage_warning" in w and "Gga" in w for w in under_audit.warnings
    )

    # Absent tree -> spanning_coverage_status == "unknown" (Rule #4)
    no_tree_audit = validate_pair_graph(labels, star_hsa, summaries=summaries)
    assert no_tree_audit.spanning_coverage_status == "unknown"


def test_literal_text_genome_labels_and_serialization(tmp_path: Path) -> None:
    # Rule #8: numeric and sentinel labels ("01", "1", "NA", "null") stay literal strings!
    bed_dir = tmp_path / "beds"
    bed_dir.mkdir()
    tricky_labels = ["01", "1", "NA", "null"]
    summaries: dict[str, GenomeSummary] = {}
    for lab in tricky_labels:
        bed_p = bed_dir / f"{lab}.bed"
        rows = ["chr\tgene_id\tstart\tend\tstrand\torder"]
        for order in range(1, 21):
            rows.append(f"01\t{lab}_{order}\t{order * 100}\t{order * 100 + 50}\t+\t{order}")
        bed_p.write_text("\n".join(rows) + "\n", encoding="utf-8")
        summaries[lab] = summarize_bed(lab, bed_p, copies=(2 if lab == "NA" else 1))

    plan = plan_pairs(summaries, strategy="no_scaff_noself")
    assert plan.genomes == ("01", "1", "NA", "null")
    assert ("NA", "NA") in plan.pairs
    assert ("01", "1") in plan.pairs

    # Round-trip JSON
    json_path = write_pair_plan(plan, tmp_path / "plan.json")
    loaded_json = read_pair_plan(json_path)
    assert loaded_json.genomes == plan.genomes
    assert loaded_json.pairs == plan.pairs
    assert loaded_json.strategy == plan.strategy
    assert loaded_json.summaries["NA"].copies == 2

    # Round-trip TSV
    tsv_path = write_pair_plan(plan, tmp_path / "plan.tsv")
    loaded_tsv = read_pair_plan(tsv_path)
    assert loaded_tsv.genomes == plan.genomes
    assert loaded_tsv.pairs == plan.pairs
    assert loaded_tsv.strategy == plan.strategy
    assert read_pairs_tsv(tsv_path) == plan.pairs


def test_sparse_polyploid_average_linkage_declared_edge_normalization() -> None:
    """Verify #87 sparse K_N fix in ColumnModel._average_linkage for polyploid graphs."""
    from pancake.multigenome.model import Anchor, Gene, Panel, RawBlock
    from pancake.multigenome.profile import ColumnModel

    # 8-genome sparse graph: polyploid P (2 copies: p1, p2) plus 7 diploids D0..D6.
    # Left component holds {D0, D1, D2, D3, P:p1}; right holds {D4, D5, D6, P:p2}.
    # Only 2 cross-component pairs are declared in the sparse graph: (D0, D4) and (P, P).
    # Without declared_pairs, possible = 5 * 4 = 20 -> rel_avg = 2/20 = 0.10 < 0.15 (falsely rejected!).
    # With declared_pairs, only the 2 declared cross-pairs count -> rel_avg = 2/2 = 1.0 (accepted!).
    genes: list[Gene] = []
    for g in [f"D{i}" for i in range(7)]:
        for pos in range(1, 13):
            genes.append(Gene(g, f"{g}_{pos}", "c1", pos))
    for pos in range(1, 13):
        genes.append(Gene("P", f"P_a_{pos}", "c1", pos))
        genes.append(Gene("P", f"P_b_{pos}", "c2", pos))
    panel = Panel(genes)

    def _blk(
        bid: str, g1: str, c1: str, pref1: str, g2: str, c2: str, pref2: str, n_anc: int
    ) -> RawBlock:
        return RawBlock(
            block_id=bid,
            genome1=g1,
            genome2=g2,
            chromosome1=c1,
            chromosome2=c2,
            direction="plus",
            anchors=[
                Anchor((g1, f"{pref1}_{i}"), (g2, f"{pref2}_{i}"))
                for i in range(1, n_anc + 1)
            ],
        )

    blocks = [
        # Left cluster star around D0 (12 anchors -> higher weight, merges first!)
        _blk("b_d0_d1", "D0", "c1", "D0", "D1", "c1", "D1", 12),
        _blk("b_d0_d2", "D0", "c1", "D0", "D2", "c1", "D2", 12),
        _blk("b_d0_d3", "D0", "c1", "D0", "D3", "c1", "D3", 12),
        _blk("b_d0_pa", "D0", "c1", "D0", "P", "c1", "P_a", 12),
        # Right cluster star around D4 (12 anchors -> higher weight, merges first!)
        _blk("b_d4_d5", "D4", "c1", "D4", "D5", "c1", "D5", 12),
        _blk("b_d4_d6", "D4", "c1", "D4", "D6", "c1", "D6", 12),
        _blk("b_d4_pb", "D4", "c1", "D4", "P", "c2", "P_b", 12),
        # Two declared cross-cluster bridges (8 anchors -> evaluated after clusters form!)
        _blk("b_d0_d4", "D0", "c1", "D0", "D4", "c1", "D4", 8),
        _blk("b_p_self", "P", "c1", "P_a", "P", "c2", "P_b", 8),
    ]
    declared = sorted({b.pair for b in blocks})

    model_kn = ColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=("P",),
        merge_rule="weighted",
        merge_fraction=0.15,
        use_ks=False,
        declared_pairs=None,
    )
    model_sparse = ColumnModel(
        blocks,
        panel,
        allow_copies=True,
        copy_genomes=("P",),
        merge_rule="weighted",
        merge_fraction=0.15,
        use_ks=False,
        declared_pairs=declared,
    )

    # Under naive K_N normalization, P_a_1 and P_b_1 are split into separate columns (weak_average_weight)
    assert model_kn.gene_column[("P", "P_a_1")] != model_kn.gene_column[("P", "P_b_1")]
    # Under declared-edge normalization, P_a_1 and P_b_1 merge cleanly into one WGD column!
    assert model_sparse.gene_column[("P", "P_a_1")] == model_sparse.gene_column[("P", "P_b_1")]
    assert model_sparse.gene_column[("D0", "D0_1")] == model_sparse.gene_column[("D4", "D4_1")]


def test_run_multigenome_sparse_mode_connectivity_and_audit(tmp_path: Path) -> None:
    import json

    from pancake.multigenome.model import Anchor, Gene, Panel, RawBlock
    from pancake.multigenome.pipeline import run_multigenome

    # 5-genome tree with stem outgroup OG and 2 ingroup clades: (OG,((A1,A2),(B1,B2)));
    tree = "(OG,((A1,A2),(B1,B2)));"
    genomes = ["A1", "A2", "B1", "B2", "OG"]
    genes = [
        Gene(g, f"{g}_{i}", "c1", i)
        for g in genomes
        for i in range(1, 13)
    ]
    panel = Panel(genes)

    def _blk(g1: str, g2: str) -> RawBlock:
        return RawBlock(
            block_id=f"{g1}__{g2}_0",
            genome1=g1,
            genome2=g2,
            chromosome1="c1",
            chromosome2="c1",
            direction="plus",
            anchors=[Anchor((g1, f"{g1}_{i}"), (g2, f"{g2}_{i}")) for i in range(1, 13)],
        )

    # Disconnected sparse graph must fail loudly
    with pytest.raises(ValueError, match="single connected component"):
        run_multigenome(
            panel,
            [_blk("A1", "A2"), _blk("B1", "B2")],
            [("A1", "A2"), ("B1", "B2")],
            pair_strategy="sparse",
            tree_newick=tree,
        )

    # Connected sparse graph where OG only connects to A1 (1/2 clades) -> succeeds with spanning warning!
    sparse_pairs = [("A1", "A2"), ("A1", "B1"), ("B1", "B2"), ("A1", "OG")]
    res = run_multigenome(
        panel,
        [_blk(a, b) for a, b in sparse_pairs],
        sparse_pairs,
        pair_strategy="sparse",
        tree_newick=tree,
        min_block_anchors=8,
        min_segment_columns=4,
        max_rounds=0,
        outdir=tmp_path / "mg_sparse",
    )
    assert res.parameters["pair_strategy"] == "sparse"
    assert res.pair_graph_audit is not None
    assert res.pair_graph_audit["is_connected"] is True
    assert res.pair_graph_audit["spanning_coverage_status"] == "warning"
    assert any("spanning_coverage_warning" in w for w in res.pair_graph_audit["warnings"])

    manifest = json.loads((tmp_path / "mg_sparse" / "run_manifest.json").read_text(encoding="utf-8"))
    assert manifest["strategy"] == "sparse"
    assert manifest["pair_graph_audit"]["n_pairs"] == 4


def test_cli_pairs_plan_and_audit(tmp_path: Path) -> None:
    from pancake.cli import main as cli_main

    bed_dir = tmp_path / "beds"
    bed_dir.mkdir()
    for lab in ("A", "B", "C", "D"):
        rows = ["chr\tgene_id\tstart\tend\tstrand\torder"]
        for i in range(1, 15):
            rows.append(f"chr1\t{lab}_{i}\t{i * 100}\t{i * 100 + 50}\t+\t{i}")
        (bed_dir / f"{lab}.bed").write_text("\n".join(rows) + "\n", encoding="utf-8")

    out_tsv = tmp_path / "pairs.tsv"
    out_json = tmp_path / "pairs.json"
    rc = cli_main(
        [
            "pairs",
            "--beds-dir",
            str(bed_dir),
            "--strategy",
            "no_scaff_noself",
            "--wgd-genome",
            "D",
            "--out",
            str(out_tsv),
            "--out-json",
            str(out_json),
        ]
    )
    assert rc == 0
    assert out_tsv.is_file() and out_json.is_file()
    loaded = read_pair_plan(out_json)
    assert ("D", "D") in loaded.pairs
    assert ("A", "A") not in loaded.pairs

    rc_audit = cli_main(
        [
            "pairs",
            "--beds-dir",
            str(bed_dir),
            "--audit-pairs",
            str(out_tsv),
        ]
    )
    assert rc_audit == 0


def test_summarize_bed_does_not_misclassify_chr_level_genome_with_minor_unplaced_contigs(
    tmp_path: Path,
) -> None:
    """22 chromosomes (>=95% genes) + 50 tiny unplaced contigs (n_seqs=72 > 60) stays chr-level, while true L95>60 draft is flagged."""
    chr_bed = tmp_path / "ChrWithUnplaced.bed"
    rows = ["chr\tgene_id\tstart\tend\tstrand\torder"]
    for ci in range(1, 23):
        for order in range(1, 101):
            rows.append(f"chr{ci}\tc{ci}_{order}\t{order * 100}\t{order * 100 + 50}\t+\t{order}")
    for ui in range(1, 51):
        rows.append(f"unplaced_{ui}\tu{ui}_1\t100\t150\t+\t1")
    chr_bed.write_text("\n".join(rows) + "\n", encoding="utf-8")

    st_chr = summarize_bed("ChrWithUnplaced", chr_bed)
    assert st_chr.n_seqs == 72
    assert st_chr.top40_gene_frac > 0.95
    assert st_chr.is_scaffold is False

    scaf_bed = tmp_path / "TrueDraft.bed"
    srows = ["chr\tgene_id\tstart\tend\tstrand\torder"]
    for si in range(1, 121):
        for order in range(1, 21):
            srows.append(f"scf{si}\ts{si}_{order}\t{order * 100}\t{order * 100 + 50}\t+\t{order}")
    scaf_bed.write_text("\n".join(srows) + "\n", encoding="utf-8")

    st_scaf = summarize_bed("TrueDraft", scaf_bed)
    assert st_scaf.n_seqs == 120
    assert st_scaf.is_scaffold is True


