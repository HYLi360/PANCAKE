#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for Stage 2 orthology-quota and flanking-gene collinear block filtering."""

from __future__ import annotations

from pathlib import Path

from pancake.multigenome import (
    BlockFilterConfig,
    Gene,
    Panel,
    filter_raw_blocks,
    read_coll,
    run_multigenome,
)
from pancake.multigenome.model import make_block


def _panel(layout: dict[str, dict[str, int]]) -> Panel:
    genes = []
    for genome, chroms in layout.items():
        for chrom, count in chroms.items():
            for order in range(1, count + 1):
                genes.append(Gene(genome, f"{genome}_{chrom}_{order:04d}", chrom, order))
    return Panel(genes)


def _pair_anchors(g1: str, c1: str, orders1: list[int], g2: str, c2: str, orders2: list[int]):
    return [
        (f"{g1}_{c1}_{o1:04d}", f"{g2}_{c2}_{o2:04d}")
        for o1, o2 in zip(orders1, orders2)
    ]


def test_asymmetric_genome_ortholog_recovered_while_ancient_paralog_rejected():
    """A 1:1 ortholog block with d1=0.40, d2=0.80 and homo1=0.95 passes orthology_quota,
    whereas an ancient WGD paralog with homo1=0.15 is rejected."""
    panel = _panel({"G1": {"c1": 200}, "G2": {"c1": 100, "c2": 100}})
    # Asymmetric 1:1 ortholog: 20 anchors across 50 genes in G1 (d1=0.40) and 25 in G2 (d2=0.80)
    o1 = [10 + 2 * i for i in range(20)]  # span 39 -> d1 ~ 0.51; stretch slightly to d1 < 0.5
    o1[-1] = 60  # span 51 -> d1 = 20/51 = 0.392 < 0.5
    o2 = [10 + i for i in range(20)]
    orth = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", o1, "G2", "c1", o2),
        score=900.0, pvalue=0.002, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    # Ancient paralog on G2:c2 with low homo1 and low score/N
    para = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", o1[:12], "G2", "c2", list(range(10, 22))),
        score=360.0, pvalue=0.01, homo_scores=(0.15, 0.90, 1.0, 1.0, 1.0),
    )

    legacy = filter_raw_blocks([orth, para], panel, mode="density", min_block_density=0.5)
    # Legacy density rejects the asymmetric true ortholog (d1=0.39) while keeping the denser paralog!
    assert [b.block_id for b in legacy.active_blocks] == [para.block_id]

    res = filter_raw_blocks([orth, para], panel, mode="orthology_quota", min_block_density=0.5)
    assert [b.block_id for b in res.active_blocks] == [orth.block_id]
    assert res.rejected_blocks[0]["block_id"] == para.block_id
    assert "orthology_gate" in res.rejected_blocks[0]["reasons"]
    assert res.summary["accepted_by_tier"] == {"tier1_primary": 1}


def test_score_per_anchor_fallback_without_blockinfo():
    """When .blockinfo homo_scores are absent, .coll header score/N separates ortholog vs paralog."""
    panel = _panel({"G1": {"c1": 200}, "G2": {"c1": 200, "c2": 200}})
    o1 = [1 + 3 * i for i in range(15)]  # d1 = 15/43 = 0.35
    o2 = [1 + 2 * i for i in range(15)]
    orth = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", o1, "G2", "c1", o2),
        score=645.0, pvalue=0.005,  # score/N = 43.0 >= 38.0
    )
    para = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", o1, "G2", "c2", o2),
        score=465.0, pvalue=0.01,  # score/N = 31.0 < 38.0
    )

    res = filter_raw_blocks([orth, para], panel, mode="orthology_quota")
    assert [b.block_id for b in res.active_blocks] == [orth.block_id]
    assert "orthology_gate" in res.rejected_blocks[0]["reasons"]


def test_interleaving_quota_blocks_fractionated_paralog_but_preserves_embedded_inversion():
    """Interleaving occupancy rejects a fractionated paralog shadow on a different chromosome
    (even with 0 shared individual genes), while preserving an embedded local micro-inversion
    sitting inside an empty pocket of the enclosing primary block."""
    panel = _panel({"G1": {"c1": 200}, "G2": {"c1": 200, "c2": 200}})
    # Enclosing primary block on (c1, c1): dense flanks 10..44 (even + dense 25..44) and 70..109,
    # leaving an empty pocket 45..69 (overall d1=d2=65/100=0.65 >= 0.5)
    enc_o1 = list(range(10, 31, 2)) + list(range(31, 45)) + list(range(70, 110))
    enc_o2 = list(range(10, 31, 2)) + list(range(31, 45)) + list(range(70, 110))
    enclosing = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", enc_o1, "G2", "c1", enc_o2),
        score=2950.0, pvalue=0.0001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    # Embedded micro-inversion sitting cleanly inside empty pocket 50..64 (0 interleaved anchors!)
    inv_o1 = list(range(50, 65))
    inv_o2 = list(range(64, 49, -1))
    embedded_inv = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", inv_o1, "G2", "c1", inv_o2),
        score=660.0, pvalue=0.002, homo_scores=(0.93, 1.0, 1.0, 1.0, 1.0),
    )
    # Fractionated paralog shadow on DIFFERENT chromosome G2:c2 using ODD orders 11..29
    # (0 shared exact genes with enclosing's EVEN orders 10..30, but 100% interleaved!)
    shad_o1 = list(range(11, 30, 2))  # 10 anchors interleaved inside enclosing's 10..30
    shad_o2 = list(range(10, 20))
    paralog_shadow = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", shad_o1, "G2", "c2", shad_o2),
        score=420.0, pvalue=0.005, homo_scores=(0.75, 0.95, 1.0, 1.0, 1.0),
    )

    res = filter_raw_blocks(
        [enclosing, embedded_inv, paralog_shadow],
        panel,
        mode="orthology_quota",
        genome_copies={"G1": 1, "G2": 1},
    )
    kept_ids = {b.block_id for b in res.active_blocks}
    assert enclosing.block_id in kept_ids
    assert embedded_inv.block_id in kept_ids
    assert paralog_shadow.block_id not in kept_ids
    assert res.rejected_blocks[0]["reasons"] == ["interleaving_quota_shadowed"]


def test_same_pair_flanking_gene_rescue_recovers_borderline_extension_and_rejects_unflanked():
    """WGDI-style ±50 flanking-gene continuity rescues a borderline block flanked by concordant
    primary anchors on (c1, c2), while leaving an unflanked borderline block rejected."""
    panel = _panel({"G1": {"c1": 200}, "G2": {"c1": 200, "c2": 200}})
    primary = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", list(range(10, 40)), "G2", "c1", list(range(10, 40))),
        score=1350.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    # Borderline extension right at flank (orders 45..56, p=0.07 > 0.05) on same (c1, c1)
    flank_ext = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", list(range(45, 57)), "G2", "c1", list(range(45, 57))),
        score=490.0, pvalue=0.07, homo_scores=(0.85, 1.0, 1.0, 1.0, 1.0),
    )
    # Unflanked borderline block on a different chromosome G2:c2 (same p=0.07)
    unflanked = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", list(range(100, 112)), "G2", "c2", list(range(100, 112))),
        score=490.0, pvalue=0.07, homo_scores=(0.40, 0.90, 1.0, 1.0, 1.0),
    )

    res = filter_raw_blocks(
        [primary, flank_ext, unflanked],
        panel,
        mode="orthology_quota",
        config=BlockFilterConfig(flank_window=50, flank_min_anchors=5),
    )
    kept_ids = {b.block_id for b in res.active_blocks}
    assert primary.block_id in kept_ids
    assert flank_ext.block_id in kept_ids
    assert unflanked.block_id not in kept_ids
    assert res.summary["accepted_by_tier"]["tier2_flank_same_pair"] == 1


def test_cross_genome_flank_triangulation_rescues_translocated_ortholog_and_blocks_paralog():
    """Tier 2b rescues a borderline translocated block corroborated by >=2 third genomes
    mapping both sides to the same locus, while rejecting a paralogous pair that maps to
    distinct loci in third genomes."""
    panel = _panel({
        "G1": {"c1": 100},
        "G2": {"c1": 100, "c2": 100},
        "G3": {"c1": 100, "c2": 100},
        "G4": {"c1": 100, "c2": 100},
    })
    ords = list(range(10, 22))  # 12 anchors
    # Borderline translocated ortholog G1:c1 <-> G2:c2 (no same-pair flanks, p=0.08)
    b_orth = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", ords, "G2", "c2", ords),
        score=480.0, pvalue=0.08, homo_scores=(0.80, 1.0, 1.0, 1.0, 1.0),
    )
    # Borderline ancient paralog G1:c1[50..61] <-> G2:c1[50..61]
    p_ords = list(range(50, 62))
    b_para = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", p_ords, "G2", "c1", p_ords),
        score=420.0, pvalue=0.08, homo_scores=(0.35, 0.90, 1.0, 1.0, 1.0),
    )
    # Tier-1 primary blocks in G3 and G4:
    # - For b_orth: BOTH G1:c1[10..21] and G2:c2[10..21] map to G3:c1[10..21] & G4:c1[10..21]!
    # - For b_para: G1:c1[50..61] maps to G3/G4:c1[50..61], while G2:c1[50..61] maps to G3/G4:c2[50..61] (different chr!)
    third_blocks = []
    for g3 in ("G3", "G4"):
        third_blocks.append(make_block(
            panel, "G1", g3, "c1", "c1",
            _pair_anchors("G1", "c1", ords, g3, "c1", ords),
            score=560.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
        ))
        third_blocks.append(make_block(
            panel, "G1", g3, "c1", "c1",
            _pair_anchors("G1", "c1", p_ords, g3, "c1", p_ords),
            score=560.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
        ))
        third_blocks.append(make_block(
            panel, "G2", g3, "c2", "c1",
            _pair_anchors("G2", "c2", ords, g3, "c1", ords),
            score=550.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
        ))
        third_blocks.append(make_block(
            panel, "G2", g3, "c1", "c2",
            _pair_anchors("G2", "c1", p_ords, g3, "c2", p_ords),
            score=550.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
        ))

    res = filter_raw_blocks([b_orth, b_para, *third_blocks], panel, mode="orthology_quota")
    kept_ids = {b.block_id for b in res.active_blocks}
    assert b_orth.block_id in kept_ids
    assert b_para.block_id not in kept_ids
    assert res.summary["accepted_by_tier"]["tier2_flank_cross_genome"] == 1


def test_diploid_self_ancient_wgd_rejected_while_polyploid_self_retained():
    """Within-genome self blocks are rejected for diploids (copies=1) but retained for
    declared post-WGD genomes (copies>=2), subject to tandem_ratio and quota."""
    panel = _panel({"Dip": {"c1": 50, "c2": 50}, "Poly": {"c1": 50, "c2": 50}})
    ords = list(range(1, 16))
    dip_self = make_block(
        panel, "Dip", "Dip", "c1", "c2",
        _pair_anchors("Dip", "c1", ords, "Dip", "c2", ords),
        score=600.0, pvalue=0.001, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0), tandem_ratio=0.05,
    )
    poly_self = make_block(
        panel, "Poly", "Poly", "c1", "c2",
        _pair_anchors("Poly", "c1", ords, "Poly", "c2", ords),
        score=600.0, pvalue=0.001, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0), tandem_ratio=0.05,
    )
    poly_tandem = make_block(
        panel, "Poly", "Poly", "c1", "c1",
        _pair_anchors("Poly", "c1", list(range(20, 30)), "Poly", "c1", list(range(22, 32))),
        score=420.0, pvalue=0.001, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0), tandem_ratio=0.80,
    )

    res = filter_raw_blocks(
        [dip_self, poly_self, poly_tandem],
        panel,
        mode="orthology_quota",
        genome_copies={"Dip": 1, "Poly": 2},
    )
    assert [b.block_id for b in res.active_blocks] == [poly_self.block_id]
    reasons_by_id = {r["block_id"]: r["reasons"] for r in res.rejected_blocks}
    assert reasons_by_id[dip_self.block_id] == ["self_diploid_ancient_wgd"]
    assert reasons_by_id[poly_tandem.block_id] == ["tandem_block"]


def test_read_coll_parses_header_stats_and_sibling_blockinfo(tmp_path: Path):
    """read_coll extracts score/pvalue from .coll and homo1..5/tandem_ratio from sibling .blockinfo,
    leaving fields None when absent (absent != unknown)."""
    panel = _panel({"G1": {"c1": 20}, "G2": {"c1": 20}})
    coll_path = tmp_path / "G1__G2.coll"
    lines = ["# Alignment 1: score=450.0 pvalue=0.0030 N=10 c1&c1 plus"]
    for i in range(1, 11):
        lines.append(f"G1_c1_{i:04d}\t{i}\tG2_c1_{i:04d}\t{i}\t+")
    coll_path.write_text("\n".join(lines) + "\n", encoding="utf-8")

    # Without .blockinfo: score/pvalue parsed, homo_scores/tandem_ratio stay None
    no_bi = read_coll(coll_path, "G1", "G2", panel)
    assert len(no_bi) == 1
    assert no_bi[0].score == 450.0
    assert no_bi[0].pvalue == 0.003
    assert no_bi[0].homo_scores is None
    assert no_bi[0].tandem_ratio is None

    # With sibling .blockinfo: homo1..5 loaded, nan tandem_ratio stays None
    bi_path = tmp_path / "G1__G2.blockinfo"
    bi_path.write_text(
        "# comment\n"
        "alignment\tchrom1\tchrom2\tdirection\tscore\tpvalue\tdense1\tdense2\tlength\t"
        "loc1startorder\tloc1endorder\tloc2startorder\tloc2endorder\t"
        "loc1startbase\tloc1endbase\tloc2startbase\tloc2endbase\t"
        "homo1\thomo2\thomo3\thomo4\thomo5\ttandem_ratio\n"
        "1\tc1\tc1\tplus\t450.0\t0.0030\t1.0\t1.0\t10\t1\t10\t1\t10\t0\t100\t0\t100\t"
        "0.9000\t1.0000\t1.0000\t1.0000\t1.0000\tnan\n",
        encoding="utf-8",
    )
    with_bi = read_coll(coll_path, "G1", "G2", panel)
    assert with_bi[0].homo_scores == (0.9, 1.0, 1.0, 1.0, 1.0)
    assert with_bi[0].tandem_ratio is None


def test_run_multigenome_records_block_filter_audit_deterministically(tmp_path: Path):
    """run_multigenome uses orthology_quota cleanly end-to-end and is deterministic."""
    panel = _panel({"G1": {"c1": 60}, "G2": {"c1": 60, "c2": 60}})
    ords = list(range(1, 21))
    b1 = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", ords, "G2", "c1", ords),
        score=920.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    b2 = make_block(
        panel, "G1", "G2", "c1", "c2",
        _pair_anchors("G1", "c1", ords[:10], "G2", "c2", ords[:10]),
        score=300.0, pvalue=0.02, homo_scores=(0.10, 0.90, 1.0, 1.0, 1.0),
    )
    r1 = run_multigenome(panel, [b1, b2], [("G1", "G2")], max_rounds=0, use_ks=False, outdir=tmp_path / "r1")
    r2 = run_multigenome(panel, [b2, b1], [("G1", "G2")], max_rounds=0, use_ks=False, outdir=tmp_path / "r2")
    assert [b.block_id for b in r1.active_blocks] == [b1.block_id]
    assert [b.block_id for b in r2.active_blocks] == [b1.block_id]
    assert r1.parameters["block_filter"] == "orthology_quota"
    assert r1.block_filter_audit == r2.block_filter_audit
    assert (tmp_path / "r1" / "run_manifest.json").read_text() == (tmp_path / "r2" / "run_manifest.json").read_text()


def test_double_sparse_gappy_block_rejected_even_with_high_homo1():
    """A block that is sparse on BOTH genomes (d1=0.20, d2=0.20) is rejected by the
    asymmetry-aware continuity gate even if homo1=0.90, preventing gappy noise blocks
    from flooding ColumnModel while asymmetric orthologs (d1=0.39, d2=1.0) pass."""
    panel = _panel({"G1": {"c1": 200}, "G2": {"c1": 200}})
    sparse = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", list(range(1, 51, 5)), "G2", "c1", list(range(1, 51, 5))),
        score=420.0, pvalue=0.005, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0),
    )
    res = filter_raw_blocks([sparse], panel, mode="orthology_quota", min_block_density=0.5)
    assert res.active_blocks == []
    assert res.rejected_blocks[0]["reasons"] == ["low_density"]


def test_diverged_ortholog_tier1_relaxation_rescues_large_low_density_block():
    """Large (>=25 anchors), high-homo1, high-score/N diverged orthologs (e.g. Os11/12, Ananas)
    pass Tier-1 under default min_block_density=0.5 while short double-sparse noise stays rejected."""
    panel = _panel({"Os": {"c11": 200}, "Sb": {"c5": 200}})
    # 30 anchors across ~100 genes on both sides (d1=d2=0.30 < 0.50), homo1=0.88, score/N=41.0
    o1 = [1 + 3 * i for i in range(30)]
    o2 = [1 + 3 * i for i in range(30)]
    diverged_orth = make_block(
        panel, "Os", "Sb", "c11", "c5",
        _pair_anchors("Os", "c11", o1, "Sb", "c5", o2),
        score=1230.0, pvalue=0.02, homo_scores=(0.88, 0.96, 1.0, 1.0, 1.0),
    )
    res = filter_raw_blocks([diverged_orth], panel, mode="orthology_quota", min_block_density=0.5)
    assert [b.block_id for b in res.active_blocks] == [diverged_orth.block_id]
    assert res.summary["accepted_by_tier"] == {"tier1_diverged_ortholog": 1}


def test_polyploid_asymmetric_fractionation_rescues_maize2_subgenome():
    """Biased fractionation after WGD (diploid d1=0.33, polyploid d2=0.67, homo2=0.97)
    passes orthology_quota under default min_block_density=0.5."""
    panel = _panel({"Sb": {"c1": 200}, "Zm": {"c5": 200}})
    o_sb = [1 + 3 * i for i in range(20)]  # span 58 -> d1 = 20/58 = 0.345
    o_zm = [1 + int(1.5 * i) for i in range(20)]  # span 29 -> d2 = 20/29 = 0.690
    maize2 = make_block(
        panel, "Sb", "Zm", "c1", "c5",
        _pair_anchors("Sb", "c1", o_sb, "Zm", "c5", o_zm),
        score=840.0, pvalue=0.01, homo_scores=(0.63, 0.97, 1.0, 1.0, 1.0),
    )
    res = filter_raw_blocks(
        [maize2], panel, mode="orthology_quota",
        min_block_density=0.5, genome_copies={"Sb": 1, "Zm": 2},
    )
    assert [b.block_id for b in res.active_blocks] == [maize2.block_id]
    assert res.summary["accepted_by_tier"] == {"tier1_primary": 1}


def test_ks_stratified_block_filter_rejects_ancient_wgd_and_keeps_unimodal_outgroup():
    """Stage-2 bimodal Ks valley gating rejects ancient WGD paralogs (even when peak2/peak1 < 2.0),
    preserves unknown-Ks blocks (Rule #4), and leaves unimodal deep outgroups untouched."""
    panel = _panel({
        "Os": {"c1": 100, "c5": 100, "c9": 100},
        "Sb": {"c3": 100, "c9": 100, "c2": 100},
        "Ac": {"a1": 100},
    })
    ords = list(range(1, 21))
    b_orth1 = make_block(
        panel, "Os", "Sb", "c1", "c3", _pair_anchors("Os", "c1", ords, "Sb", "c3", ords),
        score=900.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    b_orth2 = make_block(
        panel, "Os", "Sb", "c5", "c9", _pair_anchors("Os", "c5", ords, "Sb", "c9", ords),
        score=880.0, pvalue=0.001, homo_scores=(0.94, 1.0, 1.0, 1.0, 1.0),
    )
    # Ancient rho paralog block on Os:c1[50..69] x Sb:c9[50..69] (unshadowed, Ks=0.88 vs orth Ks=0.60!)
    p_ords = list(range(50, 70))
    b_rho = make_block(
        panel, "Os", "Sb", "c1", "c9", _pair_anchors("Os", "c1", p_ords, "Sb", "c9", p_ords),
        score=820.0, pvalue=0.005, homo_scores=(0.65, 0.95, 1.0, 1.0, 1.0),
    )
    # Block with no Ks values (unknown per Hard Rule #4 -> must NOT be Ks-rejected)
    b_noks = make_block(
        panel, "Os", "Sb", "c9", "c2", _pair_anchors("Os", "c9", ords, "Sb", "c2", ords),
        score=850.0, pvalue=0.002, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0),
    )
    # Unimodal deep outgroup block (Ac x Os at Ks=1.42) -> must NOT be Ks-rejected
    b_out = make_block(
        panel, "Ac", "Os", "a1", "c1", _pair_anchors("Ac", "a1", ords, "Os", "c1", ords),
        score=820.0, pvalue=0.01, homo_scores=(0.75, 0.90, 1.0, 1.0, 1.0),
    )
    ks_index = {}
    for a in b_orth1.anchors:
        ks_index[(a.gene1, a.gene2)] = 0.60
    for a in b_orth2.anchors:
        ks_index[(a.gene1, a.gene2)] = 0.62
    for a in b_rho.anchors:
        ks_index[(a.gene1, a.gene2)] = 0.88
    for a in b_out.anchors:
        ks_index[(a.gene1, a.gene2)] = 1.42

    res = filter_raw_blocks(
        [b_orth1, b_orth2, b_rho, b_noks, b_out],
        panel,
        mode="orthology_quota",
        min_block_density=0.5,
        ks_index=ks_index,
        use_ks=True,
    )
    kept = {b.block_id for b in res.active_blocks}
    assert kept == {b_orth1.block_id, b_orth2.block_id, b_noks.block_id, b_out.block_id}
    assert res.rejected_blocks[0]["block_id"] == b_rho.block_id
    assert res.rejected_blocks[0]["reasons"] == ["ks_ancient_paralog"]


def test_internal_branch_wgd_lca_pair_quotas_in_block_filter_and_pipeline():
    """Internal-branch WGD (Poales->AGK12 2x + Panicoideae->Zm 2x) propagates
    1:2 Ac->Os, 1:4 Ac->Zm, 1:1 Os<->Sb, and blocks diploid-post-rho Os x Os."""
    from pancake.family.epoch import PloidyModel, WGDEvent
    from pancake.multigenome.pipeline import run_multigenome

    tree = "(Ac,(Os,(Sb,Zm)Pan)AGK12)Poales;"
    ploidy = PloidyModel(
        (
            WGDEvent("Poales", "AGK12", "WGD", "rho", 2, "test"),
            WGDEvent("Pan", "Zm", "WGD", "zm_alpha", 2, "test"),
        )
    )
    panel = _panel({
        "Ac": {"a1": 40},
        "Os": {"o1": 40, "o5": 40},
        "Sb": {"s1": 40, "s5": 40},
        "Zm": {"z1": 40, "z2": 40, "z3": 40, "z4": 40},
    })
    ords = list(range(1, 16))
    # Ac:a1 has 2 rho co-orthologs in Os (o1, o5)
    ac_os1 = make_block(
        panel, "Ac", "Os", "a1", "o1", _pair_anchors("Ac", "a1", ords, "Os", "o1", ords),
        score=700.0, pvalue=0.001, homo_scores=(0.80, 1.0, 1.0, 1.0, 1.0),
    )
    ac_os2 = make_block(
        panel, "Ac", "Os", "a1", "o5", _pair_anchors("Ac", "a1", ords, "Os", "o5", ords),
        score=660.0, pvalue=0.002, homo_scores=(0.60, 0.95, 1.0, 1.0, 1.0),
    )
    # Ac:a1 has 4 co-orthologs in Zm (z1..z4)
    ac_zm = [
        make_block(
            panel, "Ac", "Zm", "a1", f"z{i}", _pair_anchors("Ac", "a1", ords, "Zm", f"z{i}", ords),
            score=700.0 - 15 * i, pvalue=0.001, homo_scores=(0.50, 0.70, 0.85, 0.95, 1.0),
        )
        for i in range(1, 5)
    ]
    # Os x Sb: primary ortholog o1<->s1 plus ancient rho shadow o1<->s5 (MUST be quota-rejected under 1:1!)
    os_sb_orth = make_block(
        panel, "Os", "Sb", "o1", "s1", _pair_anchors("Os", "o1", ords, "Sb", "s1", ords),
        score=740.0, pvalue=0.001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    os_sb_shadow = make_block(
        panel, "Os", "Sb", "o1", "s5", _pair_anchors("Os", "o1", ords, "Sb", "s5", ords),
        score=600.0, pvalue=0.005, homo_scores=(0.55, 0.90, 1.0, 1.0, 1.0),
    )
    # Os x Os self ancient rho paralog (MUST be rejected as self_diploid_ancient_wgd under terminal self_scope!)
    os_self = make_block(
        panel, "Os", "Os", "o1", "o5", _pair_anchors("Os", "o1", ords, "Os", "o5", ords),
        score=650.0, pvalue=0.002, homo_scores=(0.70, 0.95, 1.0, 1.0, 1.0),
    )
    # Sb x Zm: 1:2 co-orthologs s1<->z1, s1<->z2 plus 3rd ancient shadow s1<->z3 (rejected!)
    sb_zm1 = make_block(
        panel, "Sb", "Zm", "s1", "z1", _pair_anchors("Sb", "s1", ords, "Zm", "z1", ords),
        score=720.0, pvalue=0.001, homo_scores=(0.90, 1.0, 1.0, 1.0, 1.0),
    )
    sb_zm2 = make_block(
        panel, "Sb", "Zm", "s1", "z2", _pair_anchors("Sb", "s1", ords, "Zm", "z2", ords),
        score=700.0, pvalue=0.001, homo_scores=(0.80, 0.95, 1.0, 1.0, 1.0),
    )
    sb_zm3 = make_block(
        panel, "Sb", "Zm", "s1", "z3", _pair_anchors("Sb", "s1", ords, "Zm", "z3", ords),
        score=610.0, pvalue=0.004, homo_scores=(0.55, 0.88, 1.0, 1.0, 1.0),
    )
    # Zm x Zm terminal WGD self block (MUST be kept!)
    zm_self = make_block(
        panel, "Zm", "Zm", "z1", "z2", _pair_anchors("Zm", "z1", ords, "Zm", "z2", ords),
        score=680.0, pvalue=0.001, homo_scores=(0.85, 1.0, 1.0, 1.0, 1.0),
    )

    all_blocks = [
        ac_os1, ac_os2, *ac_zm, os_sb_orth, os_sb_shadow, os_self, sb_zm1, sb_zm2, sb_zm3, zm_self
    ]
    pq = ploidy.pairwise_quotas(tree, panel.genomes, self_scope="terminal")
    res = filter_raw_blocks(
        all_blocks, panel, mode="orthology_quota", min_block_density=0.5,
        genome_copies=ploidy.genome_copies(tree), pair_quotas=pq,
    )
    kept = {b.block_id for b in res.active_blocks}
    assert {ac_os1.block_id, ac_os2.block_id} <= kept
    assert {b.block_id for b in ac_zm} <= kept
    assert os_sb_orth.block_id in kept
    assert os_sb_shadow.block_id not in kept
    assert os_self.block_id not in kept
    assert {sb_zm1.block_id, sb_zm2.block_id} <= kept
    assert sb_zm3.block_id not in kept
    assert zm_self.block_id in kept
    assert res.summary["pair_quotas"]["Ac:Os"] == [2, 1]
    assert res.summary["pair_quotas"]["Ac:Zm"] == [4, 1]
    assert res.summary["pair_quotas"]["Os:Sb"] == [1, 1]
    assert res.summary["pair_quotas"]["Sb:Zm"] == [2, 1]
    assert res.summary["pair_quotas"]["Os:Os"] == [0, 0]
    assert res.summary["pair_quotas"]["Zm:Zm"] == [1, 1]

    # End-to-end check through run_multigenome(ploidy_model=...)
    pairs = [
        ("Ac", "Os"), ("Ac", "Sb"), ("Ac", "Zm"), ("Os", "Sb"), ("Os", "Zm"), ("Sb", "Zm"),
        ("Ac", "Ac"), ("Os", "Os"), ("Sb", "Sb"), ("Zm", "Zm"),
    ]
    mg = run_multigenome(
        panel,
        all_blocks,
        pairs,
        require_self=True,
        allow_copies=True,
        tree_newick=tree,
        ploidy_model=ploidy,
        min_block_anchors=8,
        min_block_density=0.5,
        use_ks=False,
    )
    mg_kept = {b.block_id for b in mg.active_blocks}
    assert mg_kept == kept
    assert mg.block_filter_audit["genome_copies"] == {"Ac": 1, "Os": 2, "Sb": 2, "Zm": 4}
    assert mg.block_filter_audit["pair_quotas"]["Os:Sb"] == [1, 1]


def test_tier1_primary_shadows_young_wgd_diverged_paralog_while_rescuing_uncovered_ortholog():
    """Tier 1a primary blocks claim quota before Tier 1b diverged_ortholog blocks:
    - A wider, lower-density young-WGD paralog (higher total score) overlapping/invading
      a tier1_primary 1:1 ortholog on a different target chromosome is shadowed/rejected.
    - An uncovered diverged ortholog chromosome (e.g. Os11/12 or Ananas) is still rescued.
    """
    panel = _panel({
        "G1": {"c1": 300, "c2": 300, "c11": 200},
        "G2": {"c1": 300, "c2": 300, "c5": 200},
    })
    # Tier 1a primary 1:1 ortholog on G1:c1[100..139] <-> G2:c1[100..139] (N=40, d=1.0, score=1800)
    prim_o = list(range(100, 140))
    primary = make_block(
        panel, "G1", "G2", "c1", "c1",
        _pair_anchors("G1", "c1", prim_o, "G2", "c1", prim_o),
        score=1800.0, pvalue=0.0001, homo_scores=(0.95, 1.0, 1.0, 1.0, 1.0),
    )
    # Wider lower-density young-WGD paralog on G1:c2[1..196] <-> G2:c1[1..196] (N=66, d=0.34,
    # score=2640 > 1800! Overlaps 100% of primary's G2:c1[100..139] while only ~20% of itself)
    para_o = [1 + 3 * i for i in range(66)]  # 1..196
    wgd_paralog = make_block(
        panel, "G1", "G2", "c2", "c1",
        _pair_anchors("G1", "c2", para_o, "G2", "c1", para_o),
        score=2640.0, pvalue=0.001, homo_scores=(0.90, 0.96, 1.0, 1.0, 1.0),
    )
    # Uncovered diverged ortholog chromosome G1:c11 <-> G2:c5 (N=30, d=0.34, 0 primary blocks)
    div_o = [1 + 3 * i for i in range(30)]
    uncovered_orth = make_block(
        panel, "G1", "G2", "c11", "c5",
        _pair_anchors("G1", "c11", div_o, "G2", "c5", div_o),
        score=1260.0, pvalue=0.005, homo_scores=(0.88, 0.95, 1.0, 1.0, 1.0),
    )

    res = filter_raw_blocks(
        [wgd_paralog, primary, uncovered_orth],
        panel,
        mode="orthology_quota",
        min_block_density=0.5,
        use_ks=False,
    )
    kept = {b.block_id for b in res.active_blocks}
    assert primary.block_id in kept
    assert uncovered_orth.block_id in kept
    assert wgd_paralog.block_id not in kept
    assert res.summary["accepted_by_tier"] == {
        "tier1_diverged_ortholog": 1,
        "tier1_primary": 1,
    }
    rej_by_id = {r["block_id"]: r["reasons"] for r in res.rejected_blocks}
    assert rej_by_id[wgd_paralog.block_id] == ["interleaving_quota_shadowed"]


def test_polyploid_biased_fractionation_is_directional_and_rejects_reversed_ancient_paralog():
    """Biased fractionation allows sparse diploid / dense polyploid (maize2) but rejects reversed sparse polyploid."""
    panel = _panel({"Dip": {"c1": 200}, "Poly": {"c5": 200}})
    o_sparse = [1 + 3 * i for i in range(20)]  # span 58 -> d = 0.345
    o_dense = [1 + int(1.5 * i) for i in range(20)]  # span 29 -> d = 0.690
    reversed_paralog = make_block(
        panel, "Dip", "Poly", "c1", "c5",
        _pair_anchors("Dip", "c1", o_dense, "Poly", "c5", o_sparse),
        score=840.0, pvalue=0.01, homo_scores=(0.63, 0.97, 1.0, 1.0, 1.0),
    )
    res = filter_raw_blocks(
        [reversed_paralog], panel, mode="orthology_quota",
        min_block_density=0.5, genome_copies={"Dip": 1, "Poly": 2},
    )
    assert res.active_blocks == []


def test_column_model_isolated_outgroups_cannot_bridge_disjoint_ingroup_columns():
    """An isolated basal outgroup attaches cleanly to one ingroup column without merging two ingroup paralog columns."""
    from pancake.multigenome.profile import ColumnModel

    panel = _panel({
        "In1": {"c1": 50, "c2": 50},
        "In2": {"c1": 50, "c2": 50},
        "Out": {"o1": 50},
    })
    # Two clean ingroup ortholog blocks (c1 <-> c1 and c2 <-> c2)
    b_in1 = make_block(panel, "In1", "In2", "c1", "c1", _pair_anchors("In1", "c1", list(range(1, 11)), "In2", "c1", list(range(1, 11))))
    b_in2 = make_block(panel, "In1", "In2", "c2", "c2", _pair_anchors("In1", "c2", list(range(1, 11)), "In2", "c2", list(range(1, 11))))
    # Basal outgroup Out:o1 hits In1:c1 (10 anchors) AND In2:c2 (9 anchors) — paralog bridge!
    b_out1 = make_block(panel, "Out", "In1", "o1", "c1", _pair_anchors("Out", "o1", list(range(1, 11)), "In1", "c1", list(range(1, 11))))
    b_out2 = make_block(panel, "Out", "In2", "o1", "c2", _pair_anchors("Out", "o1", list(range(1, 10)), "In2", "c2", list(range(1, 10))))

    cm = ColumnModel(
        [b_in1, b_in2, b_out1, b_out2], panel,
        allow_copies=True, copy_genomes=("In1", "In2", "Out"),
        use_ks=False, isolated_outgroups=("Out",),
    )
    # In1:c1 and In2:c2 must remain in separate columns; Out attaches to c1 without bridging into c2
    g_in1_c1 = ("In1", "In1_c1_0001")
    g_in2_c1 = ("In2", "In2_c1_0001")
    g_in1_c2 = ("In1", "In1_c2_0001")
    g_in2_c2 = ("In2", "In2_c2_0001")
    g_out_o1 = ("Out", "Out_o1_0001")
    assert cm.gene_column[g_in1_c1] == cm.gene_column[g_in2_c1]
    assert cm.gene_column[g_in1_c2] == cm.gene_column[g_in2_c2]
    assert cm.gene_column[g_in1_c1] != cm.gene_column[g_in1_c2]
    assert cm.gene_column[g_out_o1] == cm.gene_column[g_in1_c1]
    assert cm.audit["conflicts"].get("outgroup_ingroup_bridge", 0) == 9





