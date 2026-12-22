#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

from pancake.multigenome.column_evidence import AnchorEvidence, compute_self_ks
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.profile import ColumnModel, run_profiles


def _panel() -> Panel:
    return Panel(
        Gene(genome, gene_id, chromosome, order)
        for genome, chromosomes in {
            "D": {
                "chrA": ["a1", "a2"],
                "chrB": ["b1", "b2"],
                "chrC": ["c1", "c2"],
                "chrD": ["d1", "d2"],
            }
        }.items()
        for chromosome, genes in chromosomes.items()
        for order, gene_id in enumerate(genes, start=1)
    )


def _block(panel, chromosome1, chromosome2, first, second):
    return make_block(
        panel,
        "D",
        "D",
        chromosome1,
        chromosome2,
        list(zip(first, second)),
    )


def test_ng86_is_computed_from_cds_by_default(tmp_path):
    panel = _panel()
    block = _block(panel, "chrA", "chrB", ["a1", "a2"], ["b1", "b2"])
    cds = tmp_path / "D.cds.fa"
    sequences = {gene[1]: "GCT" * 60 for gene in panel.genes}
    sequences["b2"] = "GCT" * 59 + "GCC"
    cds.write_text(
        "".join(f">{gene}\n{sequence}\n" for gene, sequence in sequences.items())
    )

    index, audit = compute_self_ks([block], panel, {"D": cds})
    result = run_profiles(
        [block],
        panel,
        {},
        max_rounds=0,
        allow_copies=True,
        copy_genomes={"D"},
        cds_paths={"D": cds},
    )

    assert audit["status"] == "computed"
    assert audit["method"] == "NG86"
    assert audit["computed"] == 2
    assert len(index) == 2
    assert result.model.audit["ks"]["status"] == "computed"
    assert result.model.audit["ks"]["enabled"] is True
    assert result.model.audit["ks"]["layer_report"]


def test_ks_layers_reject_cross_epoch_component_merging():
    panel = _panel()
    young = _block(panel, "chrA", "chrB", ["a1", "a2"], ["b1", "b2"])
    old = _block(panel, "chrC", "chrD", ["c1", "c2"], ["d1", "d2"])
    bridge = make_block(panel, "D", "D", "chrA", "chrC", [("a1", "c1")])
    genes = {gene.gene_id: gene.key for gene in panel.genes.values()}
    ks_index = {
        (genes[first], genes[second]): value
        for first, second, value in (
            ("a1", "b1", 0.1),
            ("a2", "b2", 0.1),
            ("c1", "d1", 1.1),
            ("c2", "d2", 1.1),
        )
    }
    evidence = AnchorEvidence([young, old, bridge], ks_index=ks_index)
    assert evidence.layer(young) == 0
    assert evidence.layer(old) == 1
    assert evidence.layer(bridge) == -1

    model = ColumnModel(
        [young, old, bridge],
        panel,
        allow_copies=True,
        copy_genomes={"D"},
        ks_index=ks_index,
    )

    conflicts = [row for row in model.conflicts if row["type"] == "ks_layer_conflict"]
    assert len(conflicts) == 1
    assert conflicts[0]["block_id"] == bridge.block_id
    assert conflicts[0]["genome_layers"] == {"D": [0, 1]}
    assert model.gene_column[genes["a1"]] != model.gene_column[genes["c1"]]


def test_cross_genome_ancient_paralog_block_rejected_without_splitting_allopolyploid():
    """An ancient cross-genome paralog block (>= 2x ortholog Ks) must not merge
    two recent-WGD components, while a legitimate allopolyploid co-ortholog block
    (e.g. Nsyl <-> Ntab_T at Ks=0.09 vs Nsyl <-> Ntab_S at Ks=0.01) stays accepted.
    """
    panel = Panel(
        [
            # Two ancient paralogous regions A (1..4) and B (5..8)
            *(Gene("Nsyl", f"sy_{i}", "chr1", i) for i in range(1, 9)),
            *(Gene("Ntom", f"to_{i}", "chr1", i) for i in range(1, 9)),
            *(Gene("Ntab", f"tbS_{i}", "chrS", i) for i in range(1, 9)),
            *(Gene("Ntab", f"tbT_{i}", "chrT", i) for i in range(1, 9)),
        ]
    )
    # Recent ortholog blocks (A: 1..4, B: 5..8)
    blocks = []
    ks_index = {}
    for region in (range(1, 5), range(5, 9)):
        # Nsyl <-> Ntab_S (progenitor: very low Ks = 0.01)
        b1 = make_block(panel, "Nsyl", "Ntab", "chr1", "chrS", [(f"sy_{i}", f"tbS_{i}") for i in region])
        # Ntom <-> Ntab_T (progenitor: very low Ks = 0.01)
        b2 = make_block(panel, "Ntom", "Ntab", "chr1", "chrT", [(f"to_{i}", f"tbT_{i}") for i in region])
        # Nsyl <-> Ntab_T (legitimate allopolyploid co-ortholog: Ks = 0.09, 9x higher than 0.01!)
        b3 = make_block(panel, "Nsyl", "Ntab", "chr1", "chrT", [(f"sy_{i}", f"tbT_{i}") for i in region])
        # Nsyl <-> Ntom (ortholog: Ks = 0.09)
        b4 = make_block(panel, "Nsyl", "Ntom", "chr1", "chr1", [(f"sy_{i}", f"to_{i}") for i in region])
        # Ntab self recent WGD (Ks = 0.10 -> layer 0)
        b5 = make_block(panel, "Ntab", "Ntab", "chrS", "chrT", [(f"tbS_{i}", f"tbT_{i}") for i in region])
        blocks.extend([b1, b2, b3, b4, b5])
        for i in region:
            ks_index[(("Nsyl", f"sy_{i}"), ("Ntab", f"tbS_{i}"))] = 0.01
            ks_index[(("Ntom", f"to_{i}"), ("Ntab", f"tbT_{i}"))] = 0.01
            ks_index[(("Nsyl", f"sy_{i}"), ("Ntab", f"tbT_{i}"))] = 0.09
            ks_index[(("Nsyl", f"sy_{i}"), ("Ntom", f"to_{i}"))] = 0.09
            ks_index[(("Ntab", f"tbS_{i}"), ("Ntab", f"tbT_{i}"))] = 0.10

    # Ancient WGT cross-genome paralog block linking region A (1..4) in Nsyl to region B (5..8) in Ntom (Ks = 0.80)
    ancient = make_block(
        panel, "Nsyl", "Ntom", "chr1", "chr1",
        [(f"sy_{i}", f"to_{i + 4}") for i in range(1, 5)],
    )
    for i in range(1, 5):
        ks_index[(("Nsyl", f"sy_{i}"), ("Ntom", f"to_{i + 4}"))] = 0.80

    model = ColumnModel(
        [*blocks, ancient],
        panel,
        allow_copies=True,
        copy_genomes={"Nsyl", "Ntom", "Ntab"},
        ks_index=ks_index,
    )

    # Allopolyploid co-orthologs (sy_1, to_1, tbS_1, tbT_1) MUST stay unified as (1,2,1)
    assert model.gene_column[("Nsyl", "sy_1")] == model.gene_column[("Ntab", "tbS_1")]
    assert model.gene_column[("Nsyl", "sy_1")] == model.gene_column[("Ntab", "tbT_1")]
    assert model.gene_column[("Nsyl", "sy_1")] == model.gene_column[("Ntom", "to_1")]
    # Ancient WGT paralog block MUST NOT merge region A (1) with region B (5)
    assert model.gene_column[("Nsyl", "sy_1")] != model.gene_column[("Ntom", "to_5")]
    cross_conflicts = [
        row for row in model.conflicts if row["type"] == "cross_ks_paralog_conflict"
    ]
    assert len(cross_conflicts) == 4
    assert all(row["block_id"] == ancient.block_id for row in cross_conflicts)
    assert model.audit["ks"]["cross_pair_report"]


def test_compute_panel_ks_covers_self_and_cross_blocks(tmp_path):
    from pancake.multigenome.column_evidence import compute_panel_ks

    panel = Panel(
        [
            Gene("A", "a1", "chr1", 1),
            Gene("A", "a2", "chr2", 1),
            Gene("B", "b1", "chr1", 1),
        ]
    )
    self_block = make_block(panel, "A", "A", "chr1", "chr2", [("a1", "a2")])
    cross_block = make_block(panel, "A", "B", "chr1", "chr1", [("a1", "b1")])
    cds_a = tmp_path / "A.cds.fa"
    cds_b = tmp_path / "B.cds.fa"
    cds_a.write_text(">a1\n" + "GCT" * 60 + "\n>a2\n" + "GCT" * 58 + "GCCGCC\n")
    cds_b.write_text(">b1\n" + "GCT" * 59 + "GCC\n")

    index, audit = compute_panel_ks(
        [self_block, cross_block], panel, {"A": cds_a, "B": cds_b}
    )
    assert audit["status"] == "computed"
    assert audit["self_computed"] == 1
    assert audit["cross_computed"] == 1
    assert len(index) == 2


def test_detect_bimodal_ks_cutoff_separates_rho_peak_and_protects_allopolyploid():
    """Bimodal histogram-valley detector separates close WGD peaks (0.62 vs 0.83) while protecting
    young allopolyploid co-orthologs (0.01 vs 0.09) and unimodal deep outgroups (1.42)."""
    from pancake.multigenome.column_evidence import detect_bimodal_ks_cutoff

    # Grass Os x Sb geometry: tall ortholog peak at 0.625, deep valley at 0.725, rho peak at 0.825
    os_sb = [(0.575, 4900), (0.625, 9600), (0.675, 2100), (0.725, 115), (0.775, 400), (0.825, 930), (0.875, 470)]
    res_os_sb = detect_bimodal_ks_cutoff(os_sb)
    assert res_os_sb["status"] == "bimodal"
    assert 0.70 <= res_os_sb["cutoff"] <= 0.75

    # Allopolyploid co-orthologs (0.01 vs 0.09) must NOT be split as ancient WGD
    allo = [(0.01, 500), (0.09, 500)]
    res_allo = detect_bimodal_ks_cutoff(allo)
    assert res_allo["status"] == "unimodal"
    assert res_allo["cutoff"] is None

    # Unimodal 105-Mya outgroup (Ananas x Os at 1.425) must stay unimodal
    out_uni = [(1.225, 900), (1.325, 2600), (1.425, 3500), (1.525, 2200), (1.625, 1100)]
    res_out = detect_bimodal_ks_cutoff(out_uni)
    assert res_out["status"] == "unimodal"
    assert res_out["cutoff"] is None


def test_load_ks_index_reads_tsv_with_literal_text_ids(tmp_path):
    """load_ks_index preserves numeric-looking gene IDs as literal strings (Hard Rule #8)."""
    from pancake.multigenome.column_evidence import load_ks_index

    panel = Panel([Gene("G1", "01", "1", 1), Gene("G2", "1", "01", 1)])
    ks_tsv = tmp_path / "G1__G2.ks.tsv"
    ks_tsv.write_text(
        "id1\tid2\tka_NG86\tks_NG86\n"
        "01\t1\t0.10\t0.42\n"
        "01\tmissing\t0.10\tnan\n",
        encoding="utf-8",
    )
    idx = load_ks_index({("G1", "G2"): ks_tsv}, panel=panel)
    assert idx == {(("G1", "01"), ("G2", "1")): 0.42}


def test_ks_stratification_block_level_intrachrom_bridge_and_saturated_tail():
    """
    1. Two blocks on the SAME chromosome pair (chrA, chrB) from different WGD epochs get distinct layers.
    2. Intrachromosomal self-blocks (chr1 == chr1) receive real Ks layers instead of -1.
    3. _split_ks_groups separates bimodal WGD epochs even with a valley bridge block and ignores 0.01 vs 0.03 noise.
    4. detect_bimodal_ks_cutoff excludes saturated Ks >= 3.0 tail pile-up so it cannot fake a second peak.
    """
    from pancake.multigenome.column_evidence import _split_ks_groups, detect_bimodal_ks_cutoff

    panel = Panel(
        [
            *(Gene("G", f"a{i}", "chrA", i) for i in range(1, 21)),
            *(Gene("G", f"b{i}", "chrB", i) for i in range(1, 21)),
        ]
    )
    # Same chr pair (chrA, chrB) carries BOTH a young WGD block (Ks=0.15) and an ancient WGD block (Ks=1.20)
    b_young_ab = make_block(panel, "G", "G", "chrA", "chrB", [(f"a{i}", f"b{i}") for i in range(1, 6)])
    b_old_ab = make_block(panel, "G", "G", "chrA", "chrB", [(f"a{i}", f"b{i}") for i in range(11, 16)])
    # Intrachromosomal WGD block on chrA == chrA (Ks=0.18)
    b_intra_a = make_block(panel, "G", "G", "chrA", "chrA", [(f"a{i}", f"a{i + 5}") for i in range(1, 6)])

    ks_index = {}
    for a in b_young_ab.anchors:
        ks_index[(a.gene1, a.gene2)] = 0.15
    for a in b_old_ab.anchors:
        ks_index[(a.gene1, a.gene2)] = 1.20
    for a in b_intra_a.anchors:
        ks_index[(a.gene1, a.gene2)] = 0.18

    ev = AnchorEvidence([b_young_ab, b_old_ab, b_intra_a], ks_index=ks_index)
    assert ev.layer(b_young_ab) == 0
    assert ev.layer(b_intra_a) == 0  # Intrachromosomal WGD block properly assigned!
    assert ev.layer(b_old_ab) == 1  # Same chr pair (chrA, chrB) separated at block level!

    # Valley bridge block between two dense WGD peaks (0.25 vs 1.15) must NOT defeat splitting
    bimodal_with_bridge = [
        *((f"y{i}", 0.22 + 0.01 * i, 20.0) for i in range(6)),
        ("bridge", 0.58, 5.0),
        *((f"o{i}", 1.10 + 0.02 * i, 20.0) for i in range(6)),
    ]
    groups = _split_ks_groups(bimodal_with_bridge)
    assert len(groups) == 2
    g0_ids = {k for k, _ in groups[0]}
    g1_ids = {k for k, _ in groups[1]}
    assert {f"y{i}" for i in range(6)}.issubset(g0_ids)
    assert {f"o{i}" for i in range(6)}.issubset(g1_ids)
    assert g0_ids.isdisjoint({f"o{i}" for i in range(6)})
    assert g1_ids.isdisjoint({f"y{i}" for i in range(6)})

    # Near-zero Ks noise (0.01 vs 0.03) must stay a single layer
    noise_groups = _split_ks_groups([("n1", 0.01), ("n2", 0.03), ("n3", 0.04)])
    assert len(noise_groups) == 1

    # Unimodal peak at Ks=0.40 + heavy saturated tail Ks >= 3.0 must NOT trigger a fake bimodal peak at 2.975
    sat_tail = [
        (0.35, 300), (0.40, 500), (0.45, 300),
        (3.5, 400), (4.2, 400), (6.0, 400),
    ]
    res_sat = detect_bimodal_ks_cutoff(sat_tail)
    assert res_sat["status"] == "unimodal"
    assert res_sat["cutoff"] is None
    assert res_sat["n_saturated_excluded"] == 3

