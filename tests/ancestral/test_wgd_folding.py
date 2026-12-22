#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import json

from pancake.ancestral import (
    PreWGDFoldConfig,
    fold_pre_wgd_protochromosomes,
    gene_to_block_from_atoms,
)
from pancake.multigenome import (
    Gene,
    Panel,
    SelfSyntenyConfig,
    scan_intrachromosomal_self_synteny,
)
from pancake.multigenome.model import make_block


def _make_agk_fixture():
    """Synthetic Murat 2010-like post-rho AGK12 panel with:
    - 1:1 sister pairs: A1-A5 (fused intrachromosomally on Bd02!), A8-A9, A11-A12
    - 3-way fission-star families: A2 <-> {A4, A6} and A3 <-> {A7, A10}
    """
    cars = {f"A{i}": [f"B{i:02d}"] for i in range(1, 13)}
    genes: list[Gene] = []
    gene_to_block: dict[tuple[str, str], str] = {}

    # Os has 12 chromosomes matching A1..A12 (30 genes each)
    for i in range(1, 13):
        chrom = f"Os{i:02d}"
        for k in range(1, 31):
            gid = f"Os{i:02d}_g{k:03d}"
            genes.append(Gene("Os", gid, chrom, k))
            gene_to_block[("Os", gid)] = f"B{i:02d}"

    # Bd02 fuses A1 (1..30) + A5 (121..150) onto the SAME chromosome!
    for k in range(1, 31):
        g_a1 = f"Bd02_a1_{k:03d}"
        genes.append(Gene("Bd", g_a1, "Bd02", k))
        gene_to_block[("Bd", g_a1)] = "B01"
    for k in range(1, 31):
        g_a5 = f"Bd02_a5_{k:03d}"
        genes.append(Gene("Bd", g_a5, "Bd02", 120 + k))
        gene_to_block[("Bd", g_a5)] = "B05"

    panel = Panel(genes)
    return cars, panel, gene_to_block


def test_fold_pre_wgd_recovers_agk5_with_1to1_and_3way_and_intrachromosomal():
    cars, panel, gene_to_block = _make_agk_fixture()

    def _os_paralog(i1: int, i2: int, n: int = 20):
        anchors = [(f"Os{i1:02d}_g{k:03d}", f"Os{i2:02d}_g{k:03d}") for k in range(1, n + 1)]
        return make_block(panel, "Os", "Os", f"Os{i1:02d}", f"Os{i2:02d}", anchors, score=800.0)

    # Inter-chromosomal rho paralogs on Os:
    blocks = [
        _os_paralog(8, 9, 22),
        _os_paralog(11, 12, 20),
        _os_paralog(2, 4, 24),
        _os_paralog(2, 6, 22),
        _os_paralog(3, 7, 25),
        _os_paralog(3, 10, 20),
        # Ancient sigma-WGD shadow outside rho Ks window (Ks=1.55) -> must be gated out!
        _os_paralog(8, 11, 18),
    ]

    # Intrachromosomal A1-A5 paralog recovered via self_synteny on Bd02!
    bd_hits = [
        (f"Bd02_a1_{k:03d}", f"Bd02_a5_{k:03d}", 240.0, 1e-30)
        for k in range(1, 21)
    ]
    bd_self = scan_intrachromosomal_self_synteny(
        panel, bd_hits, "Bd", config=SelfSyntenyConfig(min_gap=50, min_anchors=5)
    )
    assert len(bd_self.blocks) == 1
    blocks.extend(bd_self.blocks)

    ks_index = {}
    for blk in blocks:
        val = 1.55 if {blk.chromosome1, blk.chromosome2} == {"Os08", "Os11"} else 0.85
        for a in blk.anchors:
            ks_index[(a.gene1, a.gene2)] = val

    cfg = PreWGDFoldConfig(ks_min=0.60, ks_max=1.15, min_paralog_anchors=10)
    res1 = fold_pre_wgd_protochromosomes(
        cars, gene_to_block, blocks, ks_index=ks_index, config=cfg, node_id="AGK12"
    )
    res2 = fold_pre_wgd_protochromosomes(
        cars, gene_to_block, blocks, ks_index=ks_index, config=cfg, node_id="AGK12"
    )
    assert json.dumps(res1.to_dict(), sort_keys=True) == json.dumps(res2.to_dict(), sort_keys=True)

    # 12 CARs fold cleanly into 5 Murat protochromosome groups!
    assert len(res1.groups) == 5
    assert res1.unresolved_ties == []
    group_sets = {frozenset(g.member_cars): g.status for g in res1.groups}
    assert group_sets == {
        frozenset({"A1", "A5"}): "paired_1to1",
        frozenset({"A8", "A9"}): "paired_1to1",
        frozenset({"A11", "A12"}): "paired_1to1",
        frozenset({"A2", "A4", "A6"}): "multi_way_paleolog",
        frozenset({"A3", "A7", "A10"}): "multi_way_paleolog",
    }
    assert res1.summary["n_blocks_ks_outside_window"] == 1
    assert res1.summary["n_intrachromosomal_links"] == 1
    a1_a5_link = next(lnk for lnk in res1.links if {lnk.car_a, lnk.car_b} == {"A1", "A5"})
    assert a1_a5_link.includes_intrachromosomal is True
    assert a1_a5_link.ks_status == "in_window"


def test_fold_pre_wgd_preserves_open_ties_and_unknown_ks_rule4_and_rule7():
    """Never forces closure on ambiguous competing ties (Rule #7) and preserves
    explicit ks_status='unknown' when Ks is missing (Rule #4)."""
    genes = [
        Gene("G", f"{c}_g{k}", c, k)
        for c in ("C1", "C2", "C3", "C4")
        for k in range(1, 25)
    ]
    panel = Panel(genes)
    cars = {"CAR1": ["B1"], "CAR2": ["B2"], "CAR3": ["B3"], "CAR4": ["B4"]}
    g2b = {("G", f"C{i}_g{k}"): f"B{i}" for i in range(1, 5) for k in range(1, 25)}

    # Triangle tie among CAR1-CAR2-CAR3 with near-equal anchor counts (20, 19, 18) -> MUST stay open!
    b12 = make_block(panel, "G", "G", "C1", "C2", [(f"C1_g{k}", f"C2_g{k}") for k in range(1, 21)])
    b23 = make_block(panel, "G", "G", "C2", "C3", [(f"C2_g{k}", f"C3_g{k}") for k in range(1, 20)])
    b13 = make_block(panel, "G", "G", "C1", "C3", [(f"C1_g{k}", f"C3_g{k}") for k in range(1, 19)])

    res = fold_pre_wgd_protochromosomes(
        cars,
        g2b,
        [b12, b23, b13],
        ks_index=None,
        config=PreWGDFoldConfig(ambiguity_ratio=0.70, min_paralog_anchors=10),
        node_id="Anc",
    )
    by_car = {g.member_cars[0]: g for g in res.groups if len(g.member_cars) == 1}
    assert set(by_car) == {"CAR1", "CAR2", "CAR3", "CAR4"}
    assert by_car["CAR1"].status == "ambiguous_tie"
    assert by_car["CAR2"].status == "ambiguous_tie"
    assert by_car["CAR3"].status == "ambiguous_tie"
    assert by_car["CAR4"].status == "singleton_unpaired"
    assert len(res.unresolved_ties) == 3
    assert all(lnk.ks_status == "unknown" and lnk.median_ks is None for lnk in res.links)

    # Also test gene_to_block_from_atoms helper
    atoms_rows = [
        {"atom_id": "AT1", "genes": json.dumps([["G", "C1_g1"], ["G", "C1_g2"]])},
    ]
    msus = [{"msu_id": "B1", "atom_ids": ["AT1"]}]
    gmap = gene_to_block_from_atoms(atoms_rows, msus)
    assert gmap == {("G", "C1_g1"): {"B1"}, ("G", "C1_g2"): {"B1"}}
