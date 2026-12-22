#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json

from pancake.multigenome.atoms import AtomFamily, AtomInstance
from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.phasing import phase_copy_slots
from pancake.multigenome.pipeline import run_multigenome


def test_allopolyploid_ks_affinity_and_cis_continuity_phase_two_subgenomes(tmp_path):
    """In an allotetraploid ``Ntab`` (chrS from ``Nsyl``, chrT from ``Ntom``),
    pairwise NG86 Ks differential + cis continuity phase both subgenomes into
    two clean conflict-free ``copy_slot_id``s across a rearrangement boundary.
    """
    # 24 markers split by an inversion in Ntom (and inherited on chrT) -> 3 families
    base = list(range(1, 25))
    inv = [*range(1, 9), *range(16, 8, -1), *range(17, 25)]
    panel = Panel(
        [
            *(Gene("Nsyl", f"sy_{m}", "chr1", pos) for pos, m in enumerate(base, 1)),
            *(Gene("Ntom", f"to_{m}", "chr1", pos) for pos, m in enumerate(inv, 1)),
            *(Gene("Ntab", f"tbS_{m}", "chrS", pos) for pos, m in enumerate(base, 1)),
            *(Gene("Ntab", f"tbT_{m}", "chrT", pos) for pos, m in enumerate(inv, 1)),
        ]
    )
    blocks = []
    ks_index = {}
    for seg in (range(1, 9), range(9, 17), range(17, 25)):
        blocks.append(make_block(panel, "Nsyl", "Ntab", "chr1", "chrS", [(f"sy_{m}", f"tbS_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntom", "Ntab", "chr1", "chrT", [(f"to_{m}", f"tbT_{m}") for m in seg]))
        blocks.append(make_block(panel, "Nsyl", "Ntab", "chr1", "chrT", [(f"sy_{m}", f"tbT_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntom", "Ntab", "chr1", "chrS", [(f"to_{m}", f"tbS_{m}") for m in seg]))
        blocks.append(make_block(panel, "Nsyl", "Ntom", "chr1", "chr1", [(f"sy_{m}", f"to_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntab", "Ntab", "chrS", "chrT", [(f"tbS_{m}", f"tbT_{m}") for m in seg]))
        for m in seg:
            ks_index[(("Nsyl", f"sy_{m}"), ("Ntab", f"tbS_{m}"))] = 0.01
            ks_index[(("Ntom", f"to_{m}"), ("Ntab", f"tbT_{m}"))] = 0.01
            ks_index[(("Nsyl", f"sy_{m}"), ("Ntab", f"tbT_{m}"))] = 0.10
            ks_index[(("Ntom", f"to_{m}"), ("Ntab", f"tbS_{m}"))] = 0.10
            ks_index[(("Nsyl", f"sy_{m}"), ("Ntom", f"to_{m}"))] = 0.10
            ks_index[(("Ntab", f"tbS_{m}"), ("Ntab", f"tbT_{m}"))] = 0.10

    pairs = list(itertools.combinations_with_replacement(("Nsyl", "Ntab", "Ntom"), 2))
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        require_self=True,
        allow_copies=True,
        copy_genomes={"Ntab"},
        ks_index=ks_index,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}
    ntab_insts = [
        inst
        for fam in result.atoms.families
        for inst in fam.instances
        if inst.genome == "Ntab"
    ]
    assert len(ntab_insts) == 6
    assert all(inst.copy_status == "phased" for inst in ntab_insts)
    chrS_slots = {inst.copy_slot_id for inst in ntab_insts if inst.chromosome == "chrS"}
    chrT_slots = {inst.copy_slot_id for inst in ntab_insts if inst.chromosome == "chrT"}
    assert len(chrS_slots) == 1 and len(chrT_slots) == 1
    assert chrS_slots != chrT_slots
    phasing = result.atoms.copy_phasing
    assert phasing["phased_instances"] == 6
    assert phasing["ambiguous_instances"] == 0
    assert phasing["conflicts_count"] == 0
    slot_parents = {row["parent_genome"] for row in phasing["slots"]}
    assert slot_parents == {"Nsyl", "Ntom"}

    result.write(tmp_path)
    manifest = json.loads((tmp_path / "run_manifest.json").read_text(encoding="utf-8"))
    assert "copy_slots.tsv" in {row["path"] for row in manifest["outputs"]}
    header = (tmp_path / "atoms.tsv").read_text(encoding="utf-8").splitlines()[0].split("\t")
    assert "copy_slot_id" in header


def test_copy_slot_phasing_breaks_across_empty_desert_and_parental_conflict():
    """Unsupported empty deserts and conflicting parental affinities must NOT
    be forced into one copy slot; isolated copies stay ``ambiguous``.
    """
    panel = Panel(
        [
            *(Gene("P", f"P1_{i}", "chr1", i) for i in range(1, 220)),
            *(Gene("P", f"P2_{i}", "chr2", i) for i in range(1, 220)),
            *(Gene("R1", f"R1_{i}", "chr1", i) for i in range(1, 30)),
            *(Gene("R2", f"R2_{i}", "chr1", i) for i in range(1, 30)),
        ]
    )
    # Two families F1 (orders 1..8) and F2 (orders 201..208) separated by a 192-gene empty desert!
    p1_f1 = AtomInstance("SI_1", "S_F1", "P", "chr1", 1, 8, tuple(range(1, 9)), tuple(("P", f"P1_{i}") for i in range(1, 9)), "+", copy_status="ambiguous")
    p1_f2 = AtomInstance("SI_2", "S_F2", "P", "chr1", 201, 208, tuple(range(9, 17)), tuple(("P", f"P1_{i}") for i in range(201, 209)), "+", copy_status="ambiguous")
    p2_f1 = AtomInstance("SI_3", "S_F1", "P", "chr2", 1, 8, tuple(range(1, 9)), tuple(("P", f"P2_{i}") for i in range(1, 9)), "+", copy_status="ambiguous")
    p2_f2 = AtomInstance("SI_4", "S_F2", "P", "chr2", 201, 208, tuple(range(9, 17)), tuple(("P", f"P2_{i}") for i in range(201, 209)), "+", copy_status="ambiguous")
    families = [
        AtomFamily("S_F1", frozenset(), (), [p1_f1, p2_f1]),
        AtomFamily("S_F2", frozenset(), (), [p1_f2, p2_f2]),
    ]
    from types import SimpleNamespace
    audit = phase_copy_slots(
        panel,
        SimpleNamespace(ks_index={}),
        [],
        families,
        allowed_by_locus={("P", "chr1"): 8, ("P", "chr2"): 8},
        min_block_anchors=2,
    )
    # 192-gene desert > allowed=8 -> NO cis link -> all 4 stay ambiguous!
    assert audit["phased_instances"] == 0
    assert audit["ambiguous_instances"] == 4
    assert all(inst.copy_status == "ambiguous" and inst.copy_slot_id == "unknown" for inst in (p1_f1, p1_f2, p2_f1, p2_f2))

    # Now put F1 (1..8) and F2 (9..16) adjacent on chr1, BUT give F1 Ks affinity to R1
    # and F2 Ks affinity to R2 (chimeric chromosome conflict!) -> MUST disconnect!
    p1_f2_adj = AtomInstance("SI_2A", "S_F2", "P", "chr1", 9, 16, tuple(range(9, 17)), tuple(("P", f"P1_{i}") for i in range(9, 17)), "+", copy_status="ambiguous")
    p2_f2_adj = AtomInstance("SI_4A", "S_F2", "P", "chr2", 9, 16, tuple(range(9, 17)), tuple(("P", f"P2_{i}") for i in range(9, 17)), "+", copy_status="ambiguous")
    r1_f1 = AtomInstance("SI_R11", "S_F1", "R1", "chr1", 1, 8, tuple(range(1, 9)), tuple(("R1", f"R1_{i}") for i in range(1, 9)), "+", copy_status="single")
    r1_f2 = AtomInstance("SI_R12", "S_F2", "R1", "chr1", 9, 16, tuple(range(9, 17)), tuple(("R1", f"R1_{i}") for i in range(9, 17)), "+", copy_status="single")
    r2_f1 = AtomInstance("SI_R21", "S_F1", "R2", "chr1", 1, 8, tuple(range(1, 9)), tuple(("R2", f"R2_{i}") for i in range(1, 9)), "+", copy_status="single")
    r2_f2 = AtomInstance("SI_R22", "S_F2", "R2", "chr1", 9, 16, tuple(range(9, 17)), tuple(("R2", f"R2_{i}") for i in range(9, 17)), "+", copy_status="single")
    fams2 = [
        AtomFamily("S_F1", frozenset(), (), [p1_f1, p2_f1, r1_f1, r2_f1]),
        AtomFamily("S_F2", frozenset(), (), [p1_f2_adj, p2_f2_adj, r1_f2, r2_f2]),
    ]
    blocks2 = [
        make_block(panel, "P", "R1", "chr1", "chr1", [(f"P1_{i}", f"R1_{i}") for i in range(1, 17)]),
        make_block(panel, "P", "R2", "chr1", "chr1", [(f"P1_{i}", f"R2_{i}") for i in range(1, 17)]),
        make_block(panel, "P", "R1", "chr2", "chr1", [(f"P2_{i}", f"R1_{i}") for i in range(1, 17)]),
        make_block(panel, "P", "R2", "chr2", "chr1", [(f"P2_{i}", f"R2_{i}") for i in range(1, 17)]),
    ]
    ks2 = {}
    for i in range(1, 9):
        ks2[tuple(sorted((("P", f"P1_{i}"), ("R1", f"R1_{i}"))))] = 0.01
        ks2[tuple(sorted((("P", f"P1_{i}"), ("R2", f"R2_{i}"))))] = 0.12
        ks2[tuple(sorted((("P", f"P2_{i}"), ("R1", f"R1_{i}"))))] = 0.12
        ks2[tuple(sorted((("P", f"P2_{i}"), ("R2", f"R2_{i}"))))] = 0.01
    for i in range(9, 17):
        # Chimeric switch on chr1/chr2!
        ks2[tuple(sorted((("P", f"P1_{i}"), ("R1", f"R1_{i}"))))] = 0.12
        ks2[tuple(sorted((("P", f"P1_{i}"), ("R2", f"R2_{i}"))))] = 0.01
        ks2[tuple(sorted((("P", f"P2_{i}"), ("R1", f"R1_{i}"))))] = 0.01
        ks2[tuple(sorted((("P", f"P2_{i}"), ("R2", f"R2_{i}"))))] = 0.12
    audit2 = phase_copy_slots(
        panel,
        SimpleNamespace(ks_index=ks2),
        blocks2,
        fams2,
        allowed_by_locus={("P", "chr1"): 8, ("P", "chr2"): 8},
        min_block_anchors=2,
    )
    # Conflicting cis edges MUST be rejected.  Chromosome-local slots remain
    # distinct while their subgenome-level parental labels agree across loci.
    assert audit2["conflicts_by_type"].get("copy_slot_parent_conflict", 0) >= 2
    assert p1_f1.copy_slot_id != p1_f2_adj.copy_slot_id
    assert p1_f1.copy_slot_id != p2_f2_adj.copy_slot_id
    assert p2_f1.copy_slot_id != p1_f2_adj.copy_slot_id
    parents = {row["copy_slot_id"]: row["parent_genome"] for row in audit2["slots"]}
    assert parents[p1_f1.copy_slot_id] == parents[p2_f2_adj.copy_slot_id] == "R1"
    assert parents[p2_f1.copy_slot_id] == parents[p1_f2_adj.copy_slot_id] == "R2"
    assert all(
        row["scope"] == "chromosome" and len(row["chromosomes"]) == 1
        for row in audit2["slots"]
    )


def test_copy_slot_phasing_complementary_fractionation_bridges_and_cannot_links():
    """When a middle family F2 is fractionated (lost on chr1 leaving a gap
    between allowed and 3*allowed, while retained on sister chr2/chr3 and
    flanked by F1-F2-F3 in diploid reference R), ``complementary_fractionation``
    bridges F1-F3 on chr1 and emits a cannot-link against chr2's F2.
    """
    from types import SimpleNamespace

    panel = Panel(
        [
            *(Gene("P", f"P1_{i}", "chr1", i) for i in range(1, 40)),
            *(Gene("P", f"P2_{i}", "chr2", i) for i in range(1, 40)),
            *(Gene("P", f"P3_{i}", "chr3", i) for i in range(1, 40)),
            *(Gene("R", f"R_{i}", "chr1", i) for i in range(1, 40)),
        ]
    )
    # Reference R has F1 (1..8), F2 (9..16), F3 (17..24)
    r_f1 = AtomInstance("SI_R1", "S_F1", "R", "chr1", 1, 8, tuple(range(1, 9)), tuple(("R", f"R_{i}") for i in range(1, 9)), "+", copy_status="single")
    r_f2 = AtomInstance("SI_R2", "S_F2", "R", "chr1", 9, 16, tuple(range(9, 17)), tuple(("R", f"R_{i}") for i in range(9, 17)), "+", copy_status="single")
    r_f3 = AtomInstance("SI_R3", "S_F3", "R", "chr1", 17, 24, tuple(range(17, 25)), tuple(("R", f"R_{i}") for i in range(17, 25)), "+", copy_status="single")

    # P chr1 lost F2, leaving a 12-gene gap (> allowed=8, <= 3*8=24) between F1 (1..8) and F3 (21..28)
    p1_f1 = AtomInstance("SI_P11", "S_F1", "P", "chr1", 1, 8, tuple(range(1, 9)), tuple(("P", f"P1_{i}") for i in range(1, 9)), "+", copy_status="ambiguous")
    p1_f3 = AtomInstance("SI_P13", "S_F3", "P", "chr1", 21, 28, tuple(range(17, 25)), tuple(("P", f"P1_{i}") for i in range(21, 29)), "+", copy_status="ambiguous")

    # P chr2 retained F1 (1..8), F2 (9..16), F3 (17..24)
    p2_f1 = AtomInstance("SI_P21", "S_F1", "P", "chr2", 1, 8, tuple(range(1, 9)), tuple(("P", f"P2_{i}") for i in range(1, 9)), "+", copy_status="ambiguous")
    p2_f2 = AtomInstance("SI_P22", "S_F2", "P", "chr2", 9, 16, tuple(range(9, 17)), tuple(("P", f"P2_{i}") for i in range(9, 17)), "+", copy_status="ambiguous")
    p2_f3 = AtomInstance("SI_P23", "S_F3", "P", "chr2", 17, 24, tuple(range(17, 25)), tuple(("P", f"P2_{i}") for i in range(17, 25)), "+", copy_status="ambiguous")
    # P chr3 also has an isolated copy of F2 so F2 is multi-copy in P
    p3_f2 = AtomInstance("SI_P32", "S_F2", "P", "chr3", 9, 16, tuple(range(9, 17)), tuple(("P", f"P3_{i}") for i in range(9, 17)), "+", copy_status="ambiguous")

    families = [
        AtomFamily("S_F1", frozenset(), (), [r_f1, p1_f1, p2_f1]),
        AtomFamily("S_F2", frozenset(), (), [r_f2, p2_f2, p3_f2]),
        AtomFamily("S_F3", frozenset(), (), [r_f3, p1_f3, p2_f3]),
    ]
    audit = phase_copy_slots(
        panel,
        SimpleNamespace(ks_index={}),
        [],
        families,
        allowed_by_locus={("P", "chr1"): 8, ("P", "chr2"): 8, ("P", "chr3"): 8},
        min_block_anchors=2,
    )
    assert audit["edges_by_evidence"].get("complementary_fractionation", 0) == 1
    assert p1_f1.copy_status == "phased" and p1_f3.copy_status == "phased"
    assert p1_f1.copy_slot_id == p1_f3.copy_slot_id
    assert "complementary_fractionation" in p1_f1.copy_slot_evidence
    assert p2_f1.copy_slot_id == p2_f2.copy_slot_id == p2_f3.copy_slot_id
    assert p1_f1.copy_slot_id != p2_f1.copy_slot_id
    assert p3_f2.copy_status == "ambiguous" and p3_f2.copy_slot_id == "unknown"


def test_same_parent_complete_graph_survives_middle_edge_collision():
    from types import SimpleNamespace

    panel = Panel(
        [
            *(Gene("P", f"P1_{i}", "chr1", i) for i in range(1, 41)),
            *(Gene("P", f"P2_{i}", "chr2", i) for i in range(1, 41)),
            *(Gene("R1", f"R1_{i}", "chr", i) for i in range(1, 41)),
            *(Gene("R2", f"R2_{i}", "chr", i) for i in range(1, 41)),
        ]
    )

    def instance(iid, atom_id, chromosome, start):
        return AtomInstance(
            iid,
            atom_id,
            "P",
            chromosome,
            start,
            start + 3,
            tuple(range(start, start + 4)),
            tuple(
                ("P", f"P{chromosome[-1]}_{i}") for i in range(start, start + 4)
            ),
            "+",
            copy_status="ambiguous",
        )

    a = instance("SI_A", "F_A", "chr1", 1)
    b = instance("SI_B", "F_B", "chr1", 10)
    d = instance("SI_D", "F_A", "chr1", 14)
    c = instance("SI_C", "F_C", "chr1", 30)
    a2 = instance("SI_A2", "F_A", "chr2", 1)
    b2 = instance("SI_B2", "F_B", "chr2", 10)
    c2 = instance("SI_C2", "F_C", "chr2", 30)

    def reference(ref, atom_id, start):
        return AtomInstance(
            f"SI_{ref}_{atom_id}_{start}",
            atom_id,
            ref,
            "chr",
            start,
            start + 3,
            tuple(range(start, start + 4)),
            tuple((ref, f"{ref}_{i}") for i in range(start, start + 4)),
            "+",
            copy_status="single",
        )

    families = []
    for atom_id, start, copies in (
        ("F_A", 1, [a, d, a2]),
        ("F_B", 10, [b, b2]),
        ("F_C", 30, [c, c2]),
    ):
        families.append(
            AtomFamily(
                atom_id,
                frozenset(),
                (),
                [*copies, reference("R1", atom_id, start), reference("R2", atom_id, start)],
            )
        )

    blocks = []
    for ref, p_chrom, p_prefix, members in (
        ("R1", "chr1", "P1", (a, b, c)),
        ("R2", "chr2", "P2", (a2, b2, c2)),
    ):
        for member in members:
            blocks.append(
                make_block(
                    panel,
                    "P",
                    ref,
                    p_chrom,
                    "chr",
                    [
                        (f"{p_prefix}_{i}", f"{ref}_{i}")
                        for i in range(member.start_order, member.end_order + 1)
                    ],
                )
            )

    audit = phase_copy_slots(
        panel,
        SimpleNamespace(ks_index={}),
        blocks,
        families,
        allowed_by_locus={("P", "chr1"): 0, ("P", "chr2"): 0},
        min_block_anchors=2,
    )

    assert audit["conflicts_by_type"].get("copy_slot_family_collision", 0) >= 1
    assert a.copy_slot_id == c.copy_slot_id
    assert a.copy_slot_id != b.copy_slot_id
    assert b.copy_slot_id == d.copy_slot_id
    assert a2.copy_slot_id == b2.copy_slot_id == c2.copy_slot_id
    assert a.copy_slot_id != a2.copy_slot_id
    assert all(len(row["chromosomes"]) == 1 for row in audit["slots"])
