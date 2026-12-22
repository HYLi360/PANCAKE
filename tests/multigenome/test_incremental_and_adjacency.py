#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json
import subprocess
import sys
from types import SimpleNamespace

from pancake.adjacency.evidence import SequenceEvidenceRecord
from pancake.contracts import STATUS_ABSENT, STATUS_PRESENT, STATUS_UNKNOWN
from pancake.multigenome.adjacency_export import (
    export_adjacency_graph,
    write_adjacency_export,
)
from pancake.multigenome.atoms import AtomFamily, AtomInstance, _placed_sequences
from pancake.multigenome.backbone import build_backbone
from pancake.multigenome.junctions import (
    IncrementalOrderCuts,
    Layout,
    survey,
)
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome
from pancake.multigenome.tree import SpeciesTree


def _build_panel_with_macro_and_micro_events():
    # Two chromosomes per genome (chr1: 1..30 with a macro-inversion on 11..20
    # in G2/G3 + a 3-gene micro-inversion on 3..5 in G3; chr2: 101..120 clean)
    base1 = list(range(1, 31))
    inv1 = [*range(1, 11), *range(20, 10, -1), *range(21, 31)]
    inv1_micro = [1, 2, 5, 4, 3, 6, 7, 8, 9, 10, *range(20, 10, -1), *range(21, 31)]
    # Add a single-gene transposition in G4 on chr1 to trigger Phase A demotion
    g4_chr1 = [1, 2, 3, 28, 4, 5, 6, 7, 8, 9, 10, *range(11, 28), 29, 30]
    chr2 = list(range(101, 121))

    orders = {
        "G1": {"chr1": base1, "chr2": chr2},
        "G2": {"chr1": inv1, "chr2": chr2},
        "G3": {"chr1": inv1_micro, "chr2": chr2},
        "G4": {"chr1": g4_chr1, "chr2": chr2},
    }
    genes = []
    for g, cmap in orders.items():
        for chrom, seq in cmap.items():
            for pos, m in enumerate(seq, 1):
                genes.append(Gene(g, f"{g}_{m}", chrom, pos))
    panel = Panel(genes)
    blocks = []
    genomes = sorted(orders)
    for g1, g2 in itertools.combinations(genomes, 2):
        # chr2 clean block
        blocks.append(
            make_block(panel, g1, g2, "chr2", "chr2", [(f"{g1}_{m}", f"{g2}_{m}") for m in chr2])
        )
        # chr1 segments
        for seg in (range(1, 11), range(11, 21), range(21, 31)):
            blocks.append(
                make_block(
                    panel,
                    g1,
                    g2,
                    "chr1",
                    "chr1",
                    [(f"{g1}_{m}", f"{g2}_{m}") for m in seg],
                )
            )
    pairs = list(itertools.combinations_with_replacement(genomes, 2))
    return panel, blocks, pairs


def test_multigenome_import_is_pandas_free_until_adjacency_export_is_requested():
    code = r'''
import builtins
import sys

real_import = builtins.__import__
def without_pandas(name, *args, **kwargs):
    if name == "pandas" or name.startswith("pandas."):
        raise AssertionError(f"unexpected import: {name}")
    return real_import(name, *args, **kwargs)

builtins.__import__ = without_pandas
import pancake.multigenome
from pancake.multigenome import Panel, run_multigenome
assert "pandas" not in sys.modules
builtins.__import__ = real_import
from pancake.multigenome import export_adjacency_graph
assert callable(export_adjacency_graph)
assert "pandas" in sys.modules
'''
    subprocess.run([sys.executable, "-c", code], check=True, capture_output=True)


def test_incremental_backbone_exact_equivalence_and_cache_hits():
    """``build_backbone(..., use_incremental=True)`` must produce bit-for-bit
    identical results to ``use_incremental=False`` while reusing surveys and
    unchanged Phase B components.
    """
    panel, blocks, pairs = _build_panel_with_macro_and_micro_events()
    tree_nwk = "((G1,G4),(G2,G3));"
    res = run_multigenome(
        panel,
        blocks,
        pairs,
        require_self=True,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
        tree_newick=tree_nwk,
        tree_weighting="pd",
    )
    model = res.profile.model
    used_blocks = [
        b
        for b in res.blocks
        if all(
            a.gene1 in model.gene_column and a.gene2 in model.gene_column
            for a in b.anchors
        )
    ]
    seqs = _placed_sequences(panel, model)
    tree = SpeciesTree.from_newick(tree_nwk, panel.genomes)

    bb_full = build_backbone(
        panel,
        model,
        used_blocks,
        seqs,
        min_segment_columns=8,
        min_block_anchors=2,
        max_rounds=50,
        species_tree=tree,
        tree_weighting="pd",
        use_incremental=False,
    )
    bb_inc = build_backbone(
        panel,
        model,
        used_blocks,
        seqs,
        min_segment_columns=8,
        min_block_anchors=2,
        max_rounds=50,
        species_tree=tree,
        tree_weighting="pd",
        use_incremental=True,
    )
    assert len(bb_inc.rounds) >= 1
    assert bb_inc.families == bb_full.families
    assert bb_inc.masked == bb_full.masked
    assert bb_inc.forced == bb_full.forced
    assert bb_inc.rounds == bb_full.rounds
    assert bb_inc.converged == bb_full.converged
    assert bb_inc.refinement == bb_full.refinement
    assert bb_inc.order.cuts == bb_full.order.cuts
    assert bb_inc.order.unknown == bb_full.order.unknown
    assert bb_inc.order.continuations == bb_full.order.continuations
    assert bb_inc.order.junctions == bb_full.order.junctions
    assert bb_inc.incremental_stats["survey_hits"] > 0
    assert bb_inc.incremental_stats["rounds"] >= 2


def test_incremental_survey_checks_local_duplication_after_partial_demotion():
    locus = ("G", "main")
    before = {
        locus: [
            (1, ("G", "left"), 1),
            (2, ("G", "right"), 2),
            (9, ("G", "dup_main"), 3),
        ],
        ("G", "sister"): [
            (9, ("G", "dup_2"), 1),
            (8, ("G", "filler"), 2),
            (9, ("G", "dup_3"), 3),
            (3, ("G", "blocker"), 4),
        ],
        ("R", "main"): [
            (1, ("R", "left"), 1),
            (3, ("R", "blocker"), 2),
            (2, ("R", "right"), 3),
        ],
    }
    after = {
        **before,
        locus: [
            (1, ("G", "left"), 1),
            (2, ("G", "right"), 2),
        ],
    }
    assert Layout(before)._dup_columns == Layout(after)._dup_columns
    assert Layout(before).duplicated_near(locus, 0)
    assert not Layout(after).duplicated_near(locus, 0)

    incremental = IncrementalOrderCuts(
        Panel([Gene("G", "panel_anchor", "main", 1)]), SimpleNamespace(), []
    )
    incremental.evaluate(before, frozenset(), include_audit=False)
    assert incremental._last_surveyed[(locus, 0)].candidates
    incremental.evaluate(
        after,
        frozenset({("G", "dup_main")}),
        dirty_loci=frozenset({locus}),
        dirty_columns=frozenset(),
        include_audit=False,
    )

    assert incremental._last_surveyed[(locus, 0)] == survey(
        Layout(after), locus, 0
    )
    assert incremental._last_surveyed[(locus, 0)].refuters == (("R", "main"),)
    assert not incremental._last_surveyed[(locus, 0)].candidates


def test_export_attaches_refined_boundaries_to_full_and_plain_subspans():
    panel = Panel(Gene("G", f"g{index}", "chr", index) for index in range(1, 13))
    left = AtomInstance(
        "SI_L",
        "F_L",
        "G",
        "chr",
        1,
        4,
        (1, 2, 3, 4),
        tuple(("G", f"g{index}") for index in range(1, 5)),
        "+",
        unit_status="segment",
    )
    right = AtomInstance(
        "SI_R",
        "F_R",
        "G",
        "chr",
        9,
        12,
        (9, 10, 11, 12),
        tuple(("G", f"g{index}") for index in range(9, 13)),
        "+",
        unit_status="segment",
    )

    def atom_entry(instance, instance_id=None, start=None, end=None, subspan_of=None):
        return {
            "kind": "atom",
            "atom_id": instance.atom_id,
            "instance_id": instance_id or instance.instance_id,
            "subspan_of": subspan_of,
            "orientation": "+",
            "copy_slot_id": "single",
            "copy_status": "single",
            "unit_status": "segment",
            "start_order": start or instance.start_order,
            "end_order": end or instance.end_order,
        }

    refinement = {
        "genome": "G",
        "chromosome": "chr",
        "left_atom_id": "F_L",
        "right_atom_id": "F_R",
        "left_instance_id": "SI_L",
        "right_instance_id": "SI_R",
        "raw_left_order": 4,
        "raw_right_order": 9,
        "refined_left_order": 6,
        "refined_right_order": 8,
        "refinement_status": "tightened",
    }
    atoms = SimpleNamespace(
        families=[
            AtomFamily("F_L", frozenset(), (), [left]),
            AtomFamily("F_R", frozenset(), (), [right]),
        ],
        sequences={
            "G": {
                "chr": [
                    atom_entry(left),
                    {
                        "kind": "gap",
                        "status": "unknown",
                        "start_order": 5,
                        "end_order": 8,
                    },
                    atom_entry(right),
                ]
            }
        },
        plain_subspans={},
        refined_boundaries=[refinement],
        overlays=[],
    )
    result = SimpleNamespace(
        panel=panel,
        atoms=atoms,
        parameters={"cut_rule": "backbone"},
        species_tree=None,
    )

    for channel in ("full", "plain"):
        if channel == "plain":
            atoms.plain_subspans = {
                "SI_L": [
                    atom_entry(left, "SIP_L", 1, 2, "SI_L"),
                    {
                        "kind": "gap",
                        "status": "unknown",
                        "reason": "subscale_plain_subspan",
                        "start_order": 3,
                        "end_order": 4,
                    },
                ],
                "SI_R": [
                    {
                        "kind": "gap",
                        "status": "unknown",
                        "reason": "subscale_plain_subspan",
                        "start_order": 9,
                        "end_order": 10,
                    },
                    atom_entry(right, "SIP_R", 11, 12, "SI_R"),
                ],
            }
        exported = export_adjacency_graph(result, channel=channel)
        assert len(exported.junctions) == 1
        evidence = exported.junctions[0].evidence
        refinement_evidence = [
            ref for ref in evidence if ref.source == "multigenome:boundary_refinement"
        ]
        assert len(refinement_evidence) == 1
        assert refinement_evidence[0].block_id.startswith("RB")
        assert refinement_evidence[0].statistic == "status=tightened;refined=6..8"
        assert exported.transitions[0]["refined_intervals"] == [
            {
                "genome": "G",
                "chromosome": "chr",
                "refined_start_order": 6,
                "refined_end_order": 8,
                "status": "tightened",
            }
        ]


def test_export_adjacency_graph_extremities_copy_slots_k2_and_micro_inversions(tmp_path):
    """Exporting an allotetraploid panel produces standard SegmentRecords,
    AdjacencyBuild, JunctionRecords with phased copy_slot_ids, dual-end structural
    prefilter transitions, host-mapped micro_inversions, and strict
    absent != unknown sequence-evidence / assembly-gap semantics.
    """
    base = list(range(1, 43))
    inv = [*range(1, 19), *range(30, 18, -1), *range(31, 43)]
    # Add a 3-gene micro-inversion (9,10,11 -> 11,10,9) inside Nsyl's 18-gene first segment
    # (leaving 8-gene flanks on both sides so the host segment cleanly brackets the micro-inversion)
    nsyl_seq = [*range(1, 9), 11, 10, 9, *range(12, 19), *range(19, 43)]
    panel = Panel(
        [
            *(Gene("Slyc", f"sl_{m}", "chr1", pos) for pos, m in enumerate(base, 1)),
            *(Gene("Nsyl", f"sy_{m}", "chr1", pos) for pos, m in enumerate(nsyl_seq, 1)),
            *(Gene("Ntom", f"to_{m}", "chr1", pos) for pos, m in enumerate(inv, 1)),
            *(Gene("Ntab", f"tbS_{m}", "chrS", pos) for pos, m in enumerate(base, 1)),
            *(Gene("Ntab", f"tbT_{m}", "chrT", pos) for pos, m in enumerate(inv, 1)),
        ]
    )
    blocks = []
    ks_index = {}
    for seg in (range(1, 19), range(19, 31), range(31, 43)):
        blocks.append(make_block(panel, "Slyc", "Nsyl", "chr1", "chr1", [(f"sl_{m}", f"sy_{m}") for m in seg]))
        blocks.append(make_block(panel, "Slyc", "Ntom", "chr1", "chr1", [(f"sl_{m}", f"to_{m}") for m in seg]))
        blocks.append(make_block(panel, "Slyc", "Ntab", "chr1", "chrS", [(f"sl_{m}", f"tbS_{m}") for m in seg]))
        blocks.append(make_block(panel, "Slyc", "Ntab", "chr1", "chrT", [(f"sl_{m}", f"tbT_{m}") for m in seg]))
        blocks.append(make_block(panel, "Nsyl", "Ntom", "chr1", "chr1", [(f"sy_{m}", f"to_{m}") for m in seg]))
        blocks.append(make_block(panel, "Nsyl", "Ntab", "chr1", "chrS", [(f"sy_{m}", f"tbS_{m}") for m in seg]))
        blocks.append(make_block(panel, "Nsyl", "Ntab", "chr1", "chrT", [(f"sy_{m}", f"tbT_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntom", "Ntab", "chr1", "chrS", [(f"to_{m}", f"tbS_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntom", "Ntab", "chr1", "chrT", [(f"to_{m}", f"tbT_{m}") for m in seg]))
        blocks.append(make_block(panel, "Ntab", "Ntab", "chrS", "chrT", [(f"tbS_{m}", f"tbT_{m}") for m in seg]))
        for m in seg:
            ks_index[(("Nsyl", f"sy_{m}"), ("Ntab", f"tbS_{m}"))] = 0.01
            ks_index[(("Ntom", f"to_{m}"), ("Ntab", f"tbT_{m}"))] = 0.01
            ks_index[(("Nsyl", f"sy_{m}"), ("Ntab", f"tbT_{m}"))] = 0.12
            ks_index[(("Ntom", f"to_{m}"), ("Ntab", f"tbS_{m}"))] = 0.12
            ks_index[(("Slyc", f"sl_{m}"), ("Ntab", f"tbS_{m}"))] = 0.20
            ks_index[(("Slyc", f"sl_{m}"), ("Ntab", f"tbT_{m}"))] = 0.20

    pairs = list(itertools.combinations_with_replacement(("Slyc", "Nsyl", "Ntom", "Ntab"), 2))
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
        tree_newick="(Slyc,(Nsyl,Ntom,Ntab));",
        tree_weighting="off",
    )

    # Supply synthetic 0-based half-open bp coordinates (10kb spacing per gene)
    phys_coords = {
        g.key: ((g.order - 1) * 10_000, (g.order - 1) * 10_000 + 2_000)
        for g in panel.genes.values()
    }
    # Place an ITS scar right inside Ntom's first inversion breakpoint (between order 18 and 19: bp 172000..180000)
    seq_ev = [
        SequenceEvidenceRecord(
            evidence_id="ITS_NTOM_1",
            genome="Ntom",
            chromosome="chr1",
            start=175_000,
            end=176_000,
            kind="its_candidate",
            status=STATUS_PRESENT,
            source="unit_test",
            strand="+",
            purity=0.95,
            n_units=12,
        )
    ]
    # Provide assembly gaps covering Ntom:chr1 (with a gap at breakpoint 2: bp 295000..296000)
    # and Nsyl:chr1 (explicitly covered with NO gaps -> absent), while leaving Slyc/Ntab uncovered (-> unknown)!
    gaps = [
        {"genome": "Ntom", "chromosome": "chr1", "start": 295_000, "end": 296_000, "gap_id": "GAP_NTOM_2"},
        {"genome": "Nsyl", "chromosome": "chr1", "kind": "locus_coverage_only"},
    ]

    exported = result.export_adjacency(
        channel="plain",
        sequence_evidence=seq_ev,
        assembly_gaps=gaps,
        physical_coords=phys_coords,
        max_evidence_distance_bp=10_000,
    )
    assert exported.summary["segments_count"] == 15  # 5 loci x 3 families
    assert exported.summary["adjacency_conflicts_count"] == 0
    assert exported.summary["unoriented_conflicts_count"] == 0
    assert exported.summary["junctions_count"] == 10  # 5 loci x 2 junctions

    # copy_slot_id propagated cleanly onto Ntab SegmentRecords and JunctionRecords
    ntab_segs = [s for s in exported.segments if s.genome == "Ntab"]
    assert len(ntab_segs) == 6
    assert all(s.copy_id.startswith("CS") for s in ntab_segs)
    assert len({s.copy_id for s in ntab_segs if s.chromosome == "chrS"}) == 1
    assert len({s.copy_id for s in ntab_segs if s.chromosome == "chrT"}) == 1
    ntab_juncs = [j for j in exported.junctions if j.genome == "Ntab"]
    assert all(j.left_copy_id == j.right_copy_id and j.left_copy_id.startswith("CS") for j in ntab_juncs)

    # Dual-end structural prefilter on extremity transitions; the full reciprocal
    # partner/branch-set criterion remains explicitly unknown.
    # Base arrangement (Slyc, Nsyl, Ntab:chrS) and inverted arrangement (Ntom, Ntab:chrT)
    # give 4 distinct family-extremity transitions, ALL 4 with dual_end_structural_prefilter == True!
    assert len(exported.transitions) == 4
    assert all(t["dual_end_structural_prefilter"] for t in exported.transitions)
    assert all(t["dual_end_status"] == STATUS_UNKNOWN for t in exported.transitions)
    assert any(t["multi_lineage_supported"] for t in exported.transitions)

    # Sequence evidence attached strictly to Ntom's first breakpoint junction
    ntom_juncs = sorted(
        (j for j in exported.junctions if j.genome == "Ntom"),
        key=lambda j: j.breakpoint_order or 0,
    )
    assert len(ntom_juncs) == 2
    assert exported.junction_evidence[ntom_juncs[0].junction_id].status == STATUS_PRESENT
    assert len(exported.junction_evidence[ntom_juncs[0].junction_id].its) == 1
    assert exported.junction_evidence[ntom_juncs[1].junction_id].status == STATUS_UNKNOWN

    # Assembly gap semantics: present on Ntom bp2, absent on Nsyl, unknown on Slyc/Ntab!
    occ_by_genome = {}
    for tr in exported.transitions:
        for occ in tr["occurrences"]:
            occ_by_genome.setdefault(occ["genome"], []).append(occ)
    assert any(o["assembly_gap_status"] == STATUS_PRESENT for o in occ_by_genome["Ntom"])
    assert all(o["assembly_gap_status"] == STATUS_ABSENT for o in occ_by_genome["Nsyl"])
    assert all(o["assembly_gap_status"] == STATUS_UNKNOWN for o in occ_by_genome["Slyc"])
    assert all(o["assembly_gap_status"] == STATUS_UNKNOWN for o in occ_by_genome["Ntab"])

    # micro_inversion inside Nsyl mapped to its enclosing SegmentRecord
    assert len(exported.micro_inversions) == 1
    mi = exported.micro_inversions[0]
    assert mi["genome"] == "Nsyl"
    assert mi["host_segment_id"] != STATUS_UNKNOWN
    assert mi["host_copy_slot_id"] == "single"

    # Write deterministic output files
    written = write_adjacency_export(exported, tmp_path)
    assert set(written) == {
        "segments.tsv",
        "junctions.tsv",
        "extremity_transitions.tsv",
        "micro_inversions.tsv",
        "adjacency_export.json",
    }
    payload = json.loads((tmp_path / "adjacency_export.json").read_text(encoding="utf-8"))
    assert payload["summary"]["transitions_count"] == 4


def test_export_adjacency_graph_absent_vs_unknown_without_evidence_or_coords():
    """Without physical coordinates, sequence evidence, or assembly gaps, every
    status field must remain ``unknown`` (never ``absent``).
    """
    panel, blocks, pairs = _build_panel_with_macro_and_micro_events()
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        require_self=True,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    exported = export_adjacency_graph(result, channel="plain")
    assert exported.junctions
    assert all(j.physical_status == STATUS_UNKNOWN for j in exported.junctions)
    assert all(
        exported.junction_evidence[j.junction_id].status == STATUS_UNKNOWN
        for j in exported.junctions
    )
    assert all(
        t["sequence_evidence_status"] == STATUS_UNKNOWN
        and t["assembly_gap_status"] == STATUS_UNKNOWN
        for t in exported.transitions
    )
