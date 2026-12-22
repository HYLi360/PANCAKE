#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause

from __future__ import annotations

import itertools
import json

from pancake.multigenome.atoms import (
    AtomFamily,
    AtomInstance,
    MICRO_INVERSION,
    PARALOG_SHADOW,
    TRANSPOSED_INSERTION,
    _refine_boundaries,
)
from pancake.multigenome.channels import dual_channels
from pancake.multigenome.model import Gene, Panel, make_block
from pancake.multigenome.pipeline import run_multigenome


GENOMES = ("A", "B", "C", "D")


def _build_panel_and_blocks(orders: dict[str, dict[str, list[int]]]):
    panel = Panel(
        Gene(genome, f"{genome}_{marker}", chrom, pos)
        for genome, chroms in orders.items()
        for chrom, markers in chroms.items()
        for pos, marker in enumerate(markers, start=1)
    )
    blocks = []
    for g1, g2 in itertools.combinations(sorted(orders), 2):
        for c1, m1 in orders[g1].items():
            set1 = set(m1)
            for c2, m2 in orders[g2].items():
                shared = [m for m in m1 if m in set(m2) and m in set1]
                if not shared:
                    continue
                # Split into maximal monotone runs in g2 order to mimic real pairwise .coll blocks
                pos2 = {m: idx for idx, m in enumerate(m2)}
                runs: list[list[int]] = []
                for marker in shared:
                    if not runs:
                        runs.append([marker])
                        continue
                    prev = runs[-1][-1]
                    if len(runs[-1]) == 1:
                        if abs(pos2[marker] - pos2[prev]) <= 2:
                            runs[-1].append(marker)
                        else:
                            runs.append([marker])
                    else:
                        step = 1 if pos2[runs[-1][-1]] > pos2[runs[-1][-2]] else -1
                        diff = pos2[marker] - pos2[prev]
                        if (step > 0 and 0 < diff <= 2) or (step < 0 and -2 <= diff < 0):
                            runs[-1].append(marker)
                        else:
                            runs.append([marker])
                for run in runs:
                    if len(run) >= 2:
                        anchors = [(f"{g1}_{m}", f"{g2}_{m}") for m in run]
                        blocks.append(make_block(panel, g1, g2, c1, c2, anchors))
    return panel, blocks


def test_micro_inversion_is_classified_readonly_without_altering_partition(tmp_path):
    """A 4-column in-place micro-inversion inside a 30-column host block (K=8)
    stays an overlay and is classified as ``micro_inversion``.
    """
    base = list(range(1, 31))
    inv4 = [*range(1, 13), 16, 15, 14, 13, *range(17, 31)]
    orders = {
        "A": {"chr1": base},
        "B": {"chr1": base},
        "C": {"chr1": base},
        "D": {"chr1": inv4},
    }
    panel, blocks = _build_panel_and_blocks(orders)
    pairs = list(itertools.combinations(GENOMES, 2))
    result = run_multigenome(
        panel,
        blocks,
        pairs,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    reordered = run_multigenome(
        panel,
        blocks[::-1],
        pairs,
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}
    assert len(result.atoms.families) == 1
    assert result.atoms.overlays == reordered.atoms.overlays
    micro_invs = [
        row for row in result.atoms.overlays if row["micro_event"] == MICRO_INVERSION
    ]
    assert len(micro_invs) == 1
    assert micro_invs[0]["genome"] == "D"
    assert micro_invs[0]["relation"] == "nested"
    assert micro_invs[0]["n_columns"] == 4
    assert result.atoms.backbone["overlays"]["by_micro_event"][MICRO_INVERSION] == 1

    result.write(tmp_path)
    tsv_header = (tmp_path / "overlays.tsv").read_text(encoding="utf-8").splitlines()[0]
    assert "micro_event" in tsv_header.split("\t")
    manifest = json.loads((tmp_path / "run_manifest.json").read_text(encoding="utf-8"))
    assert "refined_boundaries.tsv" in {row["path"] for row in manifest["outputs"]}


def test_transposed_insertion_and_paralog_shadow_classification():
    """A single-copy foreign insertion nested inside a conserved host is
    ``transposed_insertion``; an extra multi-copy paralog copy is ``paralog_shadow``.
    """
    # Two conserved chromosomes chr1 (1..20) and chr2 (101..120).
    # In D: markers 109, 110, 111 transpose from chr2 into chr1 (cut-and-paste -> transposed_insertion).
    orders = {
        "A": {"chr1": list(range(1, 21)), "chr2": list(range(101, 121))},
        "B": {"chr1": list(range(1, 21)), "chr2": list(range(101, 121))},
        "C": {"chr1": list(range(1, 21)), "chr2": list(range(101, 121))},
        "D": {
            "chr1": [*range(1, 11), 109, 110, 111, *range(11, 21)],
            "chr2": [*range(101, 109), *range(112, 121)],
        },
    }
    panel, blocks = _build_panel_and_blocks(orders)
    result = run_multigenome(
        panel,
        blocks,
        list(itertools.combinations(GENOMES, 2)),
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    assert dual_channels(result, require_unique_partition=True).partition_violations == {}
    transposed = [
        row
        for row in result.atoms.overlays
        if row["micro_event"] == TRANSPOSED_INSERTION
    ]
    assert len(transposed) == 1
    assert transposed[0]["genome"] == "D"
    assert transposed[0]["chromosome"] == "chr1"
    assert transposed[0]["n_columns"] == 3

    # Now copy-and-paste (paralog shadow): D keeps 109..111 on chr2 AND carries a paralogous copy on chr1!
    panel_p = Panel(
        [
            *(Gene(g, f"{g}_{m}", "chr1", pos) for g in ("A", "B", "C") for pos, m in enumerate(range(1, 21), 1)),
            *(Gene(g, f"{g}_{m}", "chr2", pos) for g in ("A", "B", "C") for pos, m in enumerate(range(101, 121), 1)),
            *(Gene("D", f"D_c1_{m}", "chr1", pos) for pos, m in enumerate([*range(1, 11), 109, 110, 111, *range(11, 21)], 1)),
            *(Gene("D", f"D_c2_{m}", "chr2", pos) for pos, m in enumerate(range(101, 121), 1)),
        ]
    )
    blocks_p = []
    for g1, g2 in itertools.combinations(("A", "B", "C"), 2):
        blocks_p.append(make_block(panel_p, g1, g2, "chr1", "chr1", [(f"{g1}_{m}", f"{g2}_{m}") for m in range(1, 21)]))
        blocks_p.append(make_block(panel_p, g1, g2, "chr2", "chr2", [(f"{g1}_{m}", f"{g2}_{m}") for m in range(101, 121)]))
    for g in ("A", "B", "C"):
        blocks_p.append(make_block(panel_p, g, "D", "chr1", "chr1", [(f"{g}_{m}", f"D_c1_{m}") for m in range(1, 21)]))
        blocks_p.append(make_block(panel_p, g, "D", "chr2", "chr2", [(f"{g}_{m}", f"D_c2_{m}") for m in range(101, 121)]))
        # Paralogous block linking g chr2 (109..111) to D's extra copy on chr1
        blocks_p.append(make_block(panel_p, g, "D", "chr2", "chr1", [(f"{g}_{m}", f"D_c1_{m}") for m in (109, 110, 111)]))
    blocks_p.append(make_block(panel_p, "D", "D", "chr2", "chr1", [(f"D_c2_{m}", f"D_c1_{m}") for m in (109, 110, 111)]))
    # Ensure self-pairs are declared for allow_copies
    all_pairs = list(itertools.combinations_with_replacement(GENOMES, 2))
    res_p = run_multigenome(
        panel_p,
        blocks_p,
        all_pairs,
        require_self=True,
        allow_copies=True,
        copy_genomes={"D"},
        min_block_anchors=2,
        min_block_density=0.0,
        max_rounds=0,
        cut_rule="backbone",
        min_segment_columns=8,
    )
    shadows = [
        row for row in res_p.atoms.overlays if row["micro_event"] == PARALOG_SHADOW
    ]
    assert len(shadows) == 1
    assert shadows[0]["genome"] == "D"
    assert shadows[0]["chromosome"] == "chr1"
    assert shadows[0]["n_columns"] == 3


def test_boundary_refinement_tightens_breakpoint_region_and_respects_conflicts():
    """Non-demoted homologous raw-block edges tighten the breakpoint_region
    interval without modifying families, while conflicting assignments stay raw.
    """
    panel = Panel(
        [
            *(Gene("A", f"A_{i}", "chr1", i) for i in range(1, 13)),
            *(Gene("B", f"B_{i}", "chr1", i) for i in range(1, 13)),
        ]
    )
    # On A: left atom covers 1..4, breakpoint_region is 5..8, right atom covers 9..12.
    # On B: left atom retains 1..6 (including 5, 6), right atom retains 8..12 (including 8); 7 is unanchored.
    left_a = AtomInstance(
        instance_id="SI_LA", atom_id="S_L", genome="A", chromosome="chr1",
        start_order=1, end_order=4, columns=(1, 2, 3, 4),
        genes=tuple(("A", f"A_{i}") for i in range(1, 5)),
        orientation="+", boundary_evidence=({"boundary": "end", "status": "projected"},),
    )
    right_a = AtomInstance(
        instance_id="SI_RA", atom_id="S_R", genome="A", chromosome="chr1",
        start_order=9, end_order=12, columns=(9, 10, 11, 12),
        genes=tuple(("A", f"A_{i}") for i in range(9, 13)),
        orientation="+", boundary_evidence=({"boundary": "start", "status": "projected"},),
    )
    left_b = AtomInstance(
        instance_id="SI_LB", atom_id="S_L", genome="B", chromosome="chr1",
        start_order=1, end_order=6, columns=(1, 2, 3, 4, 5, 6),
        genes=tuple(("B", f"B_{i}") for i in range(1, 7)),
        orientation="+",
    )
    right_b = AtomInstance(
        instance_id="SI_RB", atom_id="S_R", genome="B", chromosome="chr1",
        start_order=8, end_order=12, columns=(8, 9, 10, 11, 12),
        genes=tuple(("B", f"B_{i}") for i in range(8, 13)),
        orientation="+",
    )
    families = [
        AtomFamily("S_L", frozenset(), (), [left_a, left_b]),
        AtomFamily("S_R", frozenset(), (), [right_a, right_b]),
    ]
    sequences = {
        ("A", "chr1"): [(i, ("A", f"A_{i}"), i) for i in range(1, 13)],
        ("B", "chr1"): [(i, ("B", f"B_{i}"), i) for i in range(1, 13) if i != 7],
    }
    masked = {("A", f"A_{i}"): ("breakpoint_region", 2) for i in (5, 6, 7, 8)}
    b_left = make_block(panel, "A", "B", "chr1", "chr1", [(f"A_{i}", f"B_{i}") for i in range(1, 7)])
    b_right = make_block(panel, "A", "B", "chr1", "chr1", [(f"A_{i}", f"B_{i}") for i in range(8, 13)])

    refined = _refine_boundaries(
        [b_left, b_right], sequences, masked, families, min_block_anchors=2
    )
    assert len(refined) == 1
    row = refined[0]
    assert row["refinement_status"] == "tightened"
    assert row["raw_left_order"] == 4 and row["raw_right_order"] == 9
    assert row["raw_width"] == 4
    assert row["refined_left_order"] == 6 and row["refined_right_order"] == 8
    assert row["refined_width"] == 1
    assert row["n_assigned_left"] == 2
    assert row["n_assigned_right"] == 1
    assert row["n_ambiguous"] == 1
    assert left_a.boundary_evidence[0]["refined_interval"]["refined_width"] == 1

    # Conflicting assignment (A_5 links to right, A_8 links to left -> crossed!) stays raw
    b_conflict = make_block(panel, "A", "B", "chr1", "chr1", [("A_5", "B_8"), ("A_8", "B_5")])
    refined_conflict = _refine_boundaries(
        [b_conflict], sequences, masked, families, min_block_anchors=2
    )
    assert refined_conflict[0]["refinement_status"] == "conflict"
    assert refined_conflict[0]["refined_left_order"] == 4
    assert refined_conflict[0]["refined_right_order"] == 9
    assert refined_conflict[0]["refined_width"] == 4
