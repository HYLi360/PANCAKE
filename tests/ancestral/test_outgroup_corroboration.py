#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Tests for signed-extremity outgroup corroboration and split guards."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from pancake.ancestral import reconstruct_multigenome_karyotypes
from pancake.ancestral.nodes import reconstruct_nodes


def test_explicit_leaf_adjacencies_blocks_outgroup_composition_leak():
    """explicit_leaf_adjacencies uses leaf_adjacencies[g] authoritatively without composition leakage."""
    tree = "((Fve:1,(Ppe:1,Mdo:1)Spir:1)Ros:1,Vvi:1)Root;"
    composition = {
        "Fve:c1": ["M1", "M2"],
        "Ppe:c1": ["M1"],
        "Ppe:c2": ["M2"],
        "Mdo:c1": ["M1"],
        "Mdo:c2": ["M2"],
        "Vvi:c1": ["M1", "M2"],
    }
    leaked = reconstruct_nodes(tree, composition=composition, dollo_tiebreak=False)
    assert leaked.nodes["Ros"].chromosomes == [["M1", "M2"]]

    filtered = reconstruct_nodes(
        tree,
        composition=composition,
        leaf_adjacencies={"Vvi": set()},
        explicit_leaf_adjacencies=["Vvi"],
        dollo_tiebreak=False,
    )
    assert sorted(filtered.nodes["Ros"].chromosomes) == [["M1"], ["M2"]]


def test_signed_outgroup_corroboration_filters_uncorroborated_outgroup_edge(tmp_path: Path):
    """reconstruct_multigenome_karyotypes filters outgroup edges lacking signed-extremity support."""
    run_dir = tmp_path / "mg_run"
    (run_dir / "adjacency_plain").mkdir(parents=True)
    tree = "((Fve:1,(Ppe:1,Mdo:1)Spir:1)Ros:1,Vvi:1)Root;"
    (run_dir / "run_manifest.json").write_text(
        json.dumps({"run_id": "test_l24", "parameters": {"tree_newick": tree}}),
        encoding="utf-8",
    )
    atom_fields = ["atom_id", "genome", "chromosome", "start_order", "end_order", "n_columns", "orientation", "unit_status"]
    atom_rows = [
        {"atom_id": "A1", "genome": "Fve", "chromosome": "c1", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A2", "genome": "Fve", "chromosome": "c1", "start_order": 101, "end_order": 200, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A1", "genome": "Ppe", "chromosome": "c1", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A2", "genome": "Ppe", "chromosome": "c2", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A1", "genome": "Mdo", "chromosome": "c1", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A2", "genome": "Mdo", "chromosome": "c2", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A1", "genome": "Vvi", "chromosome": "c1", "start_order": 1, "end_order": 100, "n_columns": 100, "orientation": "+", "unit_status": "segment"},
        {"atom_id": "A2", "genome": "Vvi", "chromosome": "c1", "start_order": 101, "end_order": 200, "n_columns": 100, "orientation": "-", "unit_status": "segment"},
    ]
    with (run_dir / "atoms.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=atom_fields, delimiter="\t")
        w.writeheader()
        w.writerows(atom_rows)

    tr_fields = ["transition_id", "end_a", "end_b", "n_support_genomes", "independent_clades", "support_genomes"]
    tr_rows = [
        {"transition_id": "T1", "end_a": "A1:t", "end_b": "A2:h", "n_support_genomes": 1, "independent_clades": 1, "support_genomes": "Fve"},
        {"transition_id": "T2", "end_a": "A1:t", "end_b": "A2:t", "n_support_genomes": 1, "independent_clades": 1, "support_genomes": "Vvi"},
    ]
    with (run_dir / "adjacency_plain" / "extremity_transitions.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=tr_fields, delimiter="\t")
        w.writeheader()
        w.writerows(tr_rows)

    unfiltered = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=50, min_locus_msu_columns=20,
        dollo_tiebreak=False, signed_outgroup_corroboration=False,
        skeleton="msu",
    )
    assert len(unfiltered.nodes["Ros"].chromosomes) == 1

    filtered = reconstruct_multigenome_karyotypes(
        run_dir, min_msu_columns=50, min_locus_msu_columns=20,
        dollo_tiebreak=False, signed_outgroup_corroboration=True,
        skeleton="msu",
    )
    assert len(filtered.nodes["Ros"].chromosomes) == 2
    assert filtered.meta["signed_outgroup_corroboration"]["status"] == "applied"
