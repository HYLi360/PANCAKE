#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Regression tests for the Jiang 2025 structure-evaluation harness."""

from __future__ import annotations

import csv
import importlib.util
import json
from pathlib import Path
from types import SimpleNamespace

SCRIPT = (
    Path(__file__).resolve().parents[2]
    / "benchmarks/brassicaceae_jiang2025/scripts/evaluate_structure.py"
)
SPEC = importlib.util.spec_from_file_location("jiang2025_evaluate_structure", SCRIPT)
assert SPEC is not None and SPEC.loader is not None
evaluate = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(evaluate)


def _write_bed(path: Path, rows: list[tuple[str, str, int, int]]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["chr", "gene_id", "start", "end", "strand", "order"])
        for index, (chrom, gene_id, start, end) in enumerate(rows, start=1):
            writer.writerow([chrom, gene_id, start, end, "+", index])


def test_crosswalk_maps_removed_isoform_to_unique_representative(tmp_path: Path) -> None:
    reference = tmp_path / "reference"
    gff = reference / "ancestors" / "ACBK" / "ath1s.gff"
    gff.parent.mkdir(parents=True)
    gff.write_text("NC_1\tALIAS\t0\t0\t0\t0\tG1a\n", encoding="utf-8")
    alias_dir = tmp_path / "aliases"
    _write_bed(alias_dir / "ath1s.bed", [("NC_1", "ALIAS", 100, 200)])
    model_dir = tmp_path / "model"
    source_dir = tmp_path / "source"
    _write_bed(model_dir / "Arabidopsis_thaliana.bed", [("NC_1", "G1b", 110, 220)])
    _write_bed(
        source_dir / "Arabidopsis_thaliana.bed",
        [("NC_1", "G1a", 100, 200), ("NC_1", "G1b", 110, 220)],
    )

    mapped, statuses = evaluate.build_alias_crosswalk(
        reference, alias_dir, model_dir, source_dir,
    )

    assert mapped[("ath1s", "ALIAS")] == ("Arabidopsis_thaliana", "G1b")
    assert statuses[("ath1s", "ALIAS")] == "mapped_native_and_coordinate"


def _structure(chromosomes: dict[str, list[str]]) -> dict:
    return {
        "reference": "ACBK",
        "reference_chromosomes": [
            {
                "reference_chr": chromosome,
                "blocks": [
                    {"block_id": block_id, "n_anchors": 10, "purity": 1.0}
                    for block_id in blocks
                ],
            }
            for chromosome, blocks in chromosomes.items()
        ],
    }


def _event_result():
    event = {
        "kind": "rct",
        "families": ["B01", "B02", "B03", "B04"],
        "detail": (
            "2-break rct: B01:t~B02:h + B03:t~B04:t -> "
            "B01:t~B03:t + B02:h~B04:t"
        ),
    }
    branch = SimpleNamespace(
        parent="ACBK", child="Camelinodae", events=[event], coupled_events=[],
    )
    return SimpleNamespace(
        branches=[branch], tree_newick="((Leaf)Camelinodae)ACBK;",
    )


def _markers() -> tuple[list[dict], list[dict]]:
    markers = [{
        "event": "ACBK/7_8/RCT", "event_type": "RCT",
        "trajectory_from": "ACBK", "trajectory_to": "AKI",
    }]
    marker_rows = [{"event": "ACBK/7_8/RCT", "both_in_macroblocks": False}]
    return markers, marker_rows


def test_key_event_requires_reference_chromosome_signature() -> None:
    markers, marker_rows = _markers()
    structures = [_structure({"7": ["B01", "B02"], "8": ["B03", "B04"]})]

    supported = evaluate.evaluate_key_events(
        _event_result(), markers, marker_rows, structures,
    )[0]
    assert supported["status"] == "structure_supported"
    assert supported["n_matching_candidates"] == 1

    other = evaluate.evaluate_key_events(
        _event_result(), markers, marker_rows,
        [_structure({"1": ["B01", "B02"], "2": ["B03", "B04"]})],
    )[0]
    assert other["status"] == "type_path_candidate"
    assert other["n_type_path_candidates"] == 1
    assert other["n_matching_candidates"] == 0


def test_shared_structural_candidate_is_not_counted_twice() -> None:
    markers, marker_rows = _markers()
    markers.append({**markers[0], "event": "ACBK/8_7/RCT"})
    marker_rows.append({**marker_rows[0], "event": "ACBK/8_7/RCT"})
    structures = [_structure({"7": ["B01", "B02"], "8": ["B03", "B04"]})]

    rows = evaluate.evaluate_key_events(
        _event_result(), markers, marker_rows, structures,
    )

    assert [row["status"] for row in rows] == ["ambiguous", "ambiguous"]
    assert all(row["reason"] == "shared_structural_candidate" for row in rows)


def test_comparison_uses_common_stable_reference_ids(tmp_path: Path) -> None:
    baseline_path = tmp_path / "baseline.json"
    baseline_path.write_text(
        json.dumps({"run_dir": "old", "run_id": "old-id"}), encoding="utf-8",
    )
    fields = ["reference", "node_id", "mode", "reference_adjacency_id", "adjacency", "in_reference", "in_model", "status"]
    adjacency = [{
        "reference": "ACBK", "node_id": "ACBK", "mode": "signed",
        "reference_adjacency_id": "ACBK/7:1-2", "adjacency": "B01:t~B02:h",
        "in_reference": True, "in_model": False, "status": "reference_only",
    }]
    evaluate.write_tsv(tmp_path / "baseline_adjacencies.tsv", fields, adjacency)
    marker_fields = ["reference_id", "status", "both_in_macroblocks"]
    evaluate.write_tsv(
        tmp_path / "baseline_marker_survival.tsv", marker_fields,
        [{"reference_id": "row1", "status": "evaluable", "both_in_macroblocks": False}],
    )
    current_adjacency = [{**adjacency[0], "in_model": True, "status": "shared"}]
    current_markers = [{"reference_id": "row1", "status": "evaluable", "both_in_macroblocks": True}]

    comparison = evaluate.compare_evaluation_runs(
        {"run_id": "new-id"}, baseline_path, current_adjacency, current_markers,
    )

    assert comparison["adjacencies"][0]["n_common_reference"] == 1
    assert comparison["adjacencies"][0]["n_recovered_on_common"] == 1
    assert comparison["adjacencies"][0]["n_lost_on_common"] == 0
    assert comparison["marker_survival"]["n_recovered_on_common"] == 1

    left = {
        "reference_chr": "7", "reference_gene_id": "G1", "reference_order": 1,
    }
    right = {
        "reference_chr": "7", "reference_gene_id": "G2", "reference_order": 2,
    }
    stable_id, label = evaluate.reference_adjacency_identity("ACBK", left, right)
    assert stable_id == evaluate.reference_adjacency_identity("ACBK", left, right)[0]
    assert stable_id.startswith("RA") and len(stable_id) == 18
    assert stable_id != evaluate.reference_adjacency_identity("ACBK", left, {**right, "reference_order": 3})[0]
    assert label == "ACBK/7:1-2"
