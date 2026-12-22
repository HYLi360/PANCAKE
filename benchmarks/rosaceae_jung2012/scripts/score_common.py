#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external bundles with the common marker-order D3 protocol."""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = REPO / "data/_cache/rosaceae_jung2012"
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from evaluate_structure import evaluate_pancake_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    scores = rep["scores"]
    metrics = rep["metrics"]
    return {
        "tag": rep["tag"],
        "tool": tool,
        "workflow": workflow,
        "block_atom_order": rep["parameters"].get("block_atom_order", "unknown") if tool == "PANCAKE" else "not_applicable",
        "input_class": input_class,
        "rubric_version": rep["rubric_version"],
        "status": rep["status"],
        "RI_100": scores["resolution_independent_100"],
        "RI_raw": scores["resolution_independent_total"],
        "RI_max": scores["resolution_independent_max"],
        "normalized_100": scores["normalized_100"],
        "raw_score": scores["total_score"],
        "max_evaluable": scores["max_evaluable"],
        "D1_20": scores["D1_block_purity"]["score"],
        "D2_25": scores["D2_ancestral_partition"]["score"],
        "D3_25": scores["D3_adjacency_and_orientation"]["score"],
        "D4_20": scores["D4_polyploidy_and_landmarks"]["score"],
        "D5": scores["D5_cohesion_and_robustness"]["score"],
        "D5_max": scores["D5_cohesion_and_robustness"]["max_evaluable"],
        "root_n_car": metrics["root_n_car"],
        "three_genus_cov": metrics["cross_genus_orthologs"]["coverage"],
        "ark9_ari": metrics["ark9_curated"]["clustering"]["ari"],
        "jung2012_raw_ari": rep["diagnostics_zero_weight"]["jung2012_fig4_raw_clustering"]["ari"],
        "rbh_wgd_acc": metrics["wgd_and_landmarks"]["rbh_wgd_479_same_car_rate"],
        "rbh_wgd_cov": metrics["wgd_and_landmarks"]["rbh_wgd_479_coverage"],
        "n_chimeric_marker_edges": metrics["adjacencies_rosaceae"]["n_chimeric_cross_ark9"],
        "lmo_ari": metrics["robustness"]["leave_malus_out_ari"],
        "determinism": metrics["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    rows = []
    reports = [
        (
            "pancake_contig_k4_d0_m120",
            "PANCAKE",
            "contiguous k4 m120 + medoid atom order",
            CACHE / "multigenome_k4_d0",
            "contiguous",
            120,
            CACHE / "multigenome_k4_3g_d0",
            "medoid",
        ),
        (
            "pancake_contig_k4_d0_m120_reference",
            "PANCAKE",
            "contiguous k4 m120 + reference atom order",
            CACHE / "multigenome_k4_d0",
            "contiguous",
            120,
            CACHE / "multigenome_k4_3g_d0",
            "reference",
        ),
        (
            "pancake_contig_k8_d0_m120",
            "PANCAKE",
            "contiguous k8 m120 + medoid atom order",
            CACHE / "multigenome_k8_d0",
            "contiguous",
            120,
            None,
            "medoid",
        ),
        (
            "pancake_contig_k8_d0_m120_reference",
            "PANCAKE",
            "contiguous k8 m120 + reference atom order",
            CACHE / "multigenome_k8_d0",
            "contiguous",
            120,
            None,
            "reference",
        ),
    ]
    for tag, tool, workflow, run_dir, skeleton, min_columns, run_3g, atom_order in reports:
        rep = evaluate_pancake_run(
            run_dir,
            tag=tag,
            skeleton=skeleton,
            min_block_columns=min_columns,
            compare_3g_run_dir=run_3g,
            check_determinism=True,
            resolution_independent_d3=True,
            block_atom_order=atom_order,
            out_dir=SCORED / tag,
        )
        rows.append(summarize(rep, tool=tool, workflow=workflow, input_class="native_raw_DIAMOND"))

    for workflow in ("basic", "plants"):
        export = BENCH / f"results/scored/agora_{workflow}_4g/standard_export"
        if not export.is_dir():
            continue
        export_3g = BENCH / f"results/scored/agora_{workflow}_3g/standard_export"
        replicate = BENCH / f"results/scored/agora_{workflow}_4g_rep2/standard_export"
        tag = f"agora_{workflow}_4g"
        rep = evaluate_pancake_run(
            None,
            tag=tag,
            skeleton="contiguous",
            min_block_columns=0,
            export_dir=export,
            compare_3g_export_dir=export_3g if export_3g.is_dir() else None,
            replicate_export_dir=replicate if replicate.is_dir() else None,
            resolution_independent_d3=True,
            out_dir=SCORED / tag,
        )
        rows.append(
            summarize(
                rep,
                tool="AGORA",
                workflow=workflow,
                input_class="RBH_reference_matched_diagnostic",
            )
        )

    for workflow in ("basic", "plants"):
        export = BENCH / f"results/scored/agora_of_{workflow}_4g/standard_export"
        if not export.is_dir():
            continue
        export_3g = BENCH / f"results/scored/agora_of_{workflow}_3g/standard_export"
        replicate = BENCH / f"results/scored/agora_of_{workflow}_4g_rep2/standard_export"
        tag = f"agora_of_{workflow}_4g"
        rep = evaluate_pancake_run(
            None,
            tag=tag,
            skeleton="contiguous",
            min_block_columns=0,
            export_dir=export,
            compare_3g_export_dir=export_3g if export_3g.is_dir() else None,
            replicate_export_dir=replicate if replicate.is_dir() else None,
            resolution_independent_d3=True,
            out_dir=SCORED / tag,
        )
        rows.append(
            summarize(
                rep,
                tool="AGORA",
                workflow=f"{workflow} + OrthoFinder HOG",
                input_class="independent_HOG_formal",
            )
        )

    input_order = {
        "native_raw_DIAMOND": 0,
        "independent_HOG_formal": 1,
        "RBH_reference_matched_diagnostic": 2,
    }
    rows.sort(key=lambda row: (input_order.get(row["input_class"], 99), -float(row["RI_100"])))
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "rosaceae_jung2012_v1.0_common_d3", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for row in rows:
        print(
            f"[{row['status']:7s}] {row['tag']:32s} RI={row['RI_100']:6.2f}/100 "
            f"raw={row['raw_score']:6.2f}/{row['max_evaluable']:.0f} "
            f"D1={row['D1_20']:.2f} D2={row['D2_25']:.2f} D3={row['D3_25']:.2f} "
            f"D4={row['D4_20']:.2f} D5={row['D5']:.2f}/{row['D5_max']:.0f} "
            f"CAR={row['root_n_car']} ARI={row['ark9_ari']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
