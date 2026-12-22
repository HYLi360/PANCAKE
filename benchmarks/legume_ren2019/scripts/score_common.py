#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA bundles on the common legume_ren2019_v1.0
resolution-independent RI_100 scoreboard."""

from __future__ import annotations

import csv
import json
import os
import sys
import warnings
from pathlib import Path

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = Path(os.environ.get("LEGUME_CACHE", str(REPO / "data/_cache/legume_ren2019")))
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_legume_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_a8 = mt["adjacencies_marker_order"]["A8"]
    d3_a7 = mt["adjacencies_marker_order"]["A7"]
    dcs = mt["glycine_dcs"]
    dcs_a5 = dcs["A5"]["same_car_precision"] if isinstance(dcs, dict) and "A5" in dcs else "not_applicable"
    dcs_a5_cov = dcs["A5"]["both_coverage"] if isinstance(dcs, dict) and "A5" in dcs else "not_applicable"
    return {
        "tag": rep["tag"],
        "tool": tool,
        "panel": rep["panel"],
        "workflow": workflow,
        "atom_order": rep["block_atom_order"],
        "input_class": input_class,
        "status": rep["status"],
        "RI_100": sc["RI_100"],
        "normalized_100": sc["normalized_100"],
        "total_raw": sc["total_raw"],
        "max_evaluable": sc["max_evaluable"],
        "D1_20": sc["D1_block_purity"]["score"],
        "D1_2_8": sc["D1_block_purity"]["D1_2_three_clade_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4": sc["D4_wgd_dcs_and_panlegume_landmarks"]["score"],
        "D4_max": sc["D4_wgd_dcs_and_panlegume_landmarks"]["max_evaluable"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "a8_car": mt["a8_n_car"],
        "a7_car": mt["a7_n_car"],
        "s1_cov": mt["table_s1_marker_coverage"],
        "a8_ari": mt["partition_by_node"]["A8"]["ari"],
        "a7_ari": mt["partition_by_node"]["A7"]["ari"],
        "a8_sF1": d3_a8["signed_f1"],
        "a7_sF1": d3_a7["signed_f1"],
        "a8_major_share": mt["robustness"]["a8_major_anchor_share"],
        "gm_dcs_prec": dcs_a5,
        "gm_dcs_cov": dcs_a5_cov,
        "mt_cov": mt["medicago_marker_coverage_a8"],
        "lgo_ari": mt["robustness"]["lgo_glycine_drop_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll"
    r9g = CACHE / "multigenome_9g_no_glycine_k8_orthquota"
    r9g_k4 = CACHE / "multigenome_9g_no_glycine_k4_orthquota"
    rows = []

    pancake_runs = [
        ("pancake_10g_k8_oq", "10g", "contiguous k8 oq CLSB+span+rec + medoid", CACHE / "multigenome_k8_orthquota", r9g, "medoid"),
        ("pancake_10g_k8_oq_ref", "10g", "contiguous k8 oq CLSB+span+rec + reference", CACHE / "multigenome_k8_orthquota", r9g, "reference"),
        ("pancake_10g_k4_oq", "10g", "contiguous k4 oq CLSB+span+rec + medoid", CACHE / "multigenome_k4_orthquota", r9g_k4, "medoid"),
        ("pancake_9g_no_glycine_k8_oq", "9g_no_glycine", "contiguous k8 oq (9g LGO no-Glycine)", r9g, None, "medoid"),
        ("pancake_9g_no_glycine_k4_oq", "9g_no_glycine", "contiguous k4 oq (9g LGO no-Glycine)", r9g_k4, None, "medoid"),
    ]
    for tag, panel, wf, rdir, rcmp, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_legume_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll,
                min_block_columns=120,
                compare_9g_run_dir=rcmp if (rcmp and rcmp.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("10g", "9g_no_glycine"):
        for workflow in ("plants", "basic"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_9g = (
                BENCH / f"results/scored/agora_of_{workflow}_9g_no_glycine/standard_export"
                if panel == "10g"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_legume_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_9g_export_dir=export_9g if (export_9g and export_9g.is_dir()) else None,
                replicate_export_dir=replicate if replicate.is_dir() else None,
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

    panel_order = {"10g": 0, "9g_no_glycine": 1}
    input_order = {"native_raw_DIAMOND": 0, "independent_HOG_formal": 1}
    rows.sort(
        key=lambda r: (
            panel_order.get(r["panel"], 9),
            input_order.get(r["input_class"], 9),
            -float(r["RI_100"]),
        )
    )
    fields = list(rows[0])
    with (SCORED / "scoreboard.tsv").open("w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fields, delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    (SCORED / "scoreboard.json").write_text(
        json.dumps({"rubric_version": "legume_ren2019_v1.0_common", "rows": rows}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:28s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4']:5.2f}/{r['D4_max']:.0f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['a8_car']}/{r['a7_car']} ARI={r['a8_ari']:.3f}/{r['a7_ari']:.3f} "
            f"sF1={r['a8_sF1']} maj={r['a8_major_share']:.3f} DCS={r['gm_dcs_prec']}({r['gm_dcs_cov']}) "
            f"Mt={r['mt_cov']:.3f} LGO={r['lgo_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
