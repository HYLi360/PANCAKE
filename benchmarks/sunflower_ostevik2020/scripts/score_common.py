#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA bundles on the common sunflower_ostevik2020_v1.0
resolution-independent RI_100 scoreboard."""

from __future__ import annotations

import csv
import json
import os
import sys
import warnings
from pathlib import Path


def _resolve_data_root() -> Path:
    for var in ("PANCAKE_DATA_ROOT", "PANCAKE_EXTERNAL_ROOT", "PANCAKE_BENCH_DATA", "PANCAKE_BENCH_STORAGE"):
        val = os.environ.get(var, "").strip()
        if val:
            return Path(val).expanduser()
    return Path(__file__).resolve().parents[4] / "data/_cache/pancake_benchmarks"

BENCH = Path(__file__).resolve().parents[1]
REPO = BENCH.parents[2]
CACHE = Path(os.environ.get("SUNFLOWER_CACHE", str(_resolve_data_root() / "sunflower_ostevik2020"))).expanduser()
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_sunflower_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3h = mt["adjacencies_marker_order"]["A_Hel"]
    d3a = mt["adjacencies_marker_order"]["A_ann_arg"]
    hs = mt["hotspots"]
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_four_helianthus_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_hotspots_polarity_and_wgd"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "ahel_car": mt["a_hel_n_car"],
        "aag_car": mt["a_ann_arg_n_car"],
        "apet_car": mt["a_pet_clade_n_car"],
        "cov_4hel": mt["four_helianthus_marker_coverage"],
        "ahel_cert15_ari": mt["a_hel_cert15_partition"]["clustering"]["ari"],
        "aag_ari": mt["a_ann_arg_partition"]["clustering"]["ari"],
        "apet_ari": mt["a_pet_clade_partition"]["clustering"]["ari"],
        "ahel_sF1": d3h["signed_f1"],
        "aag_sF1": d3a["signed_f1"],
        "ahel_major_share": mt["robustness"]["a_hel_major_anchor_share"],
        "hot8_hit": hs["hotspot8_hit_count"],
        "col9_fp": hs["collinear9_false_translocation_count"],
        "arg3_f1": hs["arg_paper3_f1"],
        "ahel_joins": mt["outgroup_polarized_joins"]["a_hel_join_unit"],
        "og5_ari": mt["robustness"]["outgroup_drop_5g_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll = CACHE / "coll"
    r5g = CACHE / "multigenome_5g_no_lactuca_k8_orthquota"
    rows = []

    pancake_runs = [
        ("pancake_6g_k8_oq", "6g", "contiguous k8 oq CLSB+span+rec + medoid", CACHE / "multigenome_k8_orthquota", r5g, "medoid"),
        ("pancake_6g_k8_oq_ref", "6g", "contiguous k8 oq CLSB+span+rec + reference", CACHE / "multigenome_k8_orthquota", r5g, "reference"),
        ("pancake_6g_k4_oq", "6g", "contiguous k4 oq CLSB+span+rec + medoid", CACHE / "multigenome_k4_orthquota", None, "medoid"),
        ("pancake_5g_no_lactuca_k8_oq", "5g_no_lactuca", "contiguous k8 oq (5g no-Lactuca)", r5g, None, "medoid"),
    ]
    for tag, panel, wf, rdir, rcmp, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_sunflower_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll,
                min_block_columns=120,
                compare_5g_run_dir=rcmp if (rcmp and rcmp.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("6g", "5g_no_lactuca"):
        for workflow in ("plants", "basic"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_5g = (
                BENCH / f"results/scored/agora_of_{workflow}_5g_no_lactuca/standard_export"
                if panel == "6g"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_sunflower_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_5g_export_dir=export_5g if (export_5g and export_5g.is_dir()) else None,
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

    panel_order = {"6g": 0, "5g_no_lactuca": 1}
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
        json.dumps({"rubric_version": "sunflower_ostevik2020_v1.0_common", "rows": rows}, indent=2)
        + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:28s} ({r['panel']:13s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4_20']:5.2f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['ahel_car']}/{r['aag_car']}/{r['apet_car']} "
            f"ARI={r['ahel_cert15_ari']:.3f}/{r['aag_ari']:.3f}/{r['apet_ari']:.3f} "
            f"sF1={r['ahel_sF1']} maj={r['ahel_major_share']:.3f} "
            f"hot8={r['hot8_hit']}/8(fp={r['col9_fp']}) OG5={r['og5_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
