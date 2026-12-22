#!/usr/bin/env python3
#  Copyright (c) 2026 hyli360
#  SPDX-License-Identifier: BSD-2-Clause
"""Score PANCAKE and external AGORA bundles on the common grass_murat2010_v1.0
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
CACHE = Path(os.environ.get("GRASS_CACHE", str(_resolve_data_root() / "grass_murat2010"))).expanduser()
SCORED = BENCH / "results/scored/common"
SCRIPTS = BENCH / "scripts"

if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from score_rubric import evaluate_grass_run  # noqa: E402


def summarize(rep: dict, *, tool: str, workflow: str, input_class: str) -> dict:
    sc = rep["scores"]
    mt = rep["metrics"]
    d3_agk = mt["adjacencies_marker_order"]["AGK12"]
    d3_pan = mt["adjacencies_marker_order"]["Panicoideae"]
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
        "D1_2_8": sc["D1_block_purity"]["D1_2_cross_subfamily_coassignment"],
        "D2_25": sc["D2_ancestral_partition"]["score"],
        "D3_25": sc["D3_adjacency_and_orientation"]["score"],
        "D4_20": sc["D4_polyploidy_and_landmarks"]["score"],
        "D5": sc["D5_cohesion_and_robustness"]["score"],
        "D5_max": sc["D5_cohesion_and_robustness"]["max_evaluable"],
        "agk12_car": mt["agk12_n_car"],
        "pan_car": mt["panicoideae_n_car"],
        "three_sub_cov": mt["three_subfamily_coverage"],
        "agk12_ari": mt["agk12_partition"]["clustering"]["ari"],
        "pan_ari": mt["panicoideae_partition"]["clustering"]["ari"],
        "agk12_ff": mt["agk12_partition"]["n_false_fusions"],
        "pan_ff": mt["panicoideae_partition"]["n_false_fusions"],
        "agk12_signed_f1": d3_agk["signed_f1"],
        "pan_signed_f1": d3_pan["signed_f1"],
        "agk12_major_share": mt["robustness"]["agk12_major_anchor_share"],
        "ncf_9": mt["wgd_and_landmarks"]["diploid_ncf_audit"]["n_diploid_ncfs_recovered"],
        "rbh_dcs_acc": mt["wgd_and_landmarks"]["rbh_dcs_215_same_car_rate"],
        "rbh_dcs_cov": mt["wgd_and_landmarks"]["rbh_dcs_215_coverage"],
        "outgroup_ari": mt["robustness"]["outgroup_5poales_ari"],
        "lmo_ari": mt["robustness"]["leave_maize_out_3grass_ari"],
        "determinism": mt["robustness"]["determinism_pass"],
    }


def main() -> int:
    SCORED.mkdir(parents=True, exist_ok=True)
    coll_dir = CACHE / "coll"
    rows = []

    pancake_runs = [
        (
            "pancake_4g_k8_oq_d0p50",
            "4grass",
            "contiguous k8 oq d=0.50 + medoid",
            CACHE / "multigenome_4grass_k8_orthquota",
            CACHE / "multigenome_5poales_k8_orthquota",
            CACHE / "multigenome_3grass_k8_orthquota",
            "medoid",
        ),
        (
            "pancake_4g_k8_oq_d0p50_ref",
            "4grass",
            "contiguous k8 oq d=0.50 + reference",
            CACHE / "multigenome_4grass_k8_orthquota",
            CACHE / "multigenome_5poales_k8_orthquota",
            CACHE / "multigenome_3grass_k8_orthquota",
            "reference",
        ),
        (
            "pancake_4g_k8_oq_ks_ploidy",
            "4grass",
            "contiguous k8 oq ks+ploidy + medoid",
            CACHE / "multigenome_4grass_k8_orthquota_ks_ploidy",
            CACHE / "multigenome_5poales_k8_orthquota_ks_ploidy",
            None,
            "medoid",
        ),
        (
            "pancake_5p_k8_oq_d0p50",
            "5poales",
            "contiguous k8 oq d=0.50 (+Ananas)",
            CACHE / "multigenome_5poales_k8_orthquota",
            None,
            None,
            "medoid",
        ),
    ]
    for tag, panel, wf, rdir, r5p, r3g, aord in pancake_runs:
        if not rdir.is_dir():
            continue
        with warnings.catch_warnings():
            if aord == "reference":
                warnings.simplefilter("ignore", DeprecationWarning)
            rep = evaluate_grass_run(
                rdir,
                tag=tag,
                panel=panel,
                skeleton="contiguous",
                coll_dir=coll_dir,
                min_block_columns=120,
                compare_5p_run_dir=r5p if (r5p and r5p.is_dir()) else None,
                compare_3g_run_dir=r3g if (r3g and r3g.is_dir()) else None,
                block_atom_order=aord,
                check_determinism=True,
                out_dir=SCORED / tag,
            )
        rows.append(summarize(rep, tool="PANCAKE", workflow=wf, input_class="native_raw_DIAMOND"))

    for panel in ("4grass", "5poales"):
        for workflow in ("plants", "basic"):
            export = BENCH / f"results/scored/agora_of_{workflow}_{panel}/standard_export"
            if not export.is_dir():
                continue
            export_5p = (
                BENCH / f"results/scored/agora_of_{workflow}_5poales/standard_export"
                if panel == "4grass"
                else None
            )
            export_3g = (
                BENCH / f"results/scored/agora_of_{workflow}_3grass/standard_export"
                if panel == "4grass"
                else None
            )
            replicate = BENCH / f"results/scored/agora_of_{workflow}_{panel}_rep2/standard_export"
            tag = f"agora_of_{workflow}_{panel}"
            rep = evaluate_grass_run(
                None,
                tag=tag,
                panel=panel,
                export_dir=export,
                compare_5p_export_dir=export_5p if (export_5p and export_5p.is_dir()) else None,
                compare_3g_export_dir=export_3g if (export_3g and export_3g.is_dir()) else None,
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

    panel_order = {"4grass": 0, "5poales": 1}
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
        json.dumps({"rubric_version": "grass_murat2010_v1.0_common", "rows": rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    for r in rows:
        print(
            f"[{r['status']:7s}] {r['tag']:28s} ({r['panel']:7s}) RI={r['RI_100']:6.2f} "
            f"raw={r['total_raw']:5.2f}/{r['max_evaluable']:.0f} "
            f"D1={r['D1_20']:5.2f} D2={r['D2_25']:5.2f} D3={r['D3_25']:5.2f} "
            f"D4={r['D4_20']:5.2f} D5={r['D5']:4.2f}/{r['D5_max']:.0f} "
            f"CAR={r['agk12_car']}/{r['pan_car']} ARI={r['agk12_ari']:.4f}/{r['pan_ari']:.4f} "
            f"sF1={r['agk12_signed_f1']}/{r['pan_signed_f1']} maj={r['agk12_major_share']:.3f} "
            f"OG={r['outgroup_ari']} LMO={r['lmo_ari']} det={r['determinism']}",
            flush=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
